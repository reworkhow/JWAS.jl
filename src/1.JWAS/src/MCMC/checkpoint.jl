import Serialization

# The file contains Julia-serialized data. Only load trusted files. Its
# checksum detects interrupted transfers, not malicious modification.
const _HMC_FORMAT = "JWAS-packed-HMC-1\n"

mutable struct HMCCheckpoint
    destination::Union{Nothing,String}
    frequency::Int
    source::Union{Nothing,String}
    signature::Vector{UInt8}
end

function checkpoint_options(file, frequency, source, mme, hmc, staged, exchanges,
                            starting_value, ebv, heritability, marker_samples)
    isnothing(file) && isnothing(source) && frequency == 0 && return nothing
    # validate_better_mixing already checks CPU, single trait, homogeneous
    # residuals, probit configuration, marker priors and ordered fast blocks.
    hmc && !staged && !exchanges && isempty(mme.rndTrmVec) ||
        throw(ArgumentError("Restart requires better_mixing=true with fixed effects only, no staged proposals or local exchanges."))
    !ebv && !heritability && marker_samples === false ||
        throw(ArgumentError("Restart requires outputEBV=false, output_heritability=false and output_marker_effect_samples=false."))
    starting_value === false || throw(ArgumentError("Do not combine starting_value with a checkpoint."))
    !(frequency isa Bool) && 0 <= frequency <= typemax(Int) &&
        (frequency == 0 || !isnothing(file)) ||
        throw(ArgumentError("Use a nonnegative checkpoint_frequency and supply checkpoint_file for periodic saves."))
    for path in (file, source)
        isnothing(path) && continue
        path isa AbstractString && !isempty(path) && isdir(dirname(abspath(path))) ||
            throw(ArgumentError("Use a checkpoint path in an existing directory."))
    end
    src = isnothing(source) ? nothing : abspath(source)
    dst = isnothing(file) ? nothing : abspath(file)
    isnothing(src) || isfile(src) || throw(ArgumentError("Missing restart file: $src"))
    if !isnothing(dst) && (islink(dst) || (ispath(dst) && dst != src))
        throw(ArgumentError("Use a fresh checkpoint_file or the same path as resume_from."))
    end
    return HMCCheckpoint(dst, Int(frequency), src, UInt8[])
end

checkpoint_due(p, i, last) = !isnothing(p.destination) &&
    (i == last || (p.frequency > 0 && i % p.frequency == 0))

# Hash the panel once per invocation. Paths and inode numbers may change
# between allocations. Preserve the packed reader's position on every exit.
function _restart_signature(mme, w)
    mi = only(mme.M)
    b, ann, info = mi.stream_backend, mi.annotations, mme.MCMCinfo
    pos = position(b.io)
    panel = try
        seekstart(b.io)
        _packed_digest(b.io)
    finally
        seek(b.io, pos)
    end
    # Serialize components separately, bounding working memory and avoiding
    # reference-sharing differences between a staged and an in-place panel.
    ctx = SHA.SHA2_256_CTX()
    for item in ((VERSION, Base.pkgversion(@__MODULE__), Sys.ARCH,
                  Base.pkgversion(Distributions), Threads.nthreads(), BLAS.get_num_threads()),
                 (info.burnin, info.output_samples_frequency, w.inner), info.fast_blocks,
                 mme.modelVec, getNames(mme), mme.obsID, mme.X, mme.ySparse, mme.invweights,
                 (mme.R.df, mme.R.scale, mi.G.df, mi.G.scale), ann.probit,
                 ann.groups.group, ann.groups.columns, mi.markerID, b.obsID,
                 b.selected_marker_indices, b.marker_means, b.xpRinvx, panel)
        buf = IOBuffer()
        Serialization.serialize(buf, item)
        SHA.update!(ctx, SHA.sha256(take!(buf)))
    end
    return SHA.digest!(ctx)
end

# Only quantities that survive a transition belong here. In particular,
# recomputing the corrected residual from the marker effects loses rounding
# accumulated during incremental Float32 updates.
const _HMC_MODEL_FIELDS = (:sol, :solMean, :solMean2, :ROld, :meanVare, :meanVare2)
const _HMC_TERM_FIELDS = (:α, :β, :δ, :meanAlpha, :meanAlpha2, :meanDelta,
                          :mean_pi, :mean_pi2, :meanVara, :meanVara2,
                          :meanScaleVara, :meanScaleVara2)
const _HMC_ANNOTATION_FIELDS = (:coefficients, :variance, :mean_coefficients,
                                :mean_coefficients2, :order)

_checkpoint_values(x, fields) = map(k -> getproperty(x, k), fields)

function _restore_values!(x, fields, values)
    for (k, v) in zip(fields, values)
        setproperty!(x, k, v)
    end
end

function save_checkpoint!(p, mme, ycorr, iter)
    mi = only(mme.M)
    ann = mi.annotations
    rng = copy(Random.default_rng())
    state = (; iter, rng, ycorr, residual=mme.R.val, marker=mi.G.val,
             model=_checkpoint_values(mme, _HMC_MODEL_FIELDS),
             term=_checkpoint_values(mi, _HMC_TERM_FIELDS),
             annotation=_checkpoint_values(ann, _HMC_ANNOTATION_FIELDS),
             moves=ann.groups.moves)
    # The old checkpoint stays usable if serialization or a disk write fails.
    try
        mktemp(dirname(p.destination)) do tmp, io
            write(io, _HMC_FORMAT, p.signature)
            offset = position(io)
            write(io, zeros(UInt8, 32))
            Serialization.serialize(io, state)
            flush(io)
            seek(io, offset + 32)
            digest = SHA.sha256(io, 1024^2)
            seek(io, offset)
            write(io, digest)
            close(io)
            Base.Filesystem.rename(tmp, p.destination)
        end
    finally
        copy!(Random.default_rng(), rng)
    end
    return nothing
end

function _read_checkpoint(path, signature)
    return open(path, "r") do io
        read(io, sizeof(_HMC_FORMAT)) == codeunits(_HMC_FORMAT) ||
            throw(ArgumentError("Unrecognized JWAS checkpoint format."))
        read(io, 32) == signature ||
            throw(ArgumentError("Incompatible checkpoint. Check data, model, priors, burn-in, output frequency, block size and runtime."))
        digest = read(io, 32)
        offset = position(io)
        digest == SHA.sha256(io, 1024^2) ||
            throw(ArgumentError("Damaged or incomplete JWAS checkpoint."))
        seek(io, offset)
        Serialization.deserialize(io)
    end
end

function prepare_checkpoint!(p, mme, ycorr, w)
    p.signature = _restart_signature(mme, w)
    isnothing(p.source) && return 0
    state = _read_checkpoint(p.source, p.signature)
    0 < state.iter < mme.MCMCinfo.chain_length ||
        throw(ArgumentError("Increase the cumulative chain_length beyond the saved $(state.iter) outer passes."))
    mi = only(mme.M)
    ann = mi.annotations
    _restore_values!(mme, _HMC_MODEL_FIELDS, state.model)
    _restore_values!(mi, _HMC_TERM_FIELDS, state.term)
    _restore_values!(ann, _HMC_ANNOTATION_FIELDS, state.annotation)
    mme.R.val, mi.G.val = state.residual, state.marker
    copyto!(ycorr, state.ycorr)
    w.sweep = state.iter
    copyto!(ann.groups.moves, state.moves)
    # The last HMC update uses these same routines in precisely this order.
    _group_response!(ann.groups, only(mi.δ))
    _mean_predictors!(ann.groups, ann.coefficients)
    _scatter_probit!(ann.groups, ann.mu, mi.π)
    copy!(Random.default_rng(), state.rng)
    return state.iter
end
