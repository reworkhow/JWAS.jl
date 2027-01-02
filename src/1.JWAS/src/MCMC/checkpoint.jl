import Serialization

# The file contains Julia-serialized data. Only load trusted files. Its
# checksum detects interrupted transfers, not malicious modification.
const _HMC_FORMAT_V1 = "JWAS-packed-HMC-1\n"
const _HMC_FORMAT = "JWAS-packed-HMC-2\n"

mutable struct HMCCheckpoint
    destination::Union{Nothing,String}
    frequency::Int
    source::Union{Nothing,String}
    signature::Vector{UInt8}
    expected_pass::Union{Nothing,Int}
end

# Read only the fixed-size schedule before setting up the model. Never
# deserialize state until the input signature and payload checksum match.
function _checkpoint_format(io)
    format = String(read(io, sizeof(_HMC_FORMAT)))
    format in (_HMC_FORMAT_V1, _HMC_FORMAT) ||
        throw(ArgumentError("Unrecognized JWAS checkpoint format."))
    return format
end

function _checkpoint_schedule(io)
    bytes = read(io, 4 * sizeof(Int64))
    length(bytes) == 4 * sizeof(Int64) || throw(ArgumentError("Incomplete checkpoint schedule."))
    pass, burnin, frequency, width = reinterpret(Int64, bytes)
    pass > 0 && burnin >= 0 && frequency > 0 && width > 0 ||
        throw(ArgumentError("Invalid checkpoint schedule."))
    return (; pass, burnin, frequency, width)
end

function continuation_schedule(source, additional, chain_length, burnin, frequency, blocks)
    isnothing(chain_length) || throw(ArgumentError(
        "Use additional_iterations or cumulative chain_length, not both."))
    !(additional isa Bool) && additional > 0 ||
        throw(ArgumentError("additional_iterations must be a positive number of outer passes."))
    source isa AbstractString && isfile(source) ||
        throw(ArgumentError("additional_iterations requires a valid resume_from checkpoint."))
    saved = open(source, "r") do io
        _checkpoint_format(io) == _HMC_FORMAT || throw(ArgumentError(
            "This earlier checkpoint requires cumulative chain_length and the original settings."))
        skip(io, 64) # model signature and digest
        _checkpoint_schedule(io)
    end
    saved.pass < div(typemax(Int), saved.width) &&
        additional <= div(typemax(Int) - 1, saved.width) - saved.pass ||
        throw(ArgumentError("The requested chain length is too large."))
    (isnothing(burnin) || burnin == saved.burnin) &&
        (isnothing(frequency) || frequency == saved.frequency) &&
        (isnothing(blocks) || blocks === true || blocks == saved.width) ||
        throw(ArgumentError("Keep the saved burn-in, sampling frequency and block width when extending a chain."))
    target = (saved.pass + Int(additional)) * saved.width
    return target, saved.burnin, saved.frequency, something(blocks, saved.width), saved.pass
end

function checkpoint_options(file, frequency, source, mme, hmc, staged, exchanges,
                            starting_value, ebv, heritability, marker_samples,
                            output_folder, expected_pass)
    !(frequency isa Bool) && 0 <= frequency <= typemax(Int) ||
        throw(ArgumentError("checkpoint_frequency must be a nonnegative integer."))
    isnothing(file) && frequency > 0 &&
        throw(ArgumentError("A positive checkpoint_frequency requires checkpoint writing."))
    isnothing(file) && isnothing(source) && return nothing

    # validate_better_mixing already checks CPU, single trait, homogeneous
    # residuals, probit configuration, marker priors and ordered fast blocks.
    supported = hmc && !staged && !exchanges && isempty(mme.rndTrmVec) &&
                !ebv && !heritability && marker_samples === false && starting_value === false
    if !supported
        file === :auto && isnothing(source) && frequency == 0 && return nothing
        throw(ArgumentError("Restart requires default packed HMC, fixed effects only, no starting_value, outputEBV=false, output_heritability=false and output_marker_effect_samples=false."))
    end
    automatic = file === :auto
    automatic && (file = nothing)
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
    # JWAS has selected a fresh folder, including any numeric suffix.
    automatic && (dst = abspath(output_folder, "checkpoint.jwas"))
    return HMCCheckpoint(dst, Int(frequency), src, UInt8[], expected_pass)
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
            info = mme.MCMCinfo
            write(io, Int64(iter), Int64(info.burnin), Int64(info.output_samples_frequency),
                  Int64(info.block_summary.width))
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
        format = _checkpoint_format(io)
        read(io, 32) == signature ||
            throw(ArgumentError("Incompatible checkpoint. Check data, model, priors, burn-in, output frequency, block size and runtime."))
        digest = read(io, 32)
        offset = position(io)
        digest == SHA.sha256(io, 1024^2) ||
            throw(ArgumentError("Damaged or incomplete JWAS checkpoint."))
        seek(io, offset)
        schedule = format == _HMC_FORMAT ? _checkpoint_schedule(io) : nothing
        state = Serialization.deserialize(io)
        isnothing(schedule) || state.iter == schedule.pass ||
            throw(ArgumentError("Checkpoint pass does not match the saved state."))
        return state
    end
end

function prepare_checkpoint!(p, mme, ycorr, w)
    p.signature = _restart_signature(mme, w)
    isnothing(p.source) && return 0
    state = _read_checkpoint(p.source, p.signature)
    isnothing(p.expected_pass) || state.iter == p.expected_pass ||
        throw(ArgumentError("The restart file changed while initializing the model."))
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
