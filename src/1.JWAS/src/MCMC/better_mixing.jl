# The improved sampler uses the explicit probit prior when supplied.
# Otherwise it wraps the existing annotation state for this run only.
const MIXING_WARMUP = 500
const MIXING_WINDOW = 384
const MIXING_ROUNDS = 8
const MIXING_GLOBAL_STAGES = 24
const MIXING_SLOPE_STAGES = 8
const MIXING_GLOBAL_PROBABILITY = 0.45

function mixing_local_config(window, rounds)
    width = something(window, MIXING_WINDOW)
    count = something(rounds, MIXING_ROUNDS)
    for (name, value) in ((:better_mixing_window, width), (:better_mixing_rounds, count))
        value isa Integer && !(value isa Bool) && 0 < value <= typemax(Int) ||
            throw(ArgumentError("$name must be a positive integer."))
    end
    return LocalBayesC(width=Int(width), rounds=Int(count), every=1)
end

function mixing_window_config(staged, exchanges, window, rounds)
    if !staged && !exchanges
        isnothing(window) || throw(ArgumentError(
            "better_mixing_window requires local_exchanges=true or staged_proposals=true."))
    end
    exchanges || isnothing(rounds) || throw(ArgumentError(
        "better_mixing_rounds requires local_exchanges=true."))
    return staged || exchanges ? mixing_local_config(window, rounds) : nothing
end

function mixing_info(staged, exchanges)
    if staged && exchanges
        @info "Staged joint proposals and local SNP exchanges are enabled. These experimental moves may improve mixing for some parameters but can substantially increase time per iteration. Start with HMC alone and compare effective sample size per unit of time."
    elseif staged
        @info "Staged joint proposals are enabled. They may improve mixing for marker variance but increase time per iteration. Check convergence and effective sample size per unit of time."
    elseif exchanges
        @info "Local SNP exchanges are enabled. They may help chains move between correlated SNPs but increase time per iteration. Faster overall convergence is not guaranteed."
    end
    return nothing
end

function validate_better_mixing(mme, device, fast_blocks, independent_blocks,
                                cfg, staged, burnin, heterogeneous_residuals, causal_structure)
    validate_local_bayesc(cfg, mme, device, fast_blocks, independent_blocks; mixing=true)
    !heterogeneous_residuals && causal_structure === false ||
        throw(ArgumentError("better_mixing requires homogeneous residuals and no SEM."))
    !staged || burnin >= MIXING_WARMUP || throw(ArgumentError(
        "staged_proposals=true requires at least $MIXING_WARMUP burn-in outer passes for adaptation."))
    mi = only(mme.M)
    mi.stream_backend.centered && mi.estimatePi && mi.G.estimate_variance &&
        !mi.G.estimate_scale && mme.R.estimate_variance || throw(ArgumentError(
        "better_mixing needs centered packed genotypes, estimatePi=true, estimated marker and residual variances, and fixed marker prior scale."))
    ann = mi.annotations
    ann isa Union{MarkerAnnotations,ProbitAnnotations} &&
        size(ann.design_matrix, 2) > 1 && _binary_probit_design(ann.design_matrix) ||
        throw(ArgumentError("better_mixing requires one or more binary annotation columns."))
    if ann isa MarkerAnnotations
        all(p -> isfinite(p) && 0 <= p <= 1, mi.π) ||
            throw(ArgumentError("better_mixing needs finite starting Pi probabilities in [0,1]."))
        return ProbitAnnotations(ann, BayesCProbit(), nothing)
    end
    ann.probit.sampler === :auto && ann.probit.sweeps == 1 || throw(ArgumentError(
        "better_mixing requires BayesCProbit(sampler=:auto, sweeps=1). Remove conflicting sampler settings."))
    return nothing
end

# Trace planning and sampling must see the same compact trace policy. Keep
# the fitted coefficients in the original state without changing the prior
# of a later ordinary fit, including when setup or sampling throws.
function with_mixing_annotations(f, mme, automatic)
    isnothing(automatic) && return f()
    mi = only(mme.M)
    original = mi.annotations
    try
        mi.annotations = automatic
        return f()
    finally
        mi.annotations = original
    end
end

# Allow for an all-unique design in the memory guard. This includes grouped
# indices, centered setup matrices and the largest intermediate ladder.
function better_mixing_bytes(mi, cfg, staged)
    m = Int128(mi.nMarkers)
    p = Int128(size(mi.annotations.design_matrix,2))
    bytes = sizeof(Float64) * (m*(5p + 12) + 10p*p + 20p)
    return staged ? bytes + staged_bayesc_bytes(mi.nObs, m, m, cfg.width, MIXING_GLOBAL_STAGES) : bytes
end

# The first 100 passes are transient. Before each subsequent path record
# the change from the last *post-path* state, so the path is excluded.
mutable struct MixingTuning
    probability::Vector{Float64}
    center::Vector{Float64}
    step::Vector{Float64}
    previous::Vector{Float64}
    movement::Vector{Float64}
    offset_sum::Vector{Float64}
    attempts::Vector{Int}
    hits::Vector{Int}
    observations::Int
    frozen::Bool
end

function MixingTuning(f)
    k = length(f)
    return MixingTuning(f ./ sum(f), copy(f), fill(0.12,k), zeros(k), zeros(k),
                        zeros(k), zeros(Int,k), zeros(Int,k), 0, false)
end

function _mixing_observe!(t, ann)
    g = ann.groups
    @views t.movement .+= (ann.coefficients[2:end] .- t.previous).^2
    # Average the derivative-weighted feature prevalence on the probit scale.
    weights = g.total .* exp.(-0.5 .* g.eta.^2)
    total = sum(weights)
    isfinite(total) && total > 0 || error("Degenerate probit weights in better_mixing warm-up.")
    for i in eachindex(t.offset_sum)
        t.offset_sum[i] += sum(j -> weights[j], g.columns[i+1]) / total
    end
    t.observations += 1
    return nothing
end

function _freeze_mixing!(t, f)
    !t.frozen && t.observations == MIXING_WARMUP - 100 ||
        error("Incomplete or repeated better_mixing adaptation.")
    t.center .= clamp.(t.offset_sum ./ t.observations, 0.0, 1.0)
    acceptance = (t.hits .+ 4) ./ (t.attempts .+ 10)
    t.step .= clamp.(t.step .* exp.(1.25 .* (acceptance .- 0.4)), 0.060, 0.200)
    h = t.center .* (1 .- t.center)
    b = f .* (1 .- f)
    weights = h.^2 .* clamp.(h ./ b, 1.0, 2.0)
    if iszero(sum(weights))
        weights = 1.0 ./ (t.movement ./ t.observations .+ 1e-6)
    end
    # A 5% uniform component gives every slope a chance of a joint move.
    t.probability .= 0.95 .* weights ./ sum(weights) .+ 0.05/length(f)
    all(>(0), t.probability) && isapprox(sum(t.probability),1.0) ||
        error("Invalid better_mixing proposal weights.")
    t.frozen = true
    return nothing
end

struct BetterMixing
    coefficients::CenteredProbit
    bridge::Union{Nothing,StagedBayesC}
    tuning::Union{Nothing,MixingTuning}
    attempts::Vector{Int}
    accepted::Vector{Int}
end

function BetterMixing(w::PackedLocalBayesC, ann::ProbitAnnotations; staged_proposals=false)
    g = ProbitGroups(ann.design_matrix)
    st = CenteredProbit(g, ann.probit)
    bridge = staged_proposals ? StagedBayesC(w, g, MIXING_GLOBAL_STAGES) : nothing
    tuning = staged_proposals ? MixingTuning(st.shift) : nothing
    ann.groups = g
    return BetterMixing(st, bridge, tuning, zeros(Int,2), zeros(Int,2))
end

function _mixing_direction(rng, t)
    if rand(rng) < MIXING_GLOBAL_PROBABILITY
        return 1, 0.0, 0.065, MIXING_GLOBAL_STAGES
    end
    z = rand(rng)
    for i in eachindex(t.probability)
        z -= t.probability[i]
        if z <= 0 || i == length(t.probability)
            return i+1, t.center[i], t.step[i], MIXING_SLOPE_STAGES
        end
    end
    error("Missing slope direction for better_mixing.")
end

function mixing_path!(s::BetterMixing, w, mi, r, vare)
    isnothing(s.bridge) && return nothing
    pass = w.sweep
    # The first ordinary pass initializes both indicators and probabilities.
    pass == 1 && return nothing
    ann = mi.annotations
    t = s.tuning
    learn = !t.frozen && pass > 100
    learn && _mixing_observe!(t, ann)
    rng = Random.default_rng()
    j, center, step, stages = _mixing_direction(rng, t)
    move = staged_bayesc!(rng, w, mi, r, vare, j, center, step, stages, s.bridge)
    branch = j == 1 ? 1 : 2
    s.attempts[branch] += 1
    s.accepted[branch] += move.accepted
    if !t.frozen
        @views t.previous .= ann.coefficients[2:end]
        if learn && j > 1
            t.attempts[j-1] += 1
            t.hits[j-1] += move.accepted
        end
        pass == MIXING_WARMUP && _freeze_mixing!(t, s.coefficients.shift)
    end
    return nothing
end

function mixing_report!(out, s, ann, workspace)
    t = s.tuning
    staged = !isnothing(t)
    exchanges = workspace.local_exchanges
    staged && !t.frozen && error("Staged proposal adaptation did not complete.")
    cfg = ann.probit
    prior = if isnothing(cfg.slope_sd)
        ig = _slope_variance_prior(cfg; better_mixing=true)
        # Keep the existing integer formatting for the IG(1, 1) override.
        label(x) = replace(string(x), r"\.0$" => "")
        "InverseGamma($(label(ig.shape)), $(label(ig.scale)))"
    else
        "Fixed SD $(cfg.slope_sd)"
    end
    out["Better mixing prior"] = DataFrame(intercept_mean=[cfg.intercept_mean],
        intercept_sd=[cfg.intercept_sd], slope_variance_prior=[prior])
    out["Better mixing"] = DataFrame(
        staged_proposals=[staged], local_exchanges=[exchanges],
        adaptation_passes=[staged ? MIXING_WARMUP : 0], inner_block_width=[workspace.inner],
        exchange_window=[isnothing(workspace.config) ? 0 : workspace.config.width],
        exchange_rounds=[exchanges ? workspace.config.rounds : 0],
        separate_sweep=[!isnothing(workspace.fast)],
        hmc_attempts=[ann.groups.moves[1]], hmc_accepted=[ann.groups.moves[2]],
        global_stages=[staged ? MIXING_GLOBAL_STAGES : 0], global_attempts=[s.attempts[1]],
        global_accepted=[s.accepted[1]], slope_stages=[staged ? MIXING_SLOPE_STAGES : 0],
        slope_attempts=[s.attempts[2]], slope_accepted=[s.accepted[2]])
    staged || return nothing
    out["Better mixing slopes"] = DataFrame(
        slope=collect(eachindex(t.probability)), prevalence=s.coefficients.shift,
        probability=t.probability, center=t.center, step=t.step)
    return nothing
end
