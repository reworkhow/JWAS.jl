@inline function bayesr_logsumexp(log_probs)
    max_log = maximum(log_probs)
    return max_log + log(sum(exp.(log_probs .- max_log)))
end

@inline bayesr_prior_row(π::AbstractVector, ::Integer) = π
@inline bayesr_prior_row(π::AbstractMatrix, j::Integer) = view(π, j, :)

function bayesr_initial_state(genotypes, effects, priors)
    states = length(effects) == 1 ? ((1,), (2,), (3,), (4,)) : ANNOTATED_BAYESR_MT_STATES
    return bayesr_initial_state(genotypes, effects, priors, states)
end

function bayesr_initial_state(genotypes, effects, priors, states)
    # Prefer the point mass for zero starts, then larger scales to avoid
    # unnecessarily inflating latent effects when alpha = sqrt(gamma) * beta.
    order = sortperm(collect(states); by=state -> map(k -> isone(k) ? -Inf : -BAYESR_GAMMA[k], state))
    classes = [ones(Int, length(trait)) for trait in effects]
    beta = copy.(effects)
    for j in eachindex(first(effects))
        row = bayesr_prior_row(priors, j)
        row[1] > 0 && all(trait -> iszero(trait[j]), effects) && continue
        index = findfirst(order) do k
            row[k] > 0 && all(t -> states[k][t] > 1 || iszero(effects[t][j]), eachindex(effects))
        end
        index === nothing && throw(ArgumentError(
            "Starting marker effects for $(genotypes.name), marker $(genotypes.markerID[j]) require a positive-probability BayesR Pi class for every nonzero effect."))
        state = states[order[index]]
        for t in eachindex(effects)
            classes[t][j] = state[t]
            if state[t] > 1
                beta[t][j] = effects[t][j] / sqrt(BAYESR_GAMMA[state[t]])
                isfinite(beta[t][j]) || throw(ArgumentError(
                    "Starting latent effect for $(genotypes.name), trait $(genotypes.trait_names[t]), marker $(genotypes.markerID[j]) must be finite in $(eltype(beta[t]))."))
            end
        end
    end
    return classes, beta
end

function bayesr_validate_priors(π::AbstractVector, nclasses::Integer, ::Integer)
    length(π) == nclasses || error("BayesR pi vector length $(length(π)) must match the number of mixture classes ($nclasses).")
    all(x -> x >= 0, π) || error("BayesR pi entries must be nonnegative.")
    isapprox(sum(π), 1.0; atol=1e-8) || error("BayesR pi must sum to 1.")
    return nothing
end

function bayesr_validate_priors(π::AbstractMatrix, nclasses::Integer, nmarkers::Integer)
    size(π, 1) == nmarkers || error("BayesR per-marker pi must have one row per marker.")
    size(π, 2) == nclasses || error("BayesR per-marker pi must have $nclasses columns.")
    return nothing
end

@inline function bayesr_block_nreps(iter::Integer, burnin::Integer, block_size::Integer)
    block_size < 1 && error("BayesR block_size must be at least 1.")
    return iter <= burnin ? 1 : Int(block_size)
end

function bayesr_sweep_state(vare, sigmaSq, priors, gamma, nmarkers)
    nclasses = length(gamma)
    bayesr_validate_priors(priors, nclasses, nmarkers)
    sigmaSq > 0 || error("BayesR sigmaSq must be positive.")
    return (; invVarRes=1 / vare, sigmaSq, priors, gamma,
            log_probs=zeros(Float64, nclasses), probs=zeros(Float64, nclasses))
end

function bayesr_sweep_state(genotypes, vare)
    genotypes.method == "BayesR" || throw(ArgumentError("The BayesR sweep requires method=\"BayesR\"."))
    priors = genotypes.annotations === false ? genotypes.π : genotypes.annotations.snp_pi
    return bayesr_sweep_state(vare, genotypes.G.val, priors, BAYESR_GAMMA, length(genotypes.α[1]))
end

@inline function bayesr_draw_marker!(state, α, δ, j, xRinvy, xpRinvx_j)
    invVarRes, sigmaSq, gamma = state.invVarRes, state.sigmaSq, state.gamma
    log_probs, probs = state.log_probs, state.probs
    rhs = (xRinvy + xpRinvx_j * α[j]) * invVarRes
    oldAlpha = α[j]
    πj = bayesr_prior_row(state.priors, j)

    log_probs[1] = log(πj[1])
    for k in 2:length(gamma)
        varEffect = gamma[k] * sigmaSq
        invVarEffect = 1 / varEffect
        lhs = xpRinvx_j * invVarRes + invVarEffect
        invLhs = 1 / lhs
        betaHat = invLhs * rhs
        log_probs[k] = 0.5 * (log(invLhs) - log(varEffect) + betaHat * rhs) + log(πj[k])
    end

    log_norm = bayesr_logsumexp(log_probs)
    for k in eachindex(probs)
        probs[k] = exp(log_probs[k] - log_norm)
    end

    sampled_class = rand(Categorical(probs))
    δ[j] = sampled_class
    if sampled_class == 1
        α[j] = zero(eltype(α))
    else
        varEffect = gamma[sampled_class] * sigmaSq
        invVarEffect = 1 / varEffect
        lhs = xpRinvx_j * invVarRes + invVarEffect
        invLhs = 1 / lhs
        betaHat = invLhs * rhs
        α[j] = betaHat + randn() * sqrt(invLhs)
    end
    return oldAlpha - α[j]
end

function BayesR!(genotypes, ycorr, vare)
    priors = genotypes.annotations === false ? genotypes.π : genotypes.annotations.snp_pi
    BayesR!(genotypes.mArray, genotypes.mRinvArray, genotypes.mpRinvm,
            ycorr, genotypes.α[1], genotypes.δ[1], vare, genotypes.G.val, priors, BAYESR_GAMMA)
end

function BayesR_block!(genotypes, ycorr, vare, Rinv=ones(eltype(ycorr), length(ycorr)), independent_blocks=false)
    BayesR_block!(genotypes, ycorr, vare, Rinv, typemax(Int), 0, independent_blocks)
end

function BayesR_block!(genotypes, ycorr, vare, Rinv, iter::Integer, burnin::Integer, independent_blocks=false)
    priors = genotypes.annotations === false ? genotypes.π : genotypes.annotations.snp_pi
    BayesR_block!(genotypes.MArray, genotypes.mpRinvm,
                  genotypes.genotypes, genotypes.MpRinvM,
                  ycorr, genotypes.α[1], genotypes.δ[1], vare,
                  genotypes.G.val, priors, BAYESR_GAMMA, Rinv, iter, burnin, independent_blocks)
end

function BayesR!(xArray, xRinvArray, xpRinvx,
                 yCorr,
                 α, δ,
                 vare, sigmaSq, π, gamma)
    state = bayesr_sweep_state(vare, sigmaSq, π, gamma, length(α))

    for j in eachindex(α)
        x = xArray[j]
        xRinv = xRinvArray[j]
        change = bayesr_draw_marker!(state, α, δ, j, dot(xRinv, yCorr), xpRinvx[j])
        if δ[j] != 1 || !iszero(change)
            BLAS.axpy!(change, x, yCorr)
        end
    end
end

function BayesR_block!(XArray, xpRinvx,
                       X, XpRinvX,
                       yCorr,
                       α, δ,
                       vare, sigmaSq, π, gamma, Rinv)
    BayesR_block!(XArray, xpRinvx,
                  X, XpRinvX,
                  yCorr,
                  α, δ,
                  vare, sigmaSq, π, gamma, Rinv, typemax(Int), 0, false)
end

function BayesR_block!(XArray, xpRinvx,
                       X, XpRinvX,
                       yCorr,
                       α, δ,
                       vare, sigmaSq, π, gamma, Rinv, iter::Integer, burnin::Integer, independent_blocks=false)
    if independent_blocks == true
        return BayesR_block_independent!(XArray, xpRinvx,
                                         X, XpRinvX,
                                         yCorr,
                                         α, δ,
                                         vare, sigmaSq, π, gamma, Rinv, iter, burnin)
    end

    state = bayesr_sweep_state(vare, sigmaSq, π, gamma, length(α))
    nblocks = length(XpRinvX)
    start_pos = 0
    max_block_size = maximum(size(XpRinvX[i], 1) for i in 1:nblocks)
    αold_block = Vector{eltype(α)}(undef, max_block_size)
    rhs_block = Vector{eltype(yCorr)}(undef, max_block_size)
    unit_weights = is_unit_weights(Rinv)

    for i in 1:nblocks
        block_size = size(XpRinvX[i], 1)
        block_range = start_pos + 1:start_pos + block_size
        copyto!(view(αold_block, 1:block_size), view(α, block_range))
        XpRinvycorr = view(rhs_block, 1:block_size)
        block_rhs!(XpRinvycorr, XArray[i], yCorr, Rinv, unit_weights)
        nreps = bayesr_block_nreps(iter, burnin, block_size)

        for reps in 1:nreps
            for j in 1:block_size
                locus_j = start_pos + j
                change = bayesr_draw_marker!(state, α, δ, locus_j, XpRinvycorr[j], xpRinvx[locus_j])
                BLAS.axpy!(change, view(XpRinvX[i], :, j), XpRinvycorr)
            end
        end

        @views begin
            αold_view = view(αold_block, 1:block_size)
            αold_view .-= α[block_range]
            mul!(yCorr, XArray[i], αold_view, 1.0, 1.0)
        end
        start_pos += block_size
    end
end

function BayesR_block_independent!(XArray, xpRinvx,
                                   X, XpRinvX,
                                   yCorr,
                                   α, δ,
                                   vare, sigmaSq, π, gamma, Rinv, iter::Integer, burnin::Integer)
    nclasses = length(gamma)
    bayesr_validate_priors(π, nclasses, length(α))
    sigmaSq > 0 || error("BayesR sigmaSq must be positive.")

    invVarRes = 1 / vare
    nblocks = length(XpRinvX)
    block_sizes = [size(XpRinvX[i], 1) for i in 1:nblocks]
    block_offsets = cumsum([0; block_sizes[1:end-1]])
    yCorr_snapshot = copy(yCorr)
    unit_weights = is_unit_weights(Rinv)
    block_deltas = Vector{Vector{eltype(α)}}(undef, nblocks)
    block_seeds = rand(UInt, nblocks)

    Threads.@threads for i in 1:nblocks
        rng = MersenneTwister(block_seeds[i])
        log_probs = zeros(Float64, nclasses)
        probs = zeros(Float64, nclasses)
        block_size = block_sizes[i]
        start_pos = block_offsets[i]
        block_range = start_pos + 1:start_pos + block_size
        old_alpha = copy(view(α, block_range))
        XpRinvycorr = Vector{eltype(yCorr)}(undef, block_size)
        block_rhs!(XpRinvycorr, XArray[i], yCorr_snapshot, Rinv, unit_weights)
        nreps = bayesr_block_nreps(iter, burnin, block_size)

        for reps in 1:nreps
            for j in 1:block_size
                locus_j = start_pos + j
                rhs = (XpRinvycorr[j] + xpRinvx[locus_j] * α[locus_j]) * invVarRes
                oldAlpha = α[locus_j]
                πj = bayesr_prior_row(π, locus_j)

                log_probs[1] = log(πj[1])
                for k in 2:nclasses
                    varEffect = gamma[k] * sigmaSq
                    invVarEffect = 1 / varEffect
                    lhs = xpRinvx[locus_j] * invVarRes + invVarEffect
                    invLhs = 1 / lhs
                    betaHat = invLhs * rhs
                    log_probs[k] = 0.5 * (log(invLhs) - log(varEffect) + betaHat * rhs) + log(πj[k])
                end

                log_norm = bayesr_logsumexp(log_probs)
                for k in 1:nclasses
                    probs[k] = exp(log_probs[k] - log_norm)
                end

                sampled_class = rand(rng, Categorical(probs))
                δ[locus_j] = sampled_class

                if sampled_class == 1
                    α[locus_j] = zero(eltype(α))
                else
                    varEffect = gamma[sampled_class] * sigmaSq
                    invVarEffect = 1 / varEffect
                    lhs = xpRinvx[locus_j] * invVarRes + invVarEffect
                    invLhs = 1 / lhs
                    betaHat = invLhs * rhs
                    α[locus_j] = betaHat + randn(rng) * sqrt(invLhs)
                end

                BLAS.axpy!(oldAlpha - α[locus_j], view(XpRinvX[i], :, j), XpRinvycorr)
            end
        end

        old_alpha .-= α[block_range]
        block_deltas[i] = old_alpha
    end

    for i in 1:nblocks
        mul!(yCorr, XArray[i], block_deltas[i], 1.0, 1.0)
    end
    return nothing
end
