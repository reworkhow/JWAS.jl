@inline bayesr_mt_prior_row(π::AbstractVector, ::Integer) = π
@inline bayesr_mt_prior_row(π::AbstractMatrix, marker::Integer) = view(π, marker, :)

function bayesr_mt_validate_priors(π::AbstractVector, nmarkers::Integer)
    length(π) == length(ANNOTATED_BAYESR_MT_STATES) || error("Multi-trait BayesR pi vector must have $(length(ANNOTATED_BAYESR_MT_STATES)) entries.")
    all(x -> x >= 0, π) || error("Multi-trait BayesR pi entries must be nonnegative.")
    isapprox(sum(π), 1.0; atol=1e-8) || error("Multi-trait BayesR pi must sum to 1.")
    return nothing
end

function bayesr_mt_validate_priors(π::AbstractMatrix, nmarkers::Integer)
    size(π, 1) == nmarkers || error("Multi-trait BayesR per-marker pi must have one row per marker.")
    size(π, 2) == length(ANNOTATED_BAYESR_MT_STATES) || error("Multi-trait BayesR per-marker pi must have $(length(ANNOTATED_BAYESR_MT_STATES)) columns.")
    return nothing
end

function mt_bayesr_class_buffers(nclasses)
    return (; log_weights=zeros(nclasses), means=zeros(nclasses), vars=zeros(nclasses))
end

function mt_bayesr_trait_class_conditionals(trait::Integer,
                                            marker::Integer,
                                            w::AbstractVector,
                                            beta::AbstractVector,
                                            delta::AbstractVector,
                                            xpRinvx::Real,
                                            Rinv::AbstractMatrix,
                                            Ginv::AbstractMatrix,
                                            prior_row::AbstractVector,
                                            gamma::AbstractVector,
                                            buffers=mt_bayesr_class_buffers(length(gamma)))
    log_weights, means, vars = buffers.log_weights, buffers.means, buffers.vars
    other = 3 - trait
    other_class = Int(delta[other])
    other_scale = sqrt(Float64(gamma[other_class]))
    projection = dot(w, view(Rinv, :, trait))
    for class in eachindex(gamma)
        candidate_delta = trait == 1 ? (class, other_class) : (other_class, class)
        prior_prob = Float64(prior_row[annotated_bayesr_mt_state_index(candidate_delta)])
        scale = sqrt(Float64(gamma[class]))

        lhs = Float64(Ginv[trait, trait]) + Float64(xpRinvx) * scale^2 * Float64(Rinv[trait, trait])
        lhs > 0.0 || error("Multi-trait BayesR conditional precision must be positive.")
        cross = Float64(Ginv[trait, other]) +
                Float64(xpRinvx) * scale * other_scale * Float64(Rinv[trait, other])
        rhs = scale * projection - cross * beta[other]
        inv_lhs = 1.0 / lhs

        means[class] = inv_lhs * rhs
        vars[class] = inv_lhs
        log_weights[class] = prior_prob <= 0.0 ? -Inf : -0.5 * (log(lhs) - means[class] * rhs) + log(prior_prob)
    end

    return log_weights, means, vars
end

function MTBayesR!(genotypes, ycorr_array, vare)
    priors = genotypes.annotations === false ? genotypes.π : genotypes.annotations.snp_pi
    MTBayesR!(genotypes.mArray, genotypes.mRinvArray, genotypes.mpRinvm,
              ycorr_array, genotypes.β, genotypes.δ, genotypes.α,
              vare, genotypes.G.val, priors, BAYESR_GAMMA)
end

function MTBayesR!(xArray,
                   xRinvArray,
                   xpRinvx,
                   wArray,
                   betaArray,
                   deltaArray,
                   alphaArray,
                   vare,
                   G,
                   priors,
                   gamma)
    state = mt_bayesr_sweep_state(xpRinvx, betaArray, deltaArray, alphaArray, vare, G, priors, gamma)
    work = mt_bayesr_workspace(gamma)
    rng = Random.default_rng()
    for j in eachindex(xArray)
        projection = (dot(xRinvArray[j], wArray[1]), dot(xRinvArray[j], wArray[2]))
        changes = mt_bayesr_draw_marker!(rng, state, work, j, projection)
        for t in 1:2
            BLAS.axpy!(changes[t], xArray[j], wArray[t])
        end
    end
    return nothing
end

function mt_bayesr_sweep_state(norms, beta, delta, alpha, vare, G, priors, gamma)
    length(alpha) == 2 || error("Multi-trait BayesR currently supports exactly 2 traits.")
    bayesr_mt_validate_priors(priors, length(norms))
    return (; norms, beta, delta, alpha, Rinv=inv(vare), Ginv=inv(G), priors, gamma)
end

function mt_bayesr_workspace(gamma)
    return (; beta=zeros(2), delta=ones(Int, 2), w=zeros(2), changes=zeros(2),
            classes=mt_bayesr_class_buffers(length(gamma)), probs=zeros(length(gamma)))
end

# Both trait scores exclude the old marker. Trait two conditions on the new
# class and latent effect of trait one, even when its realized effect is zero.
function mt_bayesr_draw_marker!(rng, state, work, j, projection)
    norm = state.norms[j]
    for t in 1:2
        work.beta[t] = state.beta[t][j]
        work.delta[t] = state.delta[t][j]
        work.w[t] = projection[t] + norm * Float64(state.alpha[t][j])
    end

    prior = bayesr_mt_prior_row(state.priors, j)
    for t in 1:2
        log_weights, means, vars = mt_bayesr_trait_class_conditionals(
            t, j, work.w, work.beta, work.delta, norm, state.Rinv, state.Ginv,
            prior, state.gamma, work.classes)
        peak = maximum(log_weights)
        isfinite(peak) || error("All multi-trait BayesR class probabilities are zero or invalid.")
        log_norm = peak + log(sum(x -> exp(x - peak), log_weights))
        for k in eachindex(log_weights)
            work.probs[k] = exp(log_weights[k] - log_norm)
        end
        class = rand(rng, Categorical(work.probs))
        work.delta[t] = class
        work.beta[t] = means[class] + randn(rng) * sqrt(vars[class])
        effect = sqrt(Float64(state.gamma[class])) * work.beta[t]
        work.changes[t] = state.alpha[t][j] - effect
        state.alpha[t][j] = effect
        state.beta[t][j] = work.beta[t]
        state.delta[t][j] = class
    end
    return work.changes
end

function MTBayesR_block!(geno, residuals, vare, weights, independent_blocks)
    state = mt_bayesr_sweep_state(geno.mpRinvm, geno.β, geno.δ, geno.α, vare,
                                  geno.G.val, geno.annotations.snp_pi, BAYESR_GAMMA)
    return mt_bayesr_block_sweep!(state, geno.MArray, geno.MpRinvM, residuals,
                                   weights, independent_blocks)
end

# Reuse the same marker draw as an ordinary sweep. The two projected residuals
# change after every marker, while the individual residuals change at block exit.
function mt_bayesr_update_block!(rng, state, work, block, gram, residuals, weights,
                                 unit_weights, first_marker, rhs, changes)
    width = size(block, 2)
    markers = first_marker:(first_marker + width - 1)
    for t in 1:2
        copyto!(changes[t], view(state.alpha[t], markers))
        block_rhs!(rhs[t], block, residuals[t], weights, unit_weights)
    end

    # As in multi-trait BayesC, repeat by the actual width, including burn-in.
    for _ in 1:width, k in 1:width
        j = first_marker + k - 1
        projection = (rhs[1][k], rhs[2][k])
        delta = mt_bayesr_draw_marker!(rng, state, work, j, projection)
        for t in 1:2
            BLAS.axpy!(delta[t], view(gram, :, k), rhs[t])
        end
    end
    for t in 1:2
        changes[t] .-= view(state.alpha[t], markers)
    end
    return nothing
end

function mt_bayesr_block_sweep!(state, blocks, grams, residuals, weights, independent)
    unit_weights = is_unit_weights(weights)
    # Explicit Float32 sampling can retain Float64 genotypes. The projected
    # residuals must match the Gram columns used by BLAS.axpy!.
    T = eltype(first(grams))
    if independent
        # Workers read the same residuals until the barrier. Only their own
        # marker ranges are writable. Seed each block independently of scheduling.
        starts = cumsum([1; [size(block, 2) for block in blocks]])
        changes = similar.(state.alpha)
        seeds = rand(UInt, length(blocks))
        Threads.@threads for b in eachindex(blocks)
            markers = starts[b]:(starts[b+1] - 1)
            local_changes = (view(changes[1], markers), view(changes[2], markers))
            local_rhs = (Vector{T}(undef, length(markers)), Vector{T}(undef, length(markers)))
            mt_bayesr_update_block!(MersenneTwister(seeds[b]), state, mt_bayesr_workspace(state.gamma),
                                    blocks[b], grams[b], residuals, weights, unit_weights,
                                    starts[b], local_rhs, local_changes)
        end
        for b in eachindex(blocks), t in 1:2
            markers = starts[b]:(starts[b+1] - 1)
            bayesc_block_residual!(residuals[t], blocks[b], view(changes[t], markers))
        end
    else
        work = mt_bayesr_workspace(state.gamma)
        width = maximum(block -> size(block, 2), blocks)
        projected = (Vector{T}(undef, width), Vector{T}(undef, width))
        effects = (similar(state.alpha[1], width), similar(state.alpha[2], width))
        first_marker = 1
        for b in eachindex(blocks)
            cols = axes(blocks[b], 2)
            rhs = (view(projected[1], cols), view(projected[2], cols))
            net = (view(effects[1], cols), view(effects[2], cols))
            mt_bayesr_update_block!(Random.default_rng(), state, work, blocks[b], grams[b],
                                    residuals, weights, unit_weights, first_marker, rhs, net)
            for t in 1:2
                bayesc_block_residual!(residuals[t], blocks[b], net[t])
            end
            first_marker += length(cols)
        end
    end
    return nothing
end
