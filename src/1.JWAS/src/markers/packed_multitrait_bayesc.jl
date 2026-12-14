# The genotype backend supplies X' times each trait's current residual. The
# conditional draws use the same joint priors and covariance model as dense BayesC.
function packed_mt_bayesc_state(geno, vare, rhs_type=eltype(first(geno.α)))
    prior, sampler_mode = mt_bayesc_block_context(geno, geno.ntraits)
    conditional = if sampler_mode === :II
        # Form symmetric precisions once per sweep. Using Float64 here matters
        # when highly correlated traits make the covariance ill-conditioned.
        residual_precision = inv(cholesky(Symmetric(Matrix{Float64}(vare))))
        marker_precision = inv(cholesky(Symmetric(Matrix{Float64}(geno.G.val))))
        labels = collect(keys(geno.π))
        # Reuse factor storage and work vectors across markers.
        n = geno.ntraits
        (; labels, projected=zeros(n),
           factors=[Matrix{Float64}(undef, n, n) for _ in labels],
           transformed=[zeros(n) for _ in labels], noise=zeros(n),
           log_probs=zeros(length(labels)), probs=zeros(length(labels)))
    else
        residual_precision = inv(vare)
        marker_precision = inv(geno.G.val)
        nothing
    end
    effect_type = eltype(first(geno.α))
    return (; geno, prior, conditional, residual_precision, marker_precision,
            rhs=zeros(rhs_type, geno.ntraits), beta=zeros(effect_type, geno.ntraits),
            indicators=zeros(eltype(first(geno.δ)), geno.ntraits),
            effects=zeros(effect_type, geno.ntraits), changes=zeros(effect_type, geno.ntraits))
end

function packed_mt_bayesc_draw_marker!(state, projection, row::Int, marker::Int)
    geno = state.geno
    norm = geno.mpRinvm[marker]
    for trait in 1:geno.ntraits
        state.beta[trait] = geno.β[trait][marker]
        state.indicators[trait] = geno.δ[trait][marker]
        state.rhs[trait] = projection[row, trait] + norm * geno.α[trait][marker]
    end

    packed_mt_bayesc_draw!(state, marker, norm, state.conditional)

    for trait in 1:geno.ntraits
        state.changes[trait] = geno.α[trait][marker] - state.effects[trait]
        geno.α[trait][marker] = state.effects[trait]
        geno.β[trait][marker] = state.beta[trait]
        geno.δ[trait][marker] = state.indicators[trait]
    end
    return state.changes
end

# Sampler I changes one inclusion indicator at a time, in trait order.
function packed_mt_bayesc_draw!(state, marker, norm, ::Nothing)
    Ginv, Rinv = state.marker_precision, state.residual_precision
    beta, indicators = state.beta, state.indicators
    for trait in eachindex(beta)
        lhs0 = Ginv[trait, trait]
        lhs1 = lhs0 + Rinv[trait, trait] * norm
        rhs0 = zero(lhs0)
        rhs1 = dot(state.rhs, view(Rinv, :, trait))
        for other in eachindex(beta)
            other == trait && continue
            genetic = Ginv[trait, other]
            rhs0 -= genetic * beta[other]
            rhs1 -= (genetic + norm * indicators[other] * Rinv[trait, other]) * beta[other]
        end
        inv_lhs0, inv_lhs1 = inv(lhs0), inv(lhs1)
        mean0, mean1 = rhs0 * inv_lhs0, rhs1 * inv_lhs1

        indicators[trait] = 0
        log0 = -0.5 * (log(lhs0) - mean0^2 * lhs0) + log_prior(state.prior, marker, indicators)
        indicators[trait] = 1
        log1 = -0.5 * (log(lhs1) - mean1^2 * lhs1) + log_prior(state.prior, marker, indicators)
        inclusion = 1 / (1 + exp(log0 - log1))

        if rand() < inclusion
            beta[trait] = state.effects[trait] = mean1 + randn() * sqrt(inv_lhs1)
        else
            indicators[trait] = 0
            beta[trait] = mean0 + randn() * sqrt(inv_lhs0)
            state.effects[trait] = 0
        end
    end
    return nothing
end

# Sampler II draws a state jointly, allowing restricted sets of inclusion labels.
function packed_mt_bayesc_draw!(state, marker, norm, conditional::NamedTuple)
    randn!(conditional.noise)
    n = length(state.beta)
    mul!(conditional.projected, state.residual_precision, state.rhs)
    for (i, label) in enumerate(conditional.labels)
        # In reversed trait order, factor the precision A = G⁻¹ + norm * D R⁻¹ D,
        # where D = Diagonal(label). Only the lower triangle is used.
        factor = conditional.factors[i]
        t = conditional.transformed[i]
        for j in 1:n
            col = n + 1 - j
            t[j] = label[col] * conditional.projected[col]
            for k in j:n
                row = n + 1 - k
                factor[k, j] = state.marker_precision[row, col] +
                    norm * label[row] * label[col] * state.residual_precision[row, col]
            end
        end
        L = cholesky!(Hermitian(factor, :L)).L
        ldiv!(L, t)
        # t = L⁻¹ b gives b' A⁻¹ b = t't and log(det(A)) = 2 sum(log(diag(L))).
        weight = 0.5 * dot(t, t) + log_prior(state.prior, marker, label)
        for j in 1:n
            weight -= log(L[j, j])
        end
        conditional.log_probs[i] = weight
    end
    max_log_prob = maximum(conditional.log_probs)
    isfinite(max_log_prob) || error("All packed multi-trait BayesC sampler II state probabilities are zero or invalid.")
    denominator = 0.0
    for i in eachindex(conditional.probs)
        conditional.probs[i] = exp(conditional.log_probs[i] - max_log_prob)
        denominator += conditional.probs[i]
    end
    conditional.probs ./= denominator
    selected = rand(Categorical(conditional.probs))
    # Reversing both axes of L⁻ᵀ yields the lower Cholesky factor of A⁻¹ in
    # original trait order. This keeps the dense sampler's seeded noise mapping.
    draw = conditional.transformed[selected]
    for j in 1:n
        draw[j] += conditional.noise[n + 1 - j]
    end
    ldiv!(transpose(LowerTriangular(conditional.factors[selected])), draw)
    for trait in eachindex(state.beta)
        state.indicators[trait] = conditional.labels[selected][trait]
        state.beta[trait] = draw[n + 1 - trait]
        state.effects[trait] = state.indicators[trait] * state.beta[trait]
    end
    return nothing
end

# Update the trait projections after each marker, then return net changes for
# applying the full block's residual update to each trait.
function packed_mt_bayesc_block!(state, projection, changes, gram, first_marker::Int, repetitions::Int)
    count, ntraits = size(projection)
    for trait in 1:ntraits
        copyto!(view(changes, :, trait), 1, state.geno.α[trait], first_marker, count)
    end
    for _ in 1:repetitions, row in 1:count
        update = packed_mt_bayesc_draw_marker!(state, projection, row, first_marker + row - 1)
        for trait in 1:ntraits
            if !iszero(update[trait])
                axpy!(update[trait], view(gram, :, row), view(projection, :, trait))
            end
        end
    end
    for trait in 1:ntraits, row in 1:count
        changes[row, trait] -= state.geno.α[trait][first_marker + row - 1]
    end
    return nothing
end

function packed_mt_bayesc_sweep!(::Nothing, geno, residuals, vare)
    backend = geno.stream_backend
    rhs_type = eltype(first(residuals))
    state = packed_mt_bayesc_state(geno, vare, rhs_type)
    decoded = Vector{rhs_type}(undef, backend.nObs)
    projection = Matrix{rhs_type}(undef, 1, geno.ntraits)
    for marker in 1:backend.nMarkers
        decode_marker!(decoded, backend, marker)
        for trait in 1:geno.ntraits
            projection[1, trait] = dot(decoded, residuals[trait])
        end
        update = packed_mt_bayesc_draw_marker!(state, projection, 1, marker)
        for trait in 1:geno.ntraits
            if !iszero(update[trait])
                axpy!(update[trait], decoded, residuals[trait])
            end
        end
    end
    return nothing
end

function packed_mt_bayesc_sweep!(workspace::CPUPackedFastBlockWorkspace, geno, residuals, vare)
    backend = workspace.backend
    rhs_type = eltype(first(residuals))
    state = packed_mt_bayesc_state(geno, vare, rhs_type)
    width = size(workspace.tile, 2)
    projections = Matrix{rhs_type}(undef, width, geno.ntraits)
    changes = Matrix{eltype(first(geno.α))}(undef, width, geno.ntraits)
    gram_offset = 0
    seekstart(backend.io)
    for (block, first_marker) in enumerate(workspace.block_starts)
        count = marker_block_width(backend, workspace.block_starts, block)
        tile = decode_cpu_fast_block!(workspace, first_marker, count)
        projection = view(projections, 1:count, :)
        delta = view(changes, 1:count, :)
        gram = reshape(view(workspace.grams, (gram_offset+1):(gram_offset+count^2)), count, count)
        for trait in 1:geno.ntraits
            mul!(view(projection, :, trait), transpose(tile), residuals[trait])
        end

        packed_mt_bayesc_block!(state, projection, delta, gram, first_marker, count)

        for trait in 1:geno.ntraits
            trait_changes = view(delta, :, trait)
            if !all(iszero, trait_changes)
                bayesc_block_residual!(residuals[trait], tile, trait_changes)
            end
        end
        gram_offset += count^2
    end
    return nothing
end
