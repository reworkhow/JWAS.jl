function has_marker_annotations(Mi)
    return Mi.annotations !== false
end

"""
    annotation_binary_bounds!(lower, upper, response)

Set the truncation bounds for a binary probit step.

For binary indicator `z_i ∈ {0, 1}`, introduce latent liability `l_i` such that

`z_i = 1(l_i > 0)`.

Then the full conditional is

`l_i | z_i, μ_i ~ N(μ_i, s^2)` truncated to:
- `(-Inf, 0]` when `z_i = 0`
- `[0, Inf)` when `z_i = 1`
"""
function annotation_binary_bounds!(lower::AbstractVector, upper::AbstractVector, response::AbstractVector{<:Real})
    for i in eachindex(response, lower, upper)
        if response[i] == 0
            lower[i] = -Inf
            upper[i] = 0.0
        else
            lower[i] = 0.0
            upper[i] = Inf
        end
    end
    return nothing
end

"""
    sample_binary_annotation_liabilities!(liability, mu, lower, upper, response; latent_sd)

Sample the latent liabilities for one binary probit step after the truncation
bounds have been determined by [`annotation_binary_bounds!`](@ref).

This is the common latent-variable update used by:
- annotated BayesC for the single inclusion step
- annotated BayesR for each of the nested step-up indicators
"""
function sample_binary_annotation_liabilities!(liability::AbstractVector,
                                              mu::AbstractVector,
                                              lower::AbstractVector,
                                              upper::AbstractVector,
                                              response::AbstractVector{<:Real};
                                              latent_sd::Real)
    annotation_binary_bounds!(lower, upper, response)
    for i in eachindex(response, liability, mu, lower, upper)
        if lower[i] == upper[i]
            liability[i] = lower[i]
        else
            liability[i] = rand(truncated(Normal(mu[i], latent_sd), lower[i], upper[i]))
        end
    end
    return nothing
end

"""
    gibbs_update_bayesc_binary_annotation_coefficients!(ann)

BayesC binary annotation coefficient update.

This uses the same coordinate update as the binary annotated BayesR steps:
the intercept has a flat prior, while annotation slopes are shrunken by
`ann.variance`.
"""
function gibbs_update_bayesc_binary_annotation_coefficients!(ann)
    latent_residual = ann.liability .- ann.mu
    gibbs_update_binary_probit_annotation_coefficients!(
        ann.coefficients,
        ann.design_matrix,
        latent_residual,
        ann.variance,
    )
    ann.mu .= ann.design_matrix * ann.coefficients
    return nothing
end

"""
    gibbs_update_binary_probit_annotation_coefficients!(coeffs, X, latent_residual, coef_prior_var)

Coordinate Gibbs update for one binary probit annotation submodel.

Write the latent regression as

`l = Xα + ε`, with `ε ~ N(0, I)`.

After sampling the latent liabilities, we work with the residual

`r = l - Xα`.

Then each coefficient is updated by a standard scalar Gibbs step:
- the intercept uses a flat prior
- slopes use `α_k ~ N(0, σ^2_α)`
"""
function gibbs_update_binary_probit_annotation_coefficients!(coeffs::AbstractVector,
                                                             X::AbstractMatrix,
                                                             latent_residual::AbstractVector,
                                                             coef_prior_var::Real)
    nobs = size(X, 1)

    old_sample = coeffs[1]
    rhs = sum(latent_residual) + nobs * old_sample
    inv_lhs = 1.0 / nobs
    ahat = inv_lhs * rhs
    coeffs[1] = randn() * sqrt(inv_lhs) + ahat
    latent_residual .+= old_sample - coeffs[1]

    if size(X, 2) > 1
        for k in 2:size(X, 2)
            old_sample = coeffs[k]
            xk = view(X, :, k)
            anno_diag = dot(xk, xk)
            inv_lhs = 1.0 / (anno_diag + 1.0 / coef_prior_var)
            ahat = inv_lhs * (dot(xk, latent_residual) + anno_diag * old_sample)
            coeffs[k] = randn() * sqrt(inv_lhs) + ahat
            latent_residual .+= xk .* (old_sample - coeffs[k])
        end
    end
    return nothing
end

"""
    sample_annotation_effect_variance(coeffs)

Update the slope variance for one annotation step using the same scaled
inverse-chi-square form as Jian's `sbayesrc.R`:

`σ^2_α = (Σ_{k>1} α_k^2 + 2) / χ^2_{p+1}`

where `p` is the total number of annotation coefficients including the intercept.
"""
function sample_annotation_effect_variance(coeffs::AbstractVector)
    return (sum(abs2, view(coeffs, 2:length(coeffs))) + 2.0) / rand(Chisq(length(coeffs) + 1.0))
end

function sample_annotation_effect_variance!(variance::AbstractVector, step::Integer, coeffs::AbstractVector)
    variance[step] = sample_annotation_effect_variance(coeffs)
    return nothing
end

function sample_bayesc_binary_annotation_effect_variance!(ann)
    length(ann.coefficients) > 1 || return nothing
    ann.variance = sample_annotation_effect_variance(ann.coefficients)
    return nothing
end

"""
    update_bayesc_binary_bounds!(Mi)

Annotated BayesC is the binary inclusion special case. The thresholds remain the
current BayesC convention, and this refactor preserves that behavior.
"""
function update_bayesc_binary_bounds!(Mi)
    ann = Mi.annotations
    ann.lower_bound .= ann.thresholds[Int.(Mi.δ[1]) .+ 1]
    ann.upper_bound .= ann.thresholds[Int.(Mi.δ[1]) .+ 2]
    return nothing
end

function sample_bayesc_binary_liabilities!(Mi)
    ann = Mi.annotations
    # Annotated BayesC uses the same standard-probit convention as annotated
    # BayesR: the latent annotation error variance is fixed to 1 for
    # identifiability, while ann.variance is reserved for coefficient shrinkage.
    sample_binary_annotation_liabilities!(
        ann.liability,
        ann.mu,
        ann.lower_bound,
        ann.upper_bound,
        Mi.δ[1];
        latent_sd=1.0,
    )
    return nothing
end

function update_bayesc_binary_priors!(Mi)
    ann = Mi.annotations
    update_bayesc_binary_bounds!(Mi)
    sample_bayesc_binary_liabilities!(Mi)
    gibbs_update_bayesc_binary_annotation_coefficients!(ann)
    sample_bayesc_binary_annotation_effect_variance!(ann)
    pi_values = clamp.(1 .- cdf.(Normal(), ann.mu), eps(Float64), 1 - eps(Float64))
    if Mi.π isa AbstractVector && length(Mi.π) == length(pi_values)
        Mi.π .= pi_values
    else
        Mi.π = copy(pi_values)
    end
    return nothing
end

"""
    bayesr_nested_step_indicators(delta)

Build the three nested BayesR step-up indicators:

- `z1_j = 1(δ_j > 1)`
- `z2_j = 1(δ_j > 2)`
- `z3_j = 1(δ_j > 3)`

and the corresponding active subsets used by the conditional probit updates.
"""
function bayesr_nested_step_indicators(delta::AbstractVector{<:Integer})
    z1 = Int.(delta .> 1)
    z2 = Int.(delta .> 2)
    z3 = Int.(delta .> 3)
    active = (
        collect(eachindex(delta)),
        findall(!iszero, z1),
        findall(!iszero, z2),
    )
    return (z1, z2, z3), active
end

function bayesr_mt_step_indicators(deltaArray::AbstractVector)
    c1 = Int.(deltaArray[1])
    c2 = Int.(deltaArray[2])
    active1 = c1 .> 1
    active2 = c2 .> 1
    any_active = active1 .| active2
    shared = active1 .& active2
    singleton = xor.(active1, active2)

    z1 = Int.(any_active)
    z2 = Int.(shared)
    z3 = Int.(active1 .& singleton)
    z4 = Int.(c1 .>= 3)
    z5 = Int.(c1 .== 4)
    z6 = Int.(c2 .>= 3)
    z7 = Int.(c2 .== 4)

    active = (
        collect(eachindex(c1)),
        findall(any_active),
        findall(singleton),
        findall(active1),
        findall(c1 .>= 3),
        findall(active2),
        findall(c2 .>= 3),
    )
    return (z1, z2, z3, z4, z5, z6, z7), active
end

"""
    sample_nested_annotation_probit_step!(ann, step, response, active)

Sample one conditional BayesR annotation step.

For step-specific conditional probabilities `(p1, p2, p3)`, BayesR reconstructs
the 4-class per-marker prior as

- `π_{j1} = 1 - p1_j`
- `π_{j2} = p1_j (1 - p2_j)`
- `π_{j3} = p1_j p2_j (1 - p3_j)`
- `π_{j4} = p1_j p2_j p3_j`

This helper updates one binary probit submodel that contributes to `p_step`.
"""
function sample_nested_annotation_probit_step!(ann, step::Integer, response::AbstractVector{<:Integer}, active::AbstractVector{<:Integer})
    coeffs = view(ann.coefficients, :, step)
    ann.mu[:, step] .= ann.design_matrix * coeffs
    ann.lower_bound[:, step] .= -Inf
    ann.upper_bound[:, step] .= Inf
    isempty(active) && return nothing

    X = ann.design_matrix[active, :]
    mu_active = view(ann.mu, active, step)
    liability_active = view(ann.liability, active, step)
    lower_active = view(ann.lower_bound, active, step)
    upper_active = view(ann.upper_bound, active, step)
    response_active = view(response, active)

    sample_binary_annotation_liabilities!(
        liability_active,
        mu_active,
        lower_active,
        upper_active,
        response_active;
        latent_sd=1.0,
    )

    latent_residual = liability_active .- mu_active
    gibbs_update_binary_probit_annotation_coefficients!(coeffs, X, latent_residual, ann.variance[step])

    if size(X, 2) > 1
        sample_annotation_effect_variance!(ann.variance, step, coeffs)
    end

    ann.mu[:, step] .= ann.design_matrix * coeffs
    return nothing
end

function rebuild_bayesr_nested_priors!(ann)
    probs = clamp.(cdf.(Normal(), ann.mu), eps(Float64), 1 - eps(Float64))
    ann.snp_pi[:, 1] .= 1 .- probs[:, 1]
    ann.snp_pi[:, 2] .= probs[:, 1] .* (1 .- probs[:, 2])
    ann.snp_pi[:, 3] .= probs[:, 1] .* probs[:, 2] .* (1 .- probs[:, 3])
    ann.snp_pi[:, 4] .= probs[:, 1] .* probs[:, 2] .* probs[:, 3]
    return nothing
end

function rebuild_bayesr_mt_priors!(ann)
    probs = clamp.(cdf.(Normal(), ann.mu), eps(Float64), 1 - eps(Float64))

    p1 = probs[:, 1]
    p2 = probs[:, 2]
    p3 = probs[:, 3]

    pattern00 = 1 .- p1
    pattern11 = p1 .* p2
    pattern10 = p1 .* (1 .- p2) .* p3
    pattern01 = p1 .* (1 .- p2) .* (1 .- p3)

    q11 = probs[:, 4]
    q12 = probs[:, 5]
    q21 = probs[:, 6]
    q22 = probs[:, 7]

    mag1 = hcat(1 .- q11, q11 .* (1 .- q12), q11 .* q12)
    mag2 = hcat(1 .- q21, q21 .* (1 .- q22), q21 .* q22)

    ann.snp_pi[:, :] .= 0.0
    ann.snp_pi[:, annotated_bayesr_mt_state_index([1, 1])] .= pattern00

    for k in 2:4
        ann.snp_pi[:, annotated_bayesr_mt_state_index([k, 1])] .= pattern10 .* mag1[:, k - 1]
        ann.snp_pi[:, annotated_bayesr_mt_state_index([1, k])] .= pattern01 .* mag2[:, k - 1]
    end
    for k in 2:4, l in 2:4
        ann.snp_pi[:, annotated_bayesr_mt_state_index([k, l])] .= pattern11 .* mag1[:, k - 1] .* mag2[:, l - 1]
    end

    row_sums = sum(ann.snp_pi, dims=2)
    ann.snp_pi[:, :] ./= row_sums
    return nothing
end

function bayesc_mt_tree_step_indicators(deltaArray::AbstractVector)
    d1 = Int.(deltaArray[1])
    d2 = Int.(deltaArray[2])
    states = Array{Int}(undef, length(d1))
    for j in eachindex(d1, d2)
        if d1[j] == 0 && d2[j] == 0
            states[j] = 1
        elseif d1[j] == 1 && d2[j] == 0
            states[j] = 2
        elseif d1[j] == 0 && d2[j] == 1
            states[j] = 3
        else
            states[j] = 4
        end
    end

    z1 = Int.(states .!= 1)
    z2 = Int.(states .== 4)
    z3 = Int.(states .== 2)
    active = (
        collect(eachindex(states)),
        findall(!iszero, z1),
        findall(s -> s == 2 || s == 3, states),
    )
    return (z1, z2, z3), active
end

rebuild_bayesc_mt_tree_priors!(ann) = rebuild_bayesc_mt_tree_priors!(ann.snp_pi, ann.mu)

function rebuild_bayesc_mt_tree_priors!(snp_pi, mu)
    probs = clamp.(cdf.(Normal(), mu), eps(Float64), 1 - eps(Float64))
    p1 = view(probs, :, 1)
    p2 = view(probs, :, 2)
    p3 = view(probs, :, 3)
    snp_pi[:, 1] .= 1 .- p1
    snp_pi[:, 2] .= p1 .* (1 .- p2) .* p3
    snp_pi[:, 3] .= p1 .* (1 .- p2) .* (1 .- p3)
    snp_pi[:, 4] .= p1 .* p2
    return nothing
end

function refresh_bayesc_mt_joint_pi_summary!(Mi)
    mean_pi = vec(mean(Mi.annotations.snp_pi, dims=1))
    summary = annotated_bayesc_mt_pi_dict(mean_pi)
    if Mi.π isa AbstractDict
        empty!(Mi.π)
        for (state, prob) in summary
            Mi.π[state] = prob
        end
    else
        Mi.π = summary
    end
    return nothing
end

function update_marker_annotation_priors!(Mi)
    if !has_marker_annotations(Mi)
        return nothing
    end
    ann = Mi.annotations
    if ann.nsteps == 1
        return update_bayesc_binary_priors!(Mi)
    end

    if Mi.method == "BayesR" && Mi.ntraits == 2
        responses, active_sets = bayesr_mt_step_indicators(Mi.δ)
        for step in 1:ann.nsteps
            sample_nested_annotation_probit_step!(ann, step, responses[step], active_sets[step])
        end
        rebuild_bayesr_mt_priors!(ann)
        mean_pi = vec(mean(ann.snp_pi, dims=1))
        if Mi.π isa AbstractVector
            Mi.π .= mean_pi
        else
            Mi.π = mean_pi
        end
        return nothing
    end

    if Mi.method == "BayesR"
        delta = Int.(Mi.δ[1])
        responses, active_sets = bayesr_nested_step_indicators(delta)
        for step in 1:ann.nsteps
            sample_nested_annotation_probit_step!(ann, step, responses[step], active_sets[step])
        end
        rebuild_bayesr_nested_priors!(ann)
        mean_pi = vec(mean(ann.snp_pi, dims=1))
        if Mi.π isa AbstractVector
            Mi.π .= mean_pi
        else
            Mi.π = mean_pi
        end
        return nothing
    end

    if Mi.method == "BayesC" && Mi.ntraits == 2
        responses, active_sets = bayesc_mt_tree_step_indicators(Mi.δ)
        for step in 1:ann.nsteps
            sample_nested_annotation_probit_step!(ann, step, responses[step], active_sets[step])
        end
        rebuild_bayesc_mt_tree_priors!(ann)
        refresh_bayesc_mt_joint_pi_summary!(Mi)
        return nothing
    end

    error("Unsupported annotation configuration.")
end
