include("annotation_coordinates.jl")
include("probit_slice.jl")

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
the intercept has a flat prior unless a proper prior is configured. Slopes are shrunken by
`ann.variance`.
"""
function gibbs_update_bayesc_binary_annotation_coefficients!(ann)
    latent_residual = resize!(ann.work.residual, length(ann.mu))
    latent_residual .= ann.liability .- ann.mu
    gibbs_update_binary_probit_annotation_coefficients!(
        ann.coefficients,
        ann.design_matrix,
        latent_residual,
        ann.variance,
        ann.order, ann.shuffle_annotations, nothing, ann.work, _probit_config(ann),
    )
    annotation_predict!(ann.mu, ann.design_matrix, ann.coefficients, ann.work)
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
- the intercept uses a flat prior by default or a configured Normal prior
- slopes use `α_k ~ N(0, σ^2_α)`
"""
function gibbs_update_binary_probit_annotation_coefficients!(coeffs::AbstractVector,
                                                             X::AbstractMatrix,
                                                             latent_residual::AbstractVector,
                                                             coef_prior_var::Real,
                                                             order=2:size(X, 2),
                                                             shuffle_annotations=false,
                                                             active=nothing,
                                                             work=AnnotationWorkspace(),
                                                             probit=nothing)
    nobs = length(latent_residual)
    nobs == 0 && return nothing

    old_sample = coeffs[1]
    rhs = sum(latent_residual) + nobs * old_sample
    inv_lhs = 1.0 / nobs
    if !isnothing(probit)
        precision = inv(abs2(probit.intercept_sd))
        rhs += precision * probit.intercept_mean
        inv_lhs = inv(nobs + precision)
    end
    ahat = inv_lhs * rhs
    coeffs[1] = randn() * sqrt(inv_lhs) + ahat
    latent_residual .+= old_sample - coeffs[1]

    shuffle_annotations && shuffle!(order)
    annotation_slopes!(coeffs, X, latent_residual, coef_prior_var, order, active, work)
    return nothing
end

"""
    sample_annotation_effect_variance(coeffs, prior)

Draw the shared variance from its inverse-gamma conditional given the K
raw slopes. Exclude the intercept from both the sum of squares and K.
The one-argument form retains the original IG(1, 1) update.
"""
function sample_annotation_effect_variance(coeffs::AbstractVector, prior=_ANNOTATION_IG)
    slopes = view(coeffs, 2:length(coeffs))
    return (sum(abs2, slopes) + 2 * prior.scale) / rand(Chisq(length(slopes) + 2 * prior.shape))
end

function sample_annotation_effect_variance!(variance::AbstractVector, step::Integer, coeffs::AbstractVector)
    variance[step] = sample_annotation_effect_variance(coeffs)
    return nothing
end

function sample_bayesc_binary_annotation_effect_variance!(ann; better_mixing::Bool=false)
    length(ann.coefficients) > 1 || return nothing
    prior = _slope_variance_prior(_probit_config(ann); better_mixing)
    ann.variance = sample_annotation_effect_variance(ann.coefficients, prior)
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

"""Sample the single-trait BayesC annotation model and refresh each marker's exclusion probability."""
function update_bayesc_binary_annotation_model!(Mi)
    ann = Mi.annotations
    ann isa ProbitAnnotations && return _configured_probit!(Mi, ann, ann.probit)
    # The liability sampler also sets the truncation bounds.
    sample_bayesc_binary_liabilities!(Mi)
    gibbs_update_bayesc_binary_annotation_coefficients!(ann)
    sample_bayesc_binary_annotation_effect_variance!(ann)
    if !(Mi.π isa AbstractVector && length(Mi.π) == length(ann.mu))
        Mi.π = similar(ann.mu)
    end
    Mi.π .= clamp.(1 .- cdf.(Normal(), ann.mu), eps(Float64), 1 - eps(Float64))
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
    z1 = delta .> 1
    z2 = delta .> 2
    z3 = delta .> 3
    active = (
        eachindex(delta),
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

    z1 = any_active
    z2 = shared
    z3 = active1 .& singleton
    z4 = c1 .>= 3
    z5 = c1 .== 4
    z6 = c2 .>= 3
    z7 = c2 .== 4

    active = (
        eachindex(c1),
        findall(any_active),
        findall(singleton),
        findall(active1),
        findall(z4),
        findall(active2),
        findall(z6),
    )
    return (z1, z2, z3, z4, z5, z6, z7), active
end

"""
    sample_nested_annotation_probit_step!(ann, step, response, active)

Sample one binary probit regression for the active SNPs in a nested
BayesC or BayesR annotation model. The caller rebuilds marker probabilities
after sampling all steps.
"""
function sample_nested_annotation_probit_step!(ann, step::Integer, response::AbstractVector{<:Integer}, active::AbstractVector{<:Integer})
    # A direct caller can supply freshly changed coefficients.
    annotation_predict!(view(ann.mu, :, step), ann.design_matrix, view(ann.coefficients, :, step), ann.work)
    return _sample_nested_annotation_probit_step!(ann, step, response, active)
end

# Production models initialize mu with the starting predictor. Each completed
# update refreshes it for every marker, including currently inactive rows.
function _sample_nested_annotation_probit_step!(ann, step, response, active)
    coeffs = view(ann.coefficients, :, step)
    ann.lower_bound[:, step] .= -Inf
    ann.upper_bound[:, step] .= Inf
    isempty(active) && return nothing

    X = ann.design_matrix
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

    latent_residual = resize!(ann.work.residual, length(active))
    latent_residual .= liability_active .- mu_active
    subset = active isa Base.OneTo && length(active) == size(X, 1) ? nothing : active
    gibbs_update_binary_probit_annotation_coefficients!(
        coeffs, X, latent_residual, ann.variance[step],
        ann.order, ann.shuffle_annotations, subset, ann.work,
    )

    if size(X, 2) > 1
        sample_annotation_effect_variance!(ann.variance, step, coeffs)
    end

    annotation_predict!(view(ann.mu, :, step), X, coeffs, ann.work)
    return nothing
end

@inline annotation_probability(x) = clamp(cdf(Normal(), x), eps(Float64), 1 - eps(Float64))

"""
Convert three conditional probit predictors to four BayesR class probabilities
per SNP. For conditional probabilities `(p1, p2, p3)`, the result is
`(1-p1, p1*(1-p2), p1*p2*(1-p3), p1*p2*p3)`.
"""
rebuild_bayesr_nested_probabilities!(ann) = rebuild_bayesr_nested_probabilities!(ann.snp_pi, ann.mu)

function rebuild_bayesr_nested_probabilities!(snp_pi, mu)
    for i in axes(mu, 1)
        p1, p2, p3 = ntuple(k -> annotation_probability(mu[i, k]), 3)
        snp_pi[i, 1] = 1 - p1
        snp_pi[i, 2] = p1 * (1 - p2)
        snp_pi[i, 3] = p1 * p2 * (1 - p3)
        snp_pi[i, 4] = p1 * p2 * p3
    end
    return nothing
end

"""Convert seven conditional probit predictors to 16 joint BayesR class probabilities per SNP."""
rebuild_bayesr_mt_probabilities!(ann) = rebuild_bayesr_mt_probabilities!(ann.snp_pi, ann.mu)

function rebuild_bayesr_mt_probabilities!(snp_pi, mu)
    # Reconstruct one row at a time. The seven probit probabilities and
    # both magnitude distributions then fit in fixed-size tuples.
    for i in axes(mu, 1)
        p1, p2, p3, q11, q12, q21, q22 = ntuple(k -> annotation_probability(mu[i, k]), 7)
        pattern11 = p1 * p2
        pattern10 = p1 * (1 - p2) * p3
        pattern01 = p1 * (1 - p2) * (1 - p3)
        mag1 = (1.0, 1 - q11, q11 * (1 - q12), q11 * q12)
        mag2 = (1.0, 1 - q21, q21 * (1 - q22), q21 * q22)
        total = 0.0
        for (j, (k, l)) in enumerate(ANNOTATED_BAYESR_MT_STATES)
            pattern = k == 1 ? (l == 1 ? 1 - p1 : pattern01) : (l == 1 ? pattern10 : pattern11)
            prob = pattern * mag1[k] * mag2[l]
            snp_pi[i, j] = prob
            total += prob
        end
        for j in axes(snp_pi, 2)
            snp_pi[i, j] /= total
        end
    end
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

    z1 = states .!= 1
    z2 = states .== 4
    z3 = states .== 2
    active = (
        eachindex(states),
        findall(!iszero, z1),
        findall(s -> s == 2 || s == 3, states),
    )
    return (z1, z2, z3), active
end

"""Convert three conditional probit predictors to BayesC probabilities in 00, 10, 01, 11 order."""
rebuild_bayesc_mt_tree_probabilities!(ann) = rebuild_bayesc_mt_tree_probabilities!(ann.snp_pi, ann.mu)

function rebuild_bayesc_mt_tree_probabilities!(snp_pi, mu)
    for i in axes(mu, 1)
        p1, p2, p3 = ntuple(k -> annotation_probability(mu[i, k]), 3)
        snp_pi[i, 1] = 1 - p1
        snp_pi[i, 2] = p1 * (1 - p2) * p3
        snp_pi[i, 3] = p1 * (1 - p2) * (1 - p3)
        snp_pi[i, 4] = p1 * p2
    end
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

"""
    update_marker_annotation_model!(Mi)

Use the sampled marker states to update the annotation liabilities, coefficients
and slope variances. Refresh the marker probabilities for the next sweep.
Single-trait BayesC stores exclusion probabilities in `Mi.π`. For the nested
models `Mi.annotations.snp_pi` holds the probabilities and `Mi.π` their means.
"""
function update_marker_annotation_model!(Mi)
    if !has_marker_annotations(Mi)
        return nothing
    end
    ann = Mi.annotations
    if ann.nsteps == 1
        return update_bayesc_binary_annotation_model!(Mi)
    end

    if Mi.method == "BayesR" && Mi.ntraits == 2
        responses, active_sets = bayesr_mt_step_indicators(Mi.δ)
        for step in 1:ann.nsteps
            _sample_nested_annotation_probit_step!(ann, step, responses[step], active_sets[step])
        end
        rebuild_bayesr_mt_probabilities!(ann)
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
            _sample_nested_annotation_probit_step!(ann, step, responses[step], active_sets[step])
        end
        rebuild_bayesr_nested_probabilities!(ann)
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
            _sample_nested_annotation_probit_step!(ann, step, responses[step], active_sets[step])
        end
        rebuild_bayesc_mt_tree_probabilities!(ann)
        refresh_bayesc_mt_joint_pi_summary!(Mi)
        return nothing
    end

    error("Unsupported annotation configuration.")
end
