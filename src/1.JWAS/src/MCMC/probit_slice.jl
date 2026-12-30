# Marginalize the auxiliary liabilities conditional on the sampled marker states.
# Repeat identical rows exactly via their binomial counts. Clamp probabilities
# as in the marker kernel and use the same q for evaluation and prediction.
@inline _probit_exclusion(x) = clamp(ccdf(Normal(),x), eps(Float64), 1-eps(Float64))

function _group_response!(w::ProbitGroups, delta)
    length(delta) == length(w.group) || throw(DimensionMismatch("Wrong marker count."))
    fill!(w.selected,0)
    for i in eachindex(delta,w.group)
        if isone(delta[i])
            w.selected[w.group[i]] += 1
        elseif !iszero(delta[i])
            throw(ArgumentError("Expected binary inclusion indicators."))
        end
    end
end

function _probit_logdensity(w::ProbitGroups, column, offset, mean, precision, x)
    value = -0.5 * precision * abs2(x - mean)
    dx = x - offset
    @inbounds for g in column
        q = _probit_exclusion(w.eta[g]+dx)
        k = w.selected[g]
        value += (w.total[g]-k) * log(q)
        k > 0 && (value += k * log1p(-q))
    end
    return value
end

function _slice_coefficient!(w::ProbitGroups, j, current, mean, precision)
    column = w.columns[j]
    on = off = 0
    @inbounds for g in column
        on += w.selected[g]
        off += w.total[g] - w.selected[g]
    end
    # Depends only on the conditioning variables. Full stepping out makes
    # this a tuning scale, never a truncation of the coefficient's support.
    width = 3 / sqrt(precision + 5 * min(on,off))
    logp(x) = _probit_logdensity(w, column, current, mean, precision, x)
    level = logp(current) - randexp()
    isfinite(level) && isfinite(width) && width>0 || error("Nonfinite probit slice.")
    lo = current - width * rand()
    hi = lo + width
    while logp(lo) > level
        lo-width < lo || error("Probit slice underflow.")
        lo -= width
    end
    while logp(hi) > level
        hi+width > hi || error("Probit slice overflow.")
        hi += width
    end
    while true
        candidate = lo + rand() * (hi-lo)
        if logp(candidate) >= level
            @inbounds for g in column
                w.eta[g] += candidate-current
            end
            return candidate
        end
        if candidate < current
            lo = candidate
        else
            hi = candidate
        end
    end
end

function _probit_slice!(w::ProbitGroups, coefficients, variance, order, shuffle_slopes, config)
    # Rebuild from coefficients every sweep to avoid cumulative drift.
    fill!(w.eta,coefficients[1])
    @inbounds for j in 2:length(coefficients), g in w.columns[j]
        w.eta[g] += coefficients[j]
    end
    coefficients[1] = _slice_coefficient!(w,1,coefficients[1],config.intercept_mean,
                                         inv(abs2(config.intercept_sd)))
    shuffle_slopes && shuffle!(order)
    for j in order
        coefficients[j] = _slice_coefficient!(w,j,coefficients[j],0.0,inv(variance))
    end
end

function _scatter_probit!(w::ProbitGroups, mu, pi)
    w.exclusion .= _probit_exclusion.(w.eta)
    @inbounds for i in eachindex(w.group,mu,pi)
        g = w.group[i]
        mu[i] = w.eta[g]
        pi[i] = w.exclusion[g]
    end
end

include("mean_inclusion.jl")

function _configured_probit!(Mi, ann, config::BayesCProbit)
    if config.sampler in (:auto,:slice,:mean)
        isnothing(ann.groups) && (ann.groups = ProbitGroups(ann.design_matrix))
        _group_response!(ann.groups,Mi.δ[1])
    end
    for _ in 1:config.sweeps
        if config.sampler === :mean
            _mean_inclusion!(ann.groups,ann.coefficients,ann.variance,config)
        elseif config.sampler in (:auto,:slice)
            _probit_slice!(ann.groups,ann.coefficients,ann.variance,ann.order,
                           ann.shuffle_annotations,config)
        else
            sample_bayesc_binary_liabilities!(Mi)
            gibbs_update_bayesc_binary_annotation_coefficients!(ann)
        end
        isnothing(config.slope_sd) && sample_bayesc_binary_annotation_effect_variance!(ann)
    end
    if config.sampler in (:auto,:slice,:mean)
        _scatter_probit!(ann.groups,ann.mu,Mi.π)
    else
        Mi.π .= _probit_exclusion.(ann.mu)
    end
    return nothing
end
