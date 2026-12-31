# One workspace per chain. Compress identical binary profiles exactly. The
# counts of selected markers change every pass, the total counts stay fixed.
struct CenteredProbit
    shift::Vector{Float64}
    design::Matrix{Float64}
    precision::Matrix{Float64}
    center::Vector{Float64}
    gram::Matrix{Float64}
    intercept_info::Float64
    score::Vector{Float64}
end

function CenteredProbit(g::ProbitGroups, cfg::BayesCProbit)
    cfg.sweeps == 1 ||
        throw(ArgumentError("Centered BayesC requires one sweep."))
    n, p = length(g.group), length(g.columns) - 1
    n > 0 && p > 0 || throw(ArgumentError("Centered BayesC requires binary annotations."))
    X = zeros(length(g.total), p + 1)
    X[:, 1] .= 1.0
    shift = zeros(p)
    for j in 1:p
        for i in g.columns[j+1]
            X[i, j+1] = 1.0
            shift[j] += g.total[i]
        end
        shift[j] /= n
        0 < shift[j] < 1 || throw(ArgumentError("Annotation $j must be nonconstant."))
        X[:, j+1] .-= shift[j]
    end

    # In the working coordinates b = [a + shift'β; β], the raw coefficients
    # are T*b. The unit determinant leaves the density unchanged, but the
    # induced cross terms in the precision are essential for the raw priors.
    T = Matrix{Float64}(I, p+1, p+1)
    T[1, 2:end] .= .-shift
    # An estimated variance starts at one. Its conditional precision is
    # refreshed from the live chain before each update.
    ridge = isnothing(cfg.slope_sd) ? 1.0 : inv(cfg.slope_sd)^2
    raw_precision = [inv(cfg.intercept_sd^2); fill(ridge, p)]
    P = Matrix(Symmetric(T' * Diagonal(raw_precision) * T))
    center = zeros(p+1)
    center[1] = cfg.intercept_mean
    W = sqrt.(g.total) .* X
    # Algebraically the intercept information is n. Retain the original
    # Gram calculation and the separate slope block product at setup so
    # roundoff does not change seeded trajectories from the benchmark.
    intercept_info = ((W' * W)[1,1] + P[1,1]) - P[1,1]
    slopes = W[:, 2:end]
    gram = Matrix(Symmetric(slopes' * slopes))
    return CenteredProbit(shift, X, P, center, gram, intercept_info, zeros(length(g.total)))
end

# The scalar slice is a displacement from the current centered intercept.
# Its initial width conditions on the indicators and never truncates support.
function _centered_intercept!(st, g, b, fisher)
    mul!(g.eta, st.design, b)
    prior_grad = dot(view(st.precision, :, 1), b - st.center)
    precision = st.precision[1,1]
    width = 3 / sqrt(precision + fisher * st.intercept_info)
    function logp(d)
        v = -(prior_grad*d + 0.5*precision*d*d)
        for i in eachindex(g.eta)
            q = _probit_exclusion(g.eta[i] + d)
            k = g.selected[i]
            v += (g.total[i]-k)*log(q) + k*log1p(-q)
        end
        return v
    end
    level = logp(0.0) - randexp()
    isfinite(level) && isfinite(width) && width > 0 || error("Invalid centered probit slice.")
    lo = -width * rand()
    hi = lo + width
    while logp(lo) > level
        lo-width < lo || error("Centered probit slice underflow.")
        lo -= width
    end
    while logp(hi) > level
        hi+width > hi || error("Centered probit slice overflow.")
        hi += width
    end
    while true
        d = rand()*(hi-lo) + lo
        if logp(d) >= level
            b[1] += d
            return nothing
        end
        d < 0 ? (lo = d) : (hi = d)
    end
end

function _centered_loggradient!(grad, st, g, b)
    mul!(g.eta, st.design, b)
    v = 0.0
    @inbounds for i in eachindex(g.eta)
        z = g.eta[i]
        isfinite(z) || return -Inf
        q = _probit_exclusion(z)
        k, n = g.selected[i], g.total[i]
        v += (n-k)*log(q) + k*log1p(-q)
        # The marker likelihood is constant outside the probability clamp.
        st.score[i] = eps(Float64) < q < 1-eps(Float64) ?
            pdf(Normal(),z)*(k/(1-q) - (n-k)/q) : 0.0
    end
    diff = b - st.center
    mul!(grad, st.precision, diff)
    v -= 0.5 * dot(diff, grad)
    mul!(grad, st.design', st.score, 1.0, -1.0)
    return v
end

function _centered_slopes!(st, g, b, fisher)
    # The Fisher preconditioner depends only on fixed conditioning variables.
    # Use the same triangular transform in both halves of each leapfrog.
    P = view(st.precision, 2:length(b), 2:length(b))
    B = inv(cholesky(Symmetric(P + fisher * st.gram)).U)
    u = randn(length(b)-1)
    grad, prop = similar(b), copy(b)
    step = 0.30 + 0.18*rand()
    g.moves[1] += 1
    start = _centered_loggradient!(grad, st, g, b) - dot(u,u)/2
    isfinite(start) || error("Nonfinite initial density for centered BayesC.")
    stop = -Inf
    for _ in 1:rand(3:6)
        @views u .+= (step/2) .* (B' * grad[2:end])
        @views prop[2:end] .+= step .* (B * u)
        stop = _centered_loggradient!(grad, st, g, prop)
        isfinite(stop) || break
        @views u .+= (step/2) .* (B' * grad[2:end])
    end
    if isfinite(stop) && stop - dot(u,u)/2 - start >= -randexp()
        copyto!(b, prop)
        g.moves[2] += 1
    end
    return nothing
end

function centered_probit!(st::CenteredProbit, mi, ann)
    g = ann.groups::ProbitGroups
    c = ann.coefficients::Vector{Float64}
    length(c) == length(st.center) && all(isfinite, c) ||
        throw(ArgumentError("Invalid annotation coefficients for centered BayesC."))
    estimate = isnothing(ann.probit.slope_sd)
    if estimate
        # Only the slope diagonal varies in T' * Diagonal(precisions) * T.
        # Rebuild from the raw prior each pass so changes cannot accumulate.
        v = ann.variance
        isfinite(v) && v > 0 && isfinite(inv(v)) ||
            throw(ArgumentError("Expected a finite positive annotation slope variance."))
        for j in eachindex(st.shift)
            st.precision[j+1,j+1] = st.precision[1,1]*st.shift[j]^2 + inv(v)
        end
    end
    _group_response!(g, only(mi.δ))
    b = copy(c)
    @views b[1] += dot(st.shift, c[2:end])
    p = (sum(g.selected) + 0.5) / (length(g.group) + 1)
    fisher = pdf(Normal(), quantile(Normal(), p))^2 / (p*(1-p))
    _centered_intercept!(st, g, b, fisher)
    _centered_slopes!(st, g, b, fisher)
    # Rebuild on the raw scale on both acceptance and rejection. The scratch
    # predictor in g.eta may contain the last rejected leapfrog position.
    @views c[2:end] .= b[2:end]
    @views c[1] = b[1] - dot(st.shift, c[2:end])
    _mean_predictors!(g, c)
    _scatter_probit!(g, ann.mu, mi.π)
    # Gibbs update on the raw slopes only. The next staged move holds this
    # variance fixed, and uses it in the conditional slope prior.
    estimate && sample_bayesc_binary_annotation_effect_variance!(ann; better_mixing=true)
    return nothing
end
