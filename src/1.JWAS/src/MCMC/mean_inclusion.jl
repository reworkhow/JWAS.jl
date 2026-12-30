# Coordinates (p,b) with p = average Φ(a + Xb). Given p, b determines a.
# Work with an unnormalized probability sum and the smaller tail for precision.
function _mean_predictors!(w, c)
    fill!(w.eta,c[1])
    @inbounds for j in 2:length(c), g in w.columns[j]
        w.eta[g] += c[j]
    end
    return w.eta
end

function _mean_mass(w, shift, upper)
    mass = deriv = 0.0
    @inbounds for g in eachindex(w.eta)
        z = w.eta[g] + shift
        n = w.total[g]
        mass += n * cdf(Normal(), upper ? -z : z)
        deriv += n * pdf(Normal(),z)
    end
    return mass, deriv
end

# min and max changes to the linear predictors give a valid bracket.
# c[1] is the previous intercept. w.eta contains the NEW predictors at c[1].
function _mean_shift(w,target,upper,lo,hi)
    x = clamp(0.0,lo,hi)
    for _ in 1:55
        mass, d = _mean_mass(w,x,upper)
        residual = upper ? target-mass : mass-target
        abs(residual) <= 2e-13*target && return x
        if residual > 0
            hi = x
        else
            lo = x
        end
        trial = x - residual/d
        x = lo < trial < hi ? trial : (lo+hi)*0.5
    end
    return NaN
end

# Conditional log density with the inverse Jacobian. grad[2:end] is the
# derivative at fixed p. The implicit derivative of a wrt b_j is -D_j / D.
function _mean_loggradient!(grad,w,c,prec,config,weights,score)
    D = 0.0
    v = -0.5 * abs2((c[1]-config.intercept_mean)/config.intercept_sd)
    @inbounds for g in eachindex(w.eta)
        z = w.eta[g]
        k = w.selected[g]
        n = w.total[g]
        q = _probit_exclusion(z)
        f = pdf(Normal(),z)
        weights[g] = n*f
        D += weights[g]
        v += (n-k)*log(q) + k*log1p(-q)
        score[g] = eps(Float64) < q < 1-eps(Float64) ? f*(k/(1-q) - (n-k)/q) : 0.0
    end
    D > 0 && isfinite(D) || return -Inf
    v -= log(D)
    ga = -(c[1]-config.intercept_mean)/abs2(config.intercept_sd)
    @inbounds for g in eachindex(score)
        score[g] += w.eta[g]*weights[g]/D
        ga += score[g]
    end
    grad[1] = 0.0
    @inbounds for j in 2:length(c)
        v -= 0.5*prec*abs2(c[j])
        delta = -prec*c[j]
        for g in w.columns[j]
            delta += score[g] - ga*(weights[g]/D)
        end
        grad[j] = delta
    end
    return v
end

function _mean_inclusion!(w::ProbitGroups,c,variance,config)
    _mean_predictors!(w,c)
    # Exact scalar p transition via its monotone inverse. Here the change of
    # variables cancels, but the b transition below must include 1/D.
    c[1] = _slice_coefficient!(w,1,c[1],config.intercept_mean,inv(abs2(config.intercept_sd)))
    length(c)==1 && return
    upper = first(_mean_mass(w,0.0,false)) > length(w.group)/2
    target = first(_mean_mass(w,0.0,upper))
    target > 0 || return
    weights = similar(w.eta)
    score = similar(w.eta)
    oldeta = similar(w.eta)
    proposed = copy(c)
    grad = similar(c)
    precision = inv(variance)
    step = zeros(length(c))
    # This metric depends only on the fixed conditioning variables.
    epsilon = 0.38 + 0.19*rand()
    @inbounds for j in 2:length(c)
        active = sum(g -> w.selected[g], w.columns[j]; init=0)
        total = sum(g -> w.total[g], w.columns[j]; init=0)
        step[j] = epsilon / sqrt(precision + 4 + 9*min(active,total-active))
    end
    u = randn(length(c))
    u[1] = 0.0
    start = _mean_loggradient!(grad,w,c,precision,config,weights,score) - dot(u,u)/2
    isfinite(start) || return
    nsteps = rand(3:6)
    w.moves[1] += 1
    stop = -Inf
    for _ in 1:nsteps
        @. u += 0.5*step*grad
        @. proposed += step*u
        copyto!(oldeta,w.eta)
        _mean_predictors!(w,proposed)
        lo, hi = Inf,-Inf
        @inbounds for g in eachindex(w.eta)
            change = oldeta[g]-w.eta[g]
            lo, hi = min(lo,change), max(hi,change)
        end
        shift = _mean_shift(w,target,upper,lo,hi)
        if !isfinite(shift)
            stop = -Inf
            break
        end
        proposed[1] += shift
        w.eta .+= shift
        stop = _mean_loggradient!(grad,w,proposed,precision,config,weights,score)
        isfinite(stop) || break
        @. u += 0.5*step*grad
    end
    if isfinite(stop) && stop - dot(u,u)/2 - start >= -randexp()
        copyto!(c,proposed)
        w.moves[2] += 1
    end
    _mean_predictors!(w,c)
    return nothing
end
