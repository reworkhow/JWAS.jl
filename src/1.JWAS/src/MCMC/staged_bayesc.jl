# One staged proposal per eligible pass. A rejected path must leave the
# residual, indicators, effects, annotation model and variance unchanged.
# Keep only one proposed state, plus a ladder per distinct binary profile.
struct StagedBayesC
    residual::Vector{Float32}
    alpha::Vector{Float32}
    beta::Vector{Float32}
    delta::Vector{Float32}
    score::Vector{Float64}
    norms::Vector{Float64}
    deta::Vector{Float64}
    exclusion::Matrix{Float64}
    variance::Vector{Float64}
end

function staged_bayesc_bytes(n, m, ngroups, width, maxstages=24)
    levels = Int128(maxstages) + 1
    return sizeof(Float32)*(Int128(n) + 3*Int128(m)) +
           sizeof(Float64)*(width + levels + (levels+2)*ngroups)
end

function StagedBayesC(w::PackedLocalBayesC, g::ProbitGroups, maxstages::Int=24)
    maxstages > 0 || throw(ArgumentError("The staged move requires at least one stage."))
    backend = w.plain.backend
    m = backend.nMarkers
    length(g.group) == m || throw(DimensionMismatch("Expected one group per marker."))
    norms = zeros(length(g.eta))
    for j in eachindex(g.group)
        norms[g.group[j]] += backend.xpRinvx[j]
    end
    all(x -> isfinite(x) && x >= 0, norms) && any(>(0), norms) ||
        throw(ArgumentError("The staged move requires a nonzero genotype design."))
    a = Vector{Float32}(undef,m)
    return StagedBayesC(Vector{Float32}(undef,backend.nObs),a,similar(a),similar(a),
                        Vector{Float64}(undef,w.config.width),norms,similar(norms),
                        Matrix{Float64}(undef,length(norms),maxstages+1),
                        Vector{Float64}(undef,maxstages+1))
end

# log[q + (1-q) exp(logBF)], q the bounded exclusion probability.
@inline function _staged_logz(q, logBF)
    if -0.5 < logBF < 50
        return log1p((1-q)*expm1(logBF))
    elseif logBF >= 50
        return logBF + log((1-q)+q*exp(-logBF))
    end
    return log(q+(1-q)*exp(logBF))
end

# Along the bridge keep V * sum_j (1-q_j) ||X_j||² fixed. In particular
# the reverse path has the same intermediate variances in reverse order.
function _staged_ladder!(s, g, v, axis, u, shift, stages)
    Q, V = s.exclusion, s.variance
    fill!(s.deta,u)
    if axis != 1
        for i in g.columns[axis]
            s.deta[i] += shift
        end
    end
    V[1] = v
    copyto!(Q,1,g.exclusion,1,length(g.eta))
    scale0 = sum(s.norms[i]*(1-Q[i,1]) for i in eachindex(s.norms))
    for l in 1:stages
        total = 0.0
        # Preserve the original order of arithmetic on each path.
        for i in eachindex(g.eta)
            offset = axis == 1 ? u*l/stages : s.deta[i]*(l/stages)
            q = _probit_exclusion(g.eta[i]+offset)
            Q[i,l+1] = q
            total += s.norms[i]*(1-q)
        end
        V[l+1] = v*(scale0/total)
        isfinite(V[l+1]) && V[l+1] > 0 || error("Invalid staged BayesC variance.")
    end
end

# The matching reverse proposal reverses both windows and markers, using the
# same window origin. At each site the conditional likelihood excluding that
# marker is common to both directions. The prior terms cancel, and likelihood
# ratios telescope over the path, leaving differences of log normalizers.
# Each window traverses all stages before propagating its net change to the
# individual residual. This retains dependence across windows.
function _staged_scan!(rng, state, s, R, groups, stages, forward, plain)
    w = plain ? state.plain : state.shifted
    b = w.backend
    nt = length(w.block_starts)
    invR = 1.0/R
    ratio = 0.0
    off = forward ? 0 : length(w.grams)
    cursor = position(b.io)
    Q, V, score = s.exclusion, s.variance, s.score
    try
        seekstart(b.io)
        for i in (forward ? (1:1:nt) : (nt:-1:1))
            start = w.block_starts[i]
            n = marker_block_width(b,w.block_starts,i)
            if !forward
                seek(b.io,(start-1)*b.stride_bytes)
                off -= n*n
            end
            gram = reshape(view(w.grams,(off+1):(off+n*n)),n,n)
            local_bayesc_project!(view(w.projection,1:n),w,start,n,s.residual,state.lookups)
            copyto!(score,1,w.projection,1,n)
            copyto!(w.delta,1,s.alpha,start,n)
            @inbounds for l in 1:stages
                v, vn = V[l], V[l+1]
                for k in (forward ? (1:1:n) : (n:-1:1))
                    j = start+k-1
                    a = Float64(s.alpha[j])
                    d = Float64(b.xpRinvx[j])
                    h = (score[k]+d*a)*invR
                    z = d*invR
                    post = vn/(1+z*vn)
                    bf = 0.5*(h*h*(v/(1+z*v))-log1p(z*v))
                    bfn = 0.5*(h*h*post-log1p(z*vn))
                    q = Q[groups[j],l+1]
                    logz = _staged_logz(q,bfn)
                    ratio += logz-_staged_logz(Q[groups[j],l],bf)
                    active = rand(rng) < (1-q)*exp(bfn-logz)
                    s.delta[j] = active
                    s.beta[j] = active ? h*post+sqrt(post)*randn(rng) : sqrt(vn)*randn(rng)
                    s.alpha[j] = active ? s.beta[j] : 0
                    change = a-Float64(s.alpha[j])
                    if !iszero(change)
                        @simd for hix in 1:n
                            score[hix] += change*Float64(gram[hix,k])
                        end
                    end
                end
            end
            for k in 1:n
                change = w.delta[k]-s.alpha[start+k-1]
                iszero(change) && continue
                packed_residual!(s.residual,w.packed,(k-1)*b.stride_bytes,change,
                                 b.marker_means[start+k-1],b.centered,state.lookups[1])
            end
            forward && (off += n*n)
        end
    finally
        seek(b.io,cursor)
    end
    return ratio
end

# Commit the exact exclusion probabilities used for the final bridge level.
# Keep this loop specialized even though the parent model can store several
# kinds of inclusion probabilities.
function _staged_scatter!(g, mu, pi, s, stages)
    g.eta .+= s.deta
    _group_response!(g,s.delta)
    copyto!(g.exclusion,view(s.exclusion,:,stages+1))
    for j in eachindex(g.group,mu,pi)
        i = g.group[j]
        mu[j] = g.eta[i]
        pi[j] = g.exclusion[i]
    end
end

# A symmetric shift along the intercept (axis 1) or one slope with a fixed
# intercept offset. The slope index includes the intercept. The step, center
# and direction weights are frozen before any retained draw.
function staged_bayesc!(rng, w::PackedLocalBayesC, geno, r, R, axis::Int,
                        center::Float64, step::Float64, stages::Int,
                        s::StagedBayesC=StagedBayesC(w,geno.annotations.groups,stages))
    ann, G = geno.annotations, geno.G
    g, cfg = ann.groups, ann.probit
    1 <= axis <= length(ann.coefficients) && 1 <= stages < length(s.variance) ||
        throw(ArgumentError("Invalid staged BayesC direction or stage count."))
    G.estimate_variance && !G.estimate_scale ||
        throw(ArgumentError("The staged move requires estimated marker variance with fixed scale."))
    slope_variance = isnothing(cfg.slope_sd) ? ann.variance : cfg.slope_sd^2
    v, df, scale = Float64(G.val), Float64(G.df), Float64(G.scale)
    all(x -> isfinite(x) && x > 0, (v,df,scale,Float64(R),step,slope_variance)) && isfinite(center) ||
        throw(ArgumentError("Invalid staged BayesC variance, prior or step."))
    α, β, δ = only(geno.α), only(geno.β), only(geno.δ)
    shift = step*(0.25+1.5*rand(rng))*(rand(rng,Bool) ? 1.0 : -1.0)
    u = axis == 1 ? shift : -center*shift
    _staged_ladder!(s,g,v,axis,u,shift,stages)
    vn = s.variance[stages+1]

    # The scaled inverse-chi-squared prior on V contributes in log V
    # coordinates, including log(vn/v) for the change of measure.
    a = ann.coefficients[1]
    ratio = -0.5*u*(2*(a-cfg.intercept_mean)+u)/(cfg.intercept_sd^2) -
            0.5*df*(log(vn/v)+scale*(inv(vn)-inv(v)))
    if axis != 1
        ratio -= 0.5*shift*(2*ann.coefficients[axis]+shift)/slope_variance
    end
    copyto!(s.residual,r)
    copyto!(s.alpha,α)
    copyto!(s.beta,β)
    copyto!(s.delta,δ)
    ratio += _staged_scan!(rng,w,s,Float64(R),g.group,stages,rand(rng,Bool),rand(rng,Bool))
    isfinite(ratio) || error("Nonfinite staged BayesC log acceptance.")
    accepted = log(rand(rng)) < ratio
    change = count(isone,s.delta) - count(isone,δ)
    if accepted
        copyto!(r,s.residual)
        copyto!(α,s.alpha)
        copyto!(β,s.beta)
        copyto!(δ,s.delta)
        G.val = vn
        ann.coefficients[1] += u
        axis != 1 && (ann.coefficients[axis] += shift)
        _staged_scatter!(g,ann.mu,geno.π,s,stages)
    end
    return (;accepted,ratio,axis,shift,change)
end
