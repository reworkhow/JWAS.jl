# One conditional marker-set update for a single-trait Gaussian BayesC model.
# The partial response includes all effects outside the current window. The
# caller propagates the window's net change into the individual-level residual.

function _local_triangle_length(width::Int)
    width > 0 || throw(ArgumentError("Local BayesC window width must be positive."))
    return Base.checked_mul(width, Base.checked_add(width, 1)) ÷ 2
end

# Count array payloads for the packed workspace guard. Reserve the worst case
# (all sites active) once per chain, never per proposal or per window.
function local_bayesc_scratch_bytes(width::Int)
    n = _local_triangle_length(width)
    vectors = Base.checked_mul(width, sizeof(Int) + sizeof(Bool) + 4*sizeof(Float64))
    return Base.checked_add(vectors, Base.checked_mul(n, sizeof(Float64)))
end

struct LocalBayesCScratch
    active::Vector{Int}
    included::Vector{Bool}
    h::Vector{Float64}
    logodds::Vector{Float64}
    z::Vector{Float64}
    u::Vector{Float64}
    L::Vector{Float64}

    function LocalBayesCScratch(width::Int; exchange_width::Int=width)
        width > 0 && 0 <= exchange_width <= width ||
            throw(ArgumentError("Invalid Local BayesC scratch dimensions."))
        n = iszero(exchange_width) ? 0 : _local_triangle_length(exchange_width)
        h = Vector{Float64}(undef, width)
        z = Vector{Float64}(undef, exchange_width)
        new(Vector{Int}(undef, exchange_width), Vector{Bool}(undef, exchange_width),
            h, similar(h), z, similar(z), Vector{Float64}(undef, n))
    end
end

# Row-major packed lower triangle with reciprocal diagonal entries.
@inline _local_row(i) = (i * (i - 1)) >> 1

# For retained set T, factor Q[T,T] + λI = LL' and solve Lz = h[T].
# All small solves use Float64 even when the genotype tile uses Float32.
function _local_bayesc_factor!(w, Q, λ, k)
    L, z, active = w.L, w.z, w.active
    @inbounds for i in 1:k
        j = active[i]
        ii = _local_row(i)
        d = Float64(Q[j,j]) + λ
        b = w.h[j]
        for l in 1:i-1
            ll = _local_row(l)
            x = Float64(Q[j,active[l]])
            for r in 1:l-1
                x -= L[ii+r] * L[ll+r]
            end
            x *= L[ll+l]
            L[ii+l] = x
            d -= x*x
            b -= x*z[l]
        end
        d > 0 && isfinite(d) || error("Local BayesC precision is not positive definite.")
        L[ii+i] = inv(sqrt(d))
        z[i] = b * L[ii+i]
    end
    return nothing
end

# Integrate out every retained effect. The Schur complement and adjusted score
# require one triangular solve Lu = Q[T,j] per candidate, with no matrix inverse.
@inline function _local_bayesc_logbf!(w, Q, λ, logλ, invR, k, j)
    L, u = w.L, w.u
    d = Float64(Q[j,j]) + λ
    b = w.h[j]
    @inbounds for l in 1:k
        ll = _local_row(l)
        x = Float64(Q[j,w.active[l]])
        for r in 1:l-1
            x -= L[ll+r] * u[r]
        end
        x *= L[ll+l]
        u[l] = x
        d -= x*x
        b -= x*w.z[l]
    end
    d > 0 && isfinite(d) || error("Invalid conditional precision in local BayesC.")
    return 0.5 * (logλ - log(d) + invR*b*b/d)
end

# Draw the auxiliary set uniformly among retaining everything or dropping
# exactly one of the current k active sites. The next support is T or T+j.
function _local_bayesc_round!(rng, w, Q, λ, logλ, invR, k, width)
    drop = rand(rng, 0:k)
    lost = 0
    if drop != 0
        lost = w.active[drop]
        w.active[drop] = w.active[k]
        w.included[lost] = false
        k -= 1
    end
    _local_bayesc_factor!(w, Q, λ, k)
    # k is now |T|. P(aux=T | S=T+j) / P(aux=T | S=T) = (k+1)/(k+2).
    adjust = log((k+1)/(k+2))
    best = -log(randexp(rng))  # Gumbel-max, T itself has relative mass one
    add = 0
    @inbounds for j in 1:width
        (w.included[j] || w.logodds[j] == -Inf) && continue
        bf = _local_bayesc_logbf!(w, Q, λ, logλ, invR, k, j)
        weight = adjust + w.logodds[j] + bf - log(randexp(rng))
        if weight > best
            best, add = weight, j
        end
    end
    if add != 0
        k += 1
        w.active[k] = add
        w.included[add] = true
    end
    return k, add != lost
end

# Redraw every effect in the selected set jointly using L'β = z + sqrt(R) ξ.
function _local_bayesc_draw!(rng, w, Q, λ, k, β, sdR)
    _local_bayesc_factor!(w, Q, λ, k)
    @inbounds for i in k:-1:1
        b = w.z[i] + sdR * randn(rng)
        for l in i+1:k
            b -= w.L[_local_row(l)+i] * w.u[l]
        end
        w.u[i] = b * w.L[_local_row(i)+i]
        β[w.active[i]] = w.u[i]
    end
    return nothing
end

"""
    local_bayesc_window!(rng, scratch, score, Q, R, α, β, δ, q, V, rounds)

One conditional update on matching one-based views of a single window. On
entry, Q = X'X is symmetric and score = X'r, where r is the current individual
residual including effects in this window. q contains exclusion probabilities.
R is residual variance, V is common active-marker variance. On return, score
reflects the new α. The caller must still apply the change in α to r before
visiting any other window. Returns (rounds, number of support changes).
"""
function local_bayesc_window!(rng, w::LocalBayesCScratch, score, Q, R, α, β, δ, q, V, rounds::Int)
    Base.require_one_based_indexing(score, Q, α, β, δ, q)
    width = length(score)
    0 < width <= length(w.active) && size(Q) == (width, width) &&
        length(α) == length(β) == length(δ) == length(q) == width ||
        throw(DimensionMismatch("Local BayesC window, scratch or state dimensions differ."))
    rounds > 0 || throw(ArgumentError("Local BayesC requires a positive round count."))
    r, v = Float64(R), Float64(V)
    λ = r/v
    r > 0 && v > 0 && 0 < λ < Inf && isfinite(inv(r)) ||
        throw(ArgumentError("Invalid local BayesC variances."))
    invR, logλ = inv(r), log(λ)

    k = 0
    @inbounds for j in 1:width
        qj = Float64(q[j])
        0 <= qj <= 1 || throw(ArgumentError("Invalid BayesC exclusion probability."))
        w.h[j] = Float64(score[j])
        w.logodds[j] = log1p(-qj) - log(qj)
        w.included[j] = iszero(qj) || (!isone(qj) && !iszero(δ[j]))
        if w.included[j]
            k += 1
            w.active[k] = j
        end
    end
    # Remove the entire window once. Hold this partial phenotype fixed through
    # all auxiliary draws even when the selected set changes.
    @inbounds for j in 1:width
        a = Float64(α[j])
        iszero(a) && continue
        @simd for i in 1:width
            w.h[i] += Float64(Q[i,j]) * a
        end
    end
    changes = 0
    for _ in 1:rounds
        k, changed = _local_bayesc_round!(rng, w, Q, λ, logλ, invR, k, width)
        changes += changed
    end
    _local_bayesc_draw!(rng, w, Q, λ, k, β, sqrt(r))

    # Refresh inactive auxiliary effects too. Compute scores using the stored
    # (possibly rounded) effects and one final rounding per score.
    sdv = sqrt(v)
    @inbounds for j in 1:width
        δ[j] = w.included[j]
        if w.included[j]
            α[j] = β[j]
            a = Float64(α[j])
            @simd for i in 1:width
                w.h[i] -= Float64(Q[i,j]) * a
            end
        else
            β[j] = sdv * randn(rng)
            α[j] = 0
        end
    end
    copyto!(score, 1, w.h, 1, width)
    return rounds, changes
end
