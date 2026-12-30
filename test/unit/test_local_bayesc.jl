using Test, JWAS, Random, LinearAlgebra, Statistics, Distributions

@testset "Local Gaussian BayesC support and effects" begin
    # Column 3 duplicates column 1. Several cross-window genotype products
    # are nonzero for each of the partitions used below.
    X = Float64[1 1 1 0 1 0; 2 0 2 0 2 1; 1 2 1 1 0 2; 0 0 0 1 0 0;
                1 1 1 2 1 1; 1 2 1 1 0 1; 2 1 2 0 1 0]
    X .-= mean(X, dims=1)
    y = [0.3, 1.2, -0.4, 0.7, -0.3, -0.2, 0.6]
    q = [0.55, 0.39, 0.68, 0.72, 0.41, 0.65]
    m = size(X, 2)
    R, V = 0.81, 0.51
    Q = X'X
    sets = [findall(j -> !iszero(bits & (1 << (j-1))), 1:m) for bits in 0:2^m-1]
    index_of(sites) = 1 + sum(j -> 1 << (j-1), sites; init=0)
    @test X[:,1] == X[:,3] && abs(Q[1,5]) > 0.1

    # Independently integrate the Gaussian effects in phenotype space.
    function target(sites)
        W = X[:,sites]
        A = Symmetric(R*I + V*(W*W'))
        mass = pdf(MvNormal(A), y) * prod(j in sites ? 1-q[j] : q[j] for j in 1:m)
        mu = zeros(m)
        mu[sites] = V * W' * (A \ y)
        cov = zeros(m, m)
        cov[sites,sites] = V*I - V^2 * W' * (A \ W)
        return (; mass, mu, second=cov + mu*mu')
    end
    ref = target.(sets)
    prob = normalize([v.mass for v in ref], 1)
    expected = sum(p*v.mu for (p,v) in zip(prob, ref))
    second = sum(p*v.second for (p,v) in zip(prob, ref))

    @testset "Marginal odds and detailed balance over all 64 supports" begin
        w = JWAS.LocalBayesCScratch(m)
        w.h .= X'y
        λ = R/V
        P = zeros(length(sets), length(sets))
        for (i,S) in enumerate(sets), drop in [0; S]
            T = filter(!=(drop), S)
            k = length(T)
            copyto!(w.active, T)
            JWAS._local_bayesc_factor!(w, Q, λ, k)
            weights = zeros(length(sets))
            weights[index_of(T)] = 1
            for j in setdiff(1:m, T)
                idx = index_of([T; j])
                bf = JWAS._local_bayesc_logbf!(w, Q, λ, log(λ), inv(R), k, j)
                ratio = exp(bf) * (1-q[j])/q[j]
                @test ratio ≈ prob[idx]/prob[index_of(T)] rtol=1e-12
                weights[idx] = ratio * (k+1)/(k+2)
            end
            P[i,:] .+= weights ./ sum(weights) ./ (length(S)+1)
        end
        @test maximum(abs, sum(P,dims=2) .- 1) < 1e-14
        @test maximum(abs, P' * prob - prob) < 1e-14
        @test maximum(abs, prob .* P - (prob .* P)') < 1e-14
    end

    # Propagate changes through the actual individual residual between windows.
    # Check predicted active-effect moments and inactive auxiliary prior draws.
    function check_draws(T, windows)
        rng = MersenneTwister(35102)
        w = JWAS.LocalBayesCScratch(m)
        a, b, d = zeros(T,m), zeros(T,m), zeros(T,m)
        gram = T.(Q)
        cnt = zeros(Int, length(sets))
        sum1, sum2 = zeros(m), zeros(m,m)
        inactive, aux1, aux2 = zeros(Int,m), zeros(m), zeros(m)
        n = 60_000
        for it in 1:n+500
            for r in windows
                tile = view(X, :, r)
                s = T.(tile' * (y - X*a))
                tries, changes = JWAS.local_bayesc_window!(rng, w, s, view(gram,r,r), R,
                    view(a,r), view(b,r), view(d,r), view(q,r), V, 3)
                if it % 1000 == 0
                    @test s ≈ tile' * (y - X*a) atol=(T === Float32 ? 5e-6 : 1e-12)
                    @test tries == 3 && 0 <= changes <= tries
                    @test a == b .* d
                end
            end
            it <= 500 && continue
            idx = 1
            for j in 1:m
                if isone(d[j])
                    idx += 1 << (j-1)
                else
                    inactive[j] += 1
                    aux1[j] += b[j]
                    aux2[j] += b[j]^2
                end
                sum1[j] += a[j]
                for l in 1:m
                    sum2[j,l] += a[j]*a[l]
                end
            end
            cnt[idx] += 1
        end
        @test cnt[1] > 0 && cnt[end] > 0
        @test maximum(abs, cnt ./ n - prob) < 0.009
        @test maximum(abs, sum1 ./ n - expected) < 0.016
        @test maximum(abs, sum2 ./ n - second) < 0.016
        @test maximum(abs, aux1 ./ inactive) < 0.025
        @test maximum(abs, aux2 ./ inactive .- V) < 0.025
    end
    @testset "One window and three dependent partial windows" begin
        check_draws(Float64, [1:6])
        check_draws(Float32, [1:2, 3:5, 6:6])
    end

    # Specialize the fixture on element type. Otherwise the older Julia
    # compilers can box the closure's returned (rounds, changes) tuple.
    function check_workspace(::Type{T}) where {T}
        rng = MersenneTwister(720)
        W = randn(rng, T, 17, 51)
        G = W'W
        b = randn(rng, T, 51)
        d = ones(T, 51)
        a = copy(b)
        x = randn(rng, T, 17)
        s = W' * (x - W*a)
        p = zeros(51)
        r = 5:46
        w = JWAS.LocalBayesCScratch(length(r))
        @test JWAS.local_bayesc_scratch_bytes(length(r)) ==
              sum(sizeof(getfield(w, f)) for f in fieldnames(typeof(w)))
        step() = @views JWAS.local_bayesc_window!(rng, w, s[r], G[r,r], R, a[r], b[r],
                                                    d[r], p[r], V, 4)
        old = copy(a)
        @test step() == (4,0)
        @test (@allocated step()) == 0
        @test a != old && a == b .* d
        @test a[setdiff(1:51,r)] == old[setdiff(1:51,r)]
        @test s[r] ≈ W[:,r]' * (x - W*a) atol=(T === Float32 ? 1e-4 : 1e-11)
        p[r] .= 1
        @test step() == (4,0)
        @test all(iszero, a[r]) && all(iszero, d[r]) && !all(iszero, b[r])
        @test s[r] ≈ W[:,r]' * (x - W*a) atol=(T === Float32 ? 1e-4 : 1e-11)
        p[first(r)] = NaN
        @test_throws ArgumentError step()
        @test_throws DimensionMismatch JWAS.local_bayesc_window!(rng,w,s,G,R,a,b,d,p,V,4)
    end
    @testset "No per-window allocation, dense and empty support, invalid settings" begin
        check_workspace(Float32)
        check_workspace(Float64)
        @test_throws ArgumentError JWAS.LocalBayesCScratch(0)
        @test_throws OverflowError JWAS.local_bayesc_scratch_bytes(typemax(Int))
        w = JWAS.LocalBayesCScratch(m)
        rng = MersenneTwister(13)
        @test_throws ArgumentError JWAS.local_bayesc_window!(rng,w,X'y,Q,R,
            zeros(m),zeros(m),zeros(m),q,V,0)
        @test_throws ArgumentError JWAS.local_bayesc_window!(rng,w,X'y,Q,0.0,
            zeros(m),zeros(m),zeros(m),q,V,4)
    end
end
