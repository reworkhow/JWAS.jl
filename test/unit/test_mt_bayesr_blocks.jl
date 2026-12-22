using Test, JWAS, LinearAlgebra, Random, Distributions

@testset "Two-trait BayesR shared block boundaries" begin
    panel(p) = (; method="BayesR", ntraits=2, nMarkers=p, nObs=16)
    schedule(p, blocks) = JWAS.resolve_mcmc_schedule(
        (; M=[panel(7), panel(p)]), 32, 1, 1, blocks, false)
    @test schedule(8, true).fast_blocks == [1, 5]
    @test schedule(10, [1, 3, 6]).fast_blocks == [1, 3, 6]
    @test_throws ArgumentError schedule(4, [1, 5])
    @test_throws ArgumentError schedule(10, 4)
end

@testset "Two-trait BayesR block projections and residuals" begin
    # Reference the same draw order using individual residuals. Recompute
    # X * alpha from scratch before each marker, without using a block Gram.
    function direct_sweep!(s, X, y, weights, starts, independent)
        initial = deepcopy(s.alpha)
        seeds = independent ? rand(UInt, length(starts)) : nothing
        for (b, first_marker) in enumerate(starts)
            last_marker = b == length(starts) ? size(X, 2) : starts[b+1] - 1
            markers = first_marker:last_marker
            rng = independent ? MersenneTwister(seeds[b]) : Random.default_rng()
            effects = independent ? deepcopy(initial) : s.alpha
            for _ in markers, j in markers
                x = X[:, j]
                score = [dot(x .* weights, y[t] - X * effects[t] + x * effects[t][j]) for t in 1:2]
                beta = Float64[s.beta[t][j] for t in 1:2]
                classes = [s.delta[t][j] for t in 1:2]
                for t in 1:2
                    # Condition the two-dimensional normal directly for each
                    # candidate class, independently of the sampler's scalar code.
                    logp, means, vars = zeros(4), zeros(4), zeros(4)
                    other = 3 - t
                    for k in 1:4
                        classes[t] = k
                        idx = findfirst(==(Tuple(classes)), JWAS.ANNOTATED_BAYESR_MT_STATES)
                        D = Diagonal(sqrt.(s.gamma[classes]))
                        precision = s.Ginv + s.norms[j] * D * s.Rinv * D
                        rhs = (D * s.Rinv * score)[t] - precision[t, other] * beta[other]
                        vars[k] = inv(precision[t, t])
                        means[k] = vars[k] * rhs
                        logp[k] = log(s.priors[j, idx]) + (log(vars[k]) + rhs * means[k]) / 2
                    end
                    probs = exp.(logp .- JWAS.bayesr_logsumexp(logp))
                    c = classes[t] = rand(rng, Categorical(probs))
                    beta[t] = means[c] + randn(rng) * sqrt(vars[c])
                    s.beta[t][j] = beta[t]
                    s.delta[t][j] = c
                    effects[t][j] = s.alpha[t][j] = sqrt(s.gamma[c]) * beta[t]
                end
            end
        end
    end

    for (T, storage) in ((Float32, Float32), (Float64, Float64), (Float32, Float64)), weighted in (false, true)
        rng = MersenneTwister(23)
        n, p = 19, 6
        X = randn(rng, storage, n, p)
        X[:, 4] .+= X[:, 1] # Correlation across the first two blocks.
        weights = weighted ? T.(0.5 .+ rand(rng, n)) : ones(T, n)
        y = [randn(rng, T, n) for _ in 1:2]
        R = T[1.1 0.42; 0.42 0.9]
        G = T[0.4 -0.13; -0.13 0.35]
        priors = rand(rng, p, 16)
        priors[2, :] .= 0
        priors[2, 1] = 1 # Zero realized effects still have latent draws.
        priors ./= sum(priors, dims=2)
        classes = [[3, 1, 2, 4, 3, 4], [1, 1, 4, 3, 2, 2]]
        beta = [randn(rng, T, p) for _ in 1:2]
        alpha = [T.(sqrt.(JWAS.BAYESR_GAMMA[classes[t]]) .* beta[t]) for t in 1:2]
        residuals = [T.(y[t] - X * alpha[t]) for t in 1:2]
        tol = T === Float32 ? 2e-5 : 2e-12

        for (starts, independent) in ((collect(1:p), false), ([1, 3, 6], false), ([1, 3, 6], true))
            g = JWAS.GibbsMats(X, weights; fast_blocks=starts, use_views=true)
            state = JWAS.mt_bayesr_sweep_state(g.xpRinvx, deepcopy(beta), deepcopy(classes),
                                               deepcopy(alpha), R, G, priors, JWAS.BAYESR_GAMMA)
            ref = deepcopy(state)
            actual = deepcopy(residuals)
            Random.seed!(172)
            JWAS.mt_bayesr_block_sweep!(state, g.XArray, g.XpRinvX, actual, weights, independent)
            next_draw = rand()
            Random.seed!(172)
            if length(starts) == p && T === storage
                JWAS.MTBayesR!(g.xArray, g.xRinvArray, g.xpRinvx, deepcopy(residuals),
                               ref.beta, ref.delta, ref.alpha, R, G, priors, JWAS.BAYESR_GAMMA)
            else
                direct_sweep!(ref, X, y, weights, starts, independent)
            end
            independent || @test rand() == next_draw
            for t in 1:2
                @test actual[t] ≈ y[t] - X * state.alpha[t] atol=tol
                @test !iszero(state.beta[t][2]) && iszero(state.alpha[t][2])
                @test all(state.delta[t][j] == ref.delta[t][j] for j in 1:p)
                for field in (:beta, :alpha)
                    a, b = getproperty(state, field)[t], getproperty(ref, field)[t]
                    @test all(isapprox(a[j], b[j]; atol=tol) for j in 1:p)
                end
            end
        end
    end
end
