using Test, JWAS, LinearAlgebra, Random
using Distributions: MvNormal, logpdf, Categorical

@testset "Packed BayesC sampler II conditional" begin
    function setup_state(G, R, pi, rhs)
        n = length(rhs)
        geno = (; ntraits=n, method="BayesC", multi_trait_sampler=:II, annotations=false,
                G=(val=G,), π=pi, α=[zeros(1) for _ in 1:n], δ=[zeros(1) for _ in 1:n])
        state = JWAS.packed_mt_bayesc_state(geno, R)
        state.rhs .= rhs
        return state
    end

    function check_conditional(G, R, pi, rhs, norm)
        state = setup_state(G, R, pi, rhs)
        conditional = state.conditional
        # Independent reference via marginal observation z | beta ~ N(D beta, R/norm)
        # with beta ~ N(0,G). Conditioning the joint Gaussian avoids using precision
        # matrices or the sampler's state-weight formula.
        z = rhs / norm
        reference = map(conditional.labels) do label
            D = Diagonal(label)
            V = Symmetric(D * G * D + R / norm)
            weight = log(pi[label]) + logpdf(MvNormal(V), z)
            mean = G * D * (V \ z)
            covariance = Symmetric(G - G * D * (V \ (D * G)))
            (; weight, mean, L=cholesky(covariance).L)
        end
        weights = [s.weight for s in reference]
        probs = exp.(weights .- maximum(weights))
        probs ./= sum(probs)
        # Check two seeded draws for every positive-mass label, regardless of
        # the dictionary order or the Julia version's random sequence.
        remaining = 2 .* (probs .> 0)
        for seed in 1:256
            Random.seed!(seed)
            noise = randn!(zeros(length(rhs)))
            selected = rand(Categorical(probs))
            iszero(remaining[selected]) && continue
            label = conditional.labels[selected]
            ref = reference[selected]
            beta = ref.mean + ref.L * noise
            Random.seed!(seed)
            JWAS.packed_mt_bayesc_draw!(state, 1, norm, conditional)
            @test conditional.probs ≈ probs atol=1e-9
            @test state.indicators == label
            @test state.beta ≈ beta atol=1e-8
            @test state.effects ≈ label .* beta atol=1e-8
            remaining[selected] -= 1
            all(iszero, remaining) && break
        end
        @test all(iszero, remaining)
    end

    @testset "Full support with correlated effects and residuals" begin
        pi = Dict([0,0]=>0.1, [0,1]=>0.2, [1,0]=>0.3, [1,1]=>0.4)
        check_conditional([0.7 0.4; 0.4 0.5], [1.2 -0.5; -0.5 0.8], pi, [1.2, -0.4], 2.3)
    end
    @testset "Restricted support with nearly singular covariances" begin
        pi = Dict([0,0,0]=>0.4, [1,0,1]=>0.0, [1,1,1]=>0.6)
        G = fill(0.99999, 3, 3) + 0.00001I
        R = fill(0.99998, 3, 3) + 0.00002I
        check_conditional(G, R, pi, [1.0, 1.001, 0.999], 4.0)
    end
    @testset "Finite weights when precision determinants overflow" begin
        small = 1e-90 * Matrix{Float64}(I, 4, 4)
        state = setup_state(small, small, Dict(zeros(4)=>0.5, ones(4)=>0.5), zeros(4))
        conditional = state.conditional
        JWAS.packed_mt_bayesc_draw!(state, 1, 1.0, conditional)
        # Four active traits double all four precision eigenvalues, so
        # the active state's weight is 1/sqrt(2^4) times the null weight.
        @test all(isfinite, conditional.log_probs)
        @test conditional.probs[findfirst(==(ones(4)), conditional.labels)] ≈ 0.2
    end
end
