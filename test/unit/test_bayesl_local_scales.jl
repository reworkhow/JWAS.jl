using JWAS, Random, Test

@testset "Single-trait BayesL local scales" begin
    @testset "Scalar and one-dimensional matrix quadratics" begin
        for T in (Float32, Float64), variance in (T(4), T(0.25))
            effects = T[2, -1, 0]
            precision = inv(variance)
            scalar = zeros(length(effects))
            matrix = zeros(length(effects))
            JWAS.calcSTQ!(scalar, length(effects), effects, precision)
            JWAS.calcMTQ!(matrix, length(effects), 1, [effects], fill(precision, 1, 1))
            @test scalar == effects.^2 ./ variance
            @test scalar == matrix
        end
    end

    @testset "One-marker conditional scale given the effect and variance" begin
        # For Q = effect² / variance, the density is proportional to
        # γ^(-1/2) exp(-γ/8 - Q/(2γ)). Its reciprocal is inverse Gaussian.
        for (seed, effect, variance) in ((186, 2.0, 4.0), (187, -0.5, 0.25))
            Random.seed!(seed)
            effects = [[effect]]
            scales = [1.0]
            root_q = abs(effect) / sqrt(variance)
            total = reciprocal_total = 0.0
            draws = 50_000
            for i in 1:(draws + 500)
                JWAS.sampleGammaArray!(scales, effects, variance)
                if i > 500
                    total += only(scales)
                    reciprocal_total += inv(only(scales))
                end
            end
            @test total / draws ≈ 4 + 2 * root_q atol=0.3
            @test reciprocal_total / draws ≈ inv(2 * root_q) atol=0.04
        end
    end

    @testset "One-marker Gaussian draw uses the BayesL local scale" begin
        x = [-1.0, 0.0, 1.0]
        y = [-1.0, 1.0, 2.0]
        for scales in ([0.125], nothing)
            # x'x = 2, x'y = 3, residual variance = 1, marker variance = 4.
            prior_variance = scales === nothing ? 4.0 : 4.0 * only(scales)
            variance = inv(2 + inv(prior_variance))
            Random.seed!(186)
            expected = 3 * variance + sqrt(variance) * randn()
            Random.seed!(186)
            effects = [0.0]
            residual = copy(y)
            JWAS.BayesL!([x], [x], [2.0], residual, effects, scales, 1.0, 4.0)
            @test only(effects) ≈ expected
            @test residual ≈ y - x * expected
        end
    end
end
