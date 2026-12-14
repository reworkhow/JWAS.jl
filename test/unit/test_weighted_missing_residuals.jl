using Test, JWAS, DataFrames, LinearAlgebra, Random, Statistics

@testset "Conditional residuals with heterogeneous precision" begin
    @testset "Unit weights preserve draws and the RNG stream" begin
        for T in (Float32, Float64)
            model = build_model("y1 = intercept; y2 = intercept", T[1 0.5; 0.5 1.25];
                                estimate_variance=false)
            data = DataFrame(ID=["1", "2"], y1=T[2, -4], y2=[missing, missing])
            model.invweights = ones(T, 2)
            JWAS.mkRi(model, data, model.invweights)
            # y2 | y1 has mean y1/2 and variance 1.
            Random.seed!(2034)
            expected = T.([1, -2] + vec(randn(2, 1)))
            next_draw = rand(UInt64)
            Random.seed!(2034)
            result = JWAS.sampleMissingResiduals(model, T[2, -4, 0, 0])
            @test result == vcat(data.y1, expected)
            @test rand(UInt64) == next_draw
        end
    end

    @testset "Correlated missing traits and interleaved weight groups" begin
        # Batch independent draws as rows. Groups 1 and 4 have the same missing
        # pattern but different precision. Group 3 has no missing values.
        n = 4096
        data = DataFrame(ID=string.(1:4n),
                         y1=repeat([2., missing, 1., 2.], n),
                         y2=repeat([missing, -2.5, 3., missing], n),
                         y3=repeat([missing, missing, 5., missing], n),
                         weights=repeat([1., 0.25, 2., 4.], n))
        R = [1 0.5 -0.25; 0.5 1.25 0.125; -0.25 0.125 2.0625]
        model = build_model("y1 = intercept; y2 = intercept; y3 = intercept", R;
                            estimate_variance=false)
        model.invweights = 1 ./ data.weights
        JWAS.mkRi(model, data, model.invweights)
        observed = coalesce.(Matrix(data[:, [:y1, :y2, :y3]]), 0.0)
        for seed in (7, 164)
            Random.seed!(seed)
            draw = reshape(JWAS.sampleMissingResiduals(model, vec(copy(observed))), 4n, 3)
            @test draw[model.missingPattern] == observed[model.missingPattern]
            for (group, traits, μ, Σ) in (
                (1, [2, 3], [1., -0.5], [1. 0.25; 0.25 2.]),
                (2, [1, 3], [-1., -0.25], [0.8 -0.3; -0.3 2.05]),
                (4, [2, 3], [1., -0.5], [1. 0.25; 0.25 2.]))
                samples = draw[group:4:end, traits]
                target = Σ * data.weights[group]
                # Six standard errors for Gaussian means and sample covariances.
                v = diag(target)
                @test all(abs.(vec(mean(samples; dims=1)) - μ) .<= 6 .* sqrt.(v ./ n))
                @test all(abs.(cov(samples) - target) .<=
                          6 .* sqrt.((v * v' + target.^2) ./ (n - 1)))
            end
        end
    end
end
