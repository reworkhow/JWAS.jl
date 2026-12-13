using JWAS, DataFrames, Random, Test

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

@testset "BayesL with fixed global marker variance" begin
    # For a centered marker x = [-1,0,1] and residual covariance I,
    # z = x'y/2 has noise variance 1/2 in each trait. Integrate out the
    # shared scale γ using t = sqrt(γ) and its Gamma prior with scale 8.
    function reference_moments(z)
        ntraits = length(z)
        t = 0.001:0.001:20
        marker_var = t.^2 ./ (4 * (ntraits + 1))
        marginal_var = marker_var .+ 0.5
        weights = t.^ntraits .* exp.(-t.^2 ./ 8 .- sum(abs2, z) ./ (2 .* marginal_var))
        weights ./= marginal_var.^(ntraits / 2)
        weights ./= sum(weights)
        gain = marker_var ./ marginal_var
        conditional_mean = gain .* first(z)
        m = sum(weights .* conditional_mean)
        v = sum(weights .* (0.5 .* gain .+ (conditional_mean .- m).^2))
        return m, sqrt(v)
    end

    mktempdir() do tmp
        for ntraits in (1, 2)
            variance = ntraits == 1 ? 1.0 : [1.0 0.0; 0.0 1.0]
            formula = "y1 = intercept + fixed_bayesl_geno"
            if ntraits == 2
                formula *= "; y2 = intercept + fixed_bayesl_geno"
            end
            expected_mean, expected_sd = reference_moments([1.5, -1.0][1:ntraits])
            for seed in (187, 188)
                global fixed_bayesl_geno = get_genotypes(
                    reshape([0., 1., 2.], 3, 1), variance; method="BayesL",
                    G_is_marker_variance=true, estimate_variance=false, estimatePi=false,
                    double_precision=true, quality_control=false)
                model = build_model(formula, variance; estimate_variance=false)
                data = DataFrame(ID=fixed_bayesl_geno.obsID, y1=[-1., 1., 2.], y2=[1., 0., -1.])
                output = runMCMC(model, data; chain_length=35_000, burnin=5_000,
                    output_samples_frequency=3, seed, output_folder=tempname(tmp),
                    outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                    double_precision=true, printout_model_info=false, printout_frequency=35_001)
                term = only(model.M)
                @test term.G.val ≈ variance / (4 * (ntraits + 1))
                @test isfinite(only(term.gammaArray)) && only(term.gammaArray) > 0
                markers = output["marker effects fixed_bayesl_geno"]
                @test nrow(markers) == ntraits
                marker = only(eachrow(filter(row -> row.Trait == "y1" && string(row.Marker_ID) == "1", markers)))
                @test marker.Estimate ≈ expected_mean atol=0.04
                @test marker.SD ≈ expected_sd atol=0.04
            end
        end
    end
end
