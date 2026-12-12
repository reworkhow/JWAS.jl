using JWAS, DataFrames, Random, Statistics, LinearAlgebra, Test

BLAS.set_num_threads(1)

@testset "Conditional local scales" begin
    for (seed, effect, variance) in ((186, 2.0, 4.0), (187, -0.5, 0.25),
                                     (188, 0.002, 1e-6), (189, 0.0, 4.0))
        Random.seed!(seed)
        effects = [[effect]]
        scales = [1.0]
        samples = Float64[]
        for i in 1:50_500
            JWAS.sampleGammaArray!(scales, effects, variance)
            i > 500 && push!(samples, only(scales))
        end
        q = effect^2 / variance
        @show seed q mean(samples)
        @test mean(samples) ≈ 4 + 2 * sqrt(q) atol=0.3
        if q > 0
            @show mean(inv, samples)
            @test mean(inv, samples) ≈ inv(2 * sqrt(q)) atol=0.04
        end
    end
end

# For G = 1 and df = 4, V ~ InverseGamma(2, 1/8). Integrating out the
# local scale gives a Laplace prior with scale 2√V. Set u = 1/√(8V).
# Centering makes the likelihood for a independent of the intercept.
function quadrature(step)
    grid = -8:step:8
    u = 0:step:8
    weight = [exp(-a^2 + 3a) * sum(t -> t^4 * exp(-t^2 - sqrt(2)*t*abs(a)), u) for a in grid]
    weight ./= sum(weight)
    m = dot(grid, weight)
    return m, sqrt(dot((grid .- m).^2, weight))
end

@testset "Single SNP posterior" begin
    reference = quadrature(0.002)
    @show reference
    @test all(abs.(reference .- quadrature(0.004)) .< 1e-5)
    mktempdir() do root
        for seed in (64001, 64002)
            global geno186 = get_genotypes(reshape([0., 1., 2.], 3, 1), 1.0;
                method="BayesL", G_is_marker_variance=true, df=4.0, estimate_variance=true,
                estimatePi=false, quality_control=false, double_precision=true)
            model = build_model("y = intercept + geno186", 1.0; estimate_variance=false)
            data = DataFrame(ID=geno186.obsID, y=[-1., 1., 2.])
            out = runMCMC(model, data; chain_length=55_000, burnin=5_000, output_samples_frequency=5,
                seed, output_folder=joinpath(root, string(seed)), output_marker_effect_samples=false,
                outputEBV=false, output_heritability=false, printout_frequency=55_001,
                printout_model_info=false, double_precision=true)
            term = only(model.M)
            @test term.G.scale ≈ 1/16
            @test term.G.df == 4
            result = only(eachrow(out["marker effects geno186"]))
            @test string(result.Marker_ID) == "1"
            @show seed result.Marker_ID result.Estimate result.SD
            @test result.Estimate ≈ reference[1] atol=0.04
            @test result.SD ≈ reference[2] atol=0.04
        end
    end
end
