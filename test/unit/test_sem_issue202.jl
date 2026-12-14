using Test, JWAS, DataFrames, DelimitedFiles, LinearAlgebra, Random, SparseArrays

@testset "SEM predictors use observed phenotypes (#202)" begin
    mktempdir() do dir
        cd(dir) do
            cs = [0.0 0.0; 1.0 0.0]
            y1 = [1., 4., 6., 2., 3., 7.]
            y2 = [1., 2., 3., 0., 5., 4.]
            n = length(y1)
            x = [-1., 0., 1., -1., 0., 1.]
            R = [1.0 0.0; 0.0 2.0]

            @testset "Structural conditional and residual update" begin
                # Include nonzero intercepts and SNP effects in the residual.
                adjusted = [y1 .- 1 .- 0.5 .* x; y2 .+ 2 .- 0.25 .* x]
                for T in (Float32, Float64)
                    observed = sparse(reshape(T.([y1; y2]), :, 1))
                    Y, Λy, io = JWAS.SEM_setup(observed, cs)
                    close(io)
                    @test Matrix(Y)[:, 1] == [zeros(n); y1]
                    @test Λy == observed
                    @test eltype(Λy) == Float64

                    # For y1 -> y2 and λ ~ N(0, 1), the conditional is univariate.
                    variance = inv(1 + dot(y1, y1) / R[2, 2])
                    mu = variance * dot(y1, adjusted[n+1:end]) / R[2, 2]
                    residual = T.(adjusted)
                    for seed in (32, 87)
                        Random.seed!(seed)
                        expected = mu + sqrt(variance) * only(randn(1))
                        Random.seed!(seed)
                        λ, _ = JWAS.get_Λ(Y, R, residual, Λy, observed, cs)
                        correction = [zeros(n); only(λ) .* y1]
                        @test only(λ) ≈ expected atol=10eps(T)
                        @test residual ≈ adjusted - correction
                        @test vec(Matrix(Λy)) ≈ [y1; y2] - correction
                        @test vec(Matrix(observed)) == [y1; y2]
                    end
                end
            end

            @testset "Custom starts in runMCMC" begin
                # A single centered marker, diagonal covariances and fixed inclusion
                # let the first Gibbs sweep remove all dependence on these starts.
                data = DataFrame(ID=string.(1:n), y1=y1, y2=y2)
                calls = DataFrame(ID=data.ID, snp=x .+ 1)
                function structural_draws(folder; location=false, marker=false)
                    global sem202_snps = get_genotypes(copy(calls), [1.0 0.0; 0.0 1.0];
                        method="BayesC", starting_value=marker, estimatePi=false,
                        Pi=Dict([1.0, 1.0] => 1.0), estimate_variance=false)
                    model = build_model("y1 = intercept + sem202_snps; y2 = intercept + sem202_snps",
                                        copy(R); estimate_variance=false)
                    runMCMC(model, copy(data); causal_structure=cs, starting_value=location,
                        chain_length=4, seed=52, output_folder=folder, double_precision=true,
                        outputEBV=false, output_heritability=false, printout_model_info=false)
                    return readdlm("structure_coefficient_MCMC_samples.txt", ',', Float64)[:, 2]
                end
                reference = structural_draws("default")
                @test length(reference) == 4
                @test structural_draws("intercept"; location=[1., 0.]) ≈ reference atol=1e-12
                @test structural_draws("snp"; marker=[0.5, 0.]) ≈ reference atol=1e-12
            end
        end
    end
end
