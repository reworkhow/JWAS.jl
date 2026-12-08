using Test, JWAS, DataFrames, SparseArrays

@testset "Single-trait mixed-model equations" begin
    for T in (Float32, Float64), heterogeneous in (false, true)
        @testset "$T, heterogeneous residuals = $heterogeneous" begin
            mktempdir() do directory
                calls = T[0 1; 1 2; 0 0; 2 0; 2 1; 1 2]
                initial_effects = T[0.25, -0.5]
                global mme_regression_genotypes = get_genotypes(calls, 1.0;
                    method="BayesC", Pi=0.5, estimatePi=false, center=false, quality_control=false,
                    double_precision=(T === Float64), starting_value=initial_effects)
                phenotypes = DataFrame(ID=string.(1:6), y=[1.5, missing, 0.5, 2.0, missing, -1.0],
                    x=[0.25, 7.0, -1.5, 0.5, 9.0, 2.0], weights=[0.5, 1.0, 2.0, 1.25, 1.0, 4.0])
                training_rows = [1, 3, 4, 6]
                training = phenotypes[training_rows, :]
                design = hcat(ones(T, nrow(training)), T.(training.x))
                response = T.(training.y)
                weights = heterogeneous ? T.(1 ./ training.weights) : ones(T, nrow(training))
                expected_lhs = design' * (weights .* design)
                expected_rhs = design' * (weights .* response)

                model = build_model("y = intercept + x + mme_regression_genotypes", 1.0)
                set_covariate(model, "x")
                runMCMC(model, phenotypes; seed=73, chain_length=1, output_samples_frequency=1,
                    double_precision=(T === Float64), heterogeneous_residuals=heterogeneous,
                    shared_genotypes=false, outputEBV=false, output_heritability=false,
                    output_marker_effect_samples=false, output_folder=joinpath(directory, "mcmc"))

                @test model.obsID == training.ID
                @test issparse(model.X)
                @test model.X == design
                @test eltype(model.X) === T
                @test model.invweights == weights
                @test eltype(model.invweights) === T
                @test model.mmeLhs ≈ expected_lhs
                # The first location update uses the starting marker effects.
                corrected_response = response - calls[training_rows, :] * initial_effects
                @test model.mmeRhs ≈ design' * (weights .* corrected_response)

                setup = build_model("y = intercept + x", 1.0)
                set_covariate(setup, "x")
                setup.MCMCinfo = model.MCMCinfo
                JWAS.getMME(setup, training)
                @test issparse(setup.mmeLhs)
                @test issparse(setup.mmeRhs)
                @test setup.mmeLhs ≈ expected_lhs
                @test vec(Matrix(setup.mmeRhs)) ≈ expected_rhs
            end
        end
    end
end
