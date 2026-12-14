using Test, JWAS, Statistics, Random, DataFrames

@testset "Stable posterior summaries" begin
    @testset "Population variance of retained draws" begin
        for draws in (Float32[0.1], fill(0.1f0, 120), Float32[1, 1.0001],
                      [1.0, 1.0 + 1e-10], randn(MersenneTwister(881), Float32, 4096))
            μ, v = JWAS._posterior_moments(first(draws))
            for (i, x) in enumerate(draws)
                μ, v = JWAS._update_posterior_moments!(μ, v, x, 1 / i)
            end
            @test μ ≈ mean(Float64.(draws))
            @test sqrt(v) ≈ std(Float64.(draws); corrected=false)
            all(==(first(draws)), draws) && @test iszero(v)
        end

        # Fixed covariance entries and small differences in inclusion probabilities.
        x, y = 0.1f0, nextfloat(0.1f0)
        μ, v = JWAS._posterior_moments(Float32[x x; x x])
        pi_mean, pi_var = JWAS._posterior_moments(Dict(:a => x, :b => x))
        for (i, z) in enumerate((x, y))
            JWAS._update_posterior_moments!(μ, v, Float32[x x; x z], 1 / i)
            JWAS._update_posterior_moments!(pi_mean, pi_var, Dict(:b => z, :a => x), 1 / i)
        end
        sd = std(Float64[x, y]; corrected=false)
        @test JWAS.matrix2dataframe(["y", "z"], μ, v).SD == [0, 0, 0, sd]
        probs = JWAS.dict2dataframe(pi_mean, pi_var)
        @test Dict(probs.π .=> probs.SD) == Dict(:a => 0.0, :b => sd)

        model = build_model("y = intercept", 0.1; estimate_variance=false)
        model.sol = Float32[x]
        model.solMean, model.solMean2 = JWAS._posterior_moments(model.sol)
        model.meanVare, model.meanVare2 = JWAS._posterior_moments(model.R.val)
        model.pedTrmVec = ["y:animal"]
        for start in (x, fill(x, 1, 1))
            model.G0Mean, model.G0Mean2 = JWAS._posterior_moments(start)
            for (i, z) in enumerate((x, y))
                JWAS.output_posterior_mean_variance(model, i, start isa Real ? z : fill(z, 1, 1))
            end
            @test iszero(only(model.solMean2))
            @test sqrt(model.G0Mean2[1]) == sd
        end
    end

    @testset "Retained marker draws and returned estimates" begin
        mktempdir() do tmp
            for rrm in (false, true)
                calls = [0 1; 1 2; 2 0; 2 1; 1 0; 0 2]
                G = rrm ? [1.0 0.0; 0.0 1.0] : 0.1
                global moment_geno = get_genotypes(calls, G; method="BayesC", G_is_marker_variance=true,
                    estimate_variance=false, estimatePi=false, quality_control=false, copy_genotypes=true, double_precision=rrm)
                ids = moment_geno.obsID
                data = rrm ? DataFrame(ID=repeat(ids, 2), time=repeat(1:2; inner=6),
                                        y=[-1.,1.,2.,-1.,0.,2.,1.,0.,-1.,1.,0.,1.]) :
                             DataFrame(ID=ids, y=[-1.,1.,2.,-1.,0.,2.])
                model = build_model("y = intercept + moment_geno", 0.1; estimate_variance=false)
                folder = joinpath(tmp, string(rrm))
                output = runMCMC(model, data; RRM=rrm ? [1.0 -1.0; 1.0 1.0] : false,
                    chain_length=35, burnin=5, seed=44, output_samples_frequency=3,
                    marker_trace_frequency=3, marker_trace_format=:binary, output_folder=folder,
                    outputEBV=false, output_heritability=false, double_precision=rrm, printout_model_info=false)
                @test only(output["residual variance"].SD) == 0.0
                @test eltype(model.solMean) == eltype(only(model.M).meanAlpha[1]) == Float64
                @test eltype(model.sol) == eltype(only(model.M).α[1]) == (rrm ? Float64 : Float32)

                # This fixture has numeric marker IDs, sometimes quoted in text output.
                key(id) = Int(parse(Float64, strip(c -> isspace(c) || c == '"' || c == '\'', string(id))))
                expected = Set(key.(moment_geno.markerID))
                for trait in (rrm ? ("1", "2") : ("y",))
                    path = joinpath(folder, "MCMC_samples_marker_effects_moment_geno_$trait.jwas")
                    draws = Float64.(read_marker_effects(path))
                    ids = key.(marker_trace_info(path).marker_ids)
                    @test size(draws) == (10, 2)
                    table = filter(:Trait => ==(trait), output["marker effects moment_geno"])
                    table.Marker_ID = key.(table.Marker_ID)
                    @test length(ids) == nrow(table) == length(expected) == 2
                    @test allunique(ids) && allunique(table.Marker_ID)
                    @test Set(ids) == Set(table.Marker_ID) == expected
                    cols = DataFrame(Marker_ID=ids, col=eachindex(ids))
                    joined = innerjoin(table, cols; on=:Marker_ID, validate=(true, true))
                    @test nrow(joined) == 2 && allunique(joined.Marker_ID)
                    for row in eachrow(joined)
                        vals = draws[:, row.col]
                        @test row.Estimate ≈ mean(vals)
                        @test row.SD ≈ std(vals; corrected=false)
                        @test row.Model_Frequency ≈ mean(!iszero, vals) atol=1e-6
                    end
                end
            end
        end
    end

    @testset "One million marker summaries" begin
        draw = fill(0.1f0, 1_000_000)
        μ, v = JWAS._posterior_moments(draw)
        @test sizeof(μ) + sizeof(v) == 16_000_000
        JWAS._update_posterior_moments!(μ, v, draw, 1.0)
        bytes = @allocated JWAS._update_posterior_moments!(μ, v, draw, 0.5)
        @test bytes < 4096
        @test all(iszero, v)
    end
end
