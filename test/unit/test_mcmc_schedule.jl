using JWAS, DataFrames, Test

@testset "MCMC retained draws" begin
    mktempdir() do tmp
        function fit_schedule(folder, blocks, chain, burn, interval)
            global schedule_geno = get_genotypes(
                Float32[0 1 2 0; 1 0 1 2; 2 1 0 1; 0 2 1 0], 0.5;
                method="BayesC", G_is_marker_variance=true, estimate_variance=false,
                estimatePi=false, quality_control=false)
            model = build_model("y = intercept + schedule_geno", 1.0; estimate_variance=false)
            data = DataFrame(ID=schedule_geno.obsID, y=[1.0, -1.0, 0.5, 1.5])
            return runMCMC(model, data; chain_length=chain, burnin=burn, fast_blocks=blocks,
                           output_samples_frequency=interval, output_folder=folder, seed=200,
                           outputEBV=false, output_heritability=false,
                           output_marker_effect_samples=false, printout_model_info=false)
        end

        @testset "Invalid schedules fail before creating the output folder" begin
            for args in ((false, 3, 2, 2), (false, 3, 3, 1), (false, 3, -1, 1),
                         (false, 0, 0, 1), (true, 6, 2, 2), (2, 5, 2, 1),
                         ([1, 3], 3, 2, 2))
                folder = tempname(tmp)
                @test_throws ArgumentError fit_schedule(folder, args...)
                @test !ispath(folder)
            end
            folder = tempname(tmp)
            @test_throws r"output_samples_frequency" fit_schedule(folder, false, 3, 0, 0)
            @test !ispath(folder)
        end

        @testset "Reported draw count agrees with actual samples" begin
            # Four genotype rows give an automatic width of two. Explicit
            # starts leave the requested chain length in outer passes.
            for (blocks, chain, burn, interval, passes, draws) in (
                (false, 3, 1, 2, 3, 1), (false, 8, 1, 3, 8, 2),
                (true, 6, 1, 2, 3, 1), (2, 7, 1, 2, 3, 1), ([1, 3], 3, 1, 2, 3, 1))
                folder = tempname(tmp)
                output = fit_schedule(folder, blocks, chain, burn, interval)
                metadata = only(eachrow(output["MCMC metadata"]))
                @test metadata.requested_chain_length == chain
                @test metadata.effective_passes == passes
                @test metadata.burnin == burn
                @test metadata.output_samples_frequency == interval
                samples = joinpath(folder, "MCMC_samples_residual_variance.txt")
                @test metadata.retained_draws == draws == countlines(samples) - 1
            end
        end
    end

    @testset "Automatic width uses imputed rows, random regression uses all iterations" begin
        model = (; M=[(; nObs=4, nMarkers=7)])
        imputed = JWAS.resolve_mcmc_schedule(model, 9, 1, 2, true, false; training_rows=9)
        @test imputed.fast_blocks == [1, 4, 7]
        @test imputed.passes == 3 && imputed.retained_draws == 1
        rrm = JWAS.resolve_mcmc_schedule(model, 9, 1, 2, 3, ones(2, 1))
        @test rrm.passes == 9 && rrm.retained_draws == 4
        @test_throws ArgumentError JWAS.resolve_mcmc_schedule(model, 3, 2, 2, false, ones(2, 1))
    end
end
