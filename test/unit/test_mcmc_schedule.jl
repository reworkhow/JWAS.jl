using JWAS, DataFrames, Test

@testset "MCMC retained draws" begin
    mktempdir() do tmp
        function fit_schedule(folder, blocks, chain, burn, interval=nothing; show_info=false, options...)
            global schedule_geno = get_genotypes(
                Float32[0 1 2 0; 1 0 1 2; 2 1 0 1; 0 2 1 0], 0.5;
                method="BayesC", G_is_marker_variance=true, estimate_variance=false,
                estimatePi=false, quality_control=false)
            model = build_model("y = intercept + schedule_geno", 1.0; estimate_variance=false)
            data = DataFrame(ID=schedule_geno.obsID, y=[1.0, -1.0, 0.5, 1.5])
            frequency = isnothing(interval) ? (;) : (; output_samples_frequency=interval)
            return runMCMC(model, data; chain_length=chain, burnin=burn, fast_blocks=blocks,
                           frequency..., output_folder=folder, seed=200,
                           outputEBV=false, output_heritability=false,
                           output_marker_effect_samples=false, printout_model_info=show_info, options...)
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
            @test_throws r"output_samples_frequency" fit_schedule(folder, true, 6, 0, -1)
            @test_throws ArgumentError fit_schedule(folder, true, 6, 3)
            @test !ispath(folder)
        end

        @testset "Default intervals match posterior and marker trace files" begin
            # Width two gives 1002 passes. The old interval of two lost half the draws.
            for (blocks, burn, interval, options, expected, marker) in (
                    (true, 990, nothing, (;), 1, 1),
                    (2, 990, nothing, (; marker_trace_frequency=3), 1, 3),
                    (true, 978, 2, (;), 2, 2),
                    (false, 1980, nothing, (;), 2, 2))
                folder = tempname(tmp)
                out = fit_schedule(folder, blocks, 2004, burn, interval;
                                   output_marker_effect_samples=true, options...)
                meta = only(eachrow(out["MCMC metadata"]))
                @test meta.output_samples_frequency == expected
                @test meta.marker_trace_frequency == marker
                residual = joinpath(folder, "MCMC_samples_residual_variance.txt")
                effects = joinpath(folder, "MCMC_samples_marker_effects_schedule_geno_y.txt")
                @test meta.retained_draws == countlines(residual) - 1 == 12
                @test meta.marker_trace_draws == countlines(effects) - 1 == div(12 * expected, marker)
                @test filesize(effects) <= meta.estimated_marker_trace_bytes
            end
        end

        @testset "Production startup reports the resolved fast-block schedule" begin
            logfile = tempname(tmp)
            open(logfile, "w") do io
                redirect_stdout(io) do
                    @test_logs (:warn, r"Only 3 posterior draws") fit_schedule(tempname(tmp), true, 16, 2, 2; show_info=true)
                end
            end
            text = read(logfile, String)
            @test occursin("Fast-block Gibbs sampling", text)
            @test occursin("floor(16 / 2) = 8", text)
            @test occursin(r"Saved posterior draws\s+3", text)
            @test_throws ArgumentError fit_schedule(tempname(tmp), true, 16, 2, 2; shared_genotypes=:sometimes)
            @test_throws ArgumentError fit_schedule(tempname(tmp), true, 16, 2, 2; packed_gram_cache=:unknown)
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
        @test JWAS.resolve_mcmc_schedule(model, 4000, 500, nothing, 3, ones(2, 1)).output_samples_frequency == 4
        @test_throws ArgumentError JWAS.resolve_mcmc_schedule(model, 3, 2, 2, false, ones(2, 1))
    end
end

@testset "Fast-block schedule display and warnings" begin
    # Exercise the large-panel arithmetic without allocating a genotype matrix.
    panel = (; M=[(; nObs=50_000, nMarkers=1_000_000)])
    resolve(blocks, interval=nothing) = JWAS.resolve_mcmc_schedule(
        panel, 100_000, 100, interval, blocks, false)
    auto = resolve(true)
    @test (auto.output_samples_frequency, auto.retained_draws) == (1, 348)
    @test resolve(223).retained_draws == 348
    @test resolve([1, 300]).output_samples_frequency == 99
    @test resolve(false).output_samples_frequency == 100
    for (chain, interval, draws) in ((200_700, 1, 400), (446_000, 1, 1500),
                                     (1_115_000, 4, 1125), (5_463_500, 24, 1000))
        plan = JWAS.resolve_mcmc_schedule(panel, chain, 500, nothing, true, false)
        @test (plan.output_samples_frequency, plan.retained_draws) == (interval, draws)
    end
    @test length(auto.fast_blocks) == 4485
    text = sprint(JWAS.print_block_schedule, auto.block_summary, false)
    @test occursin(r"Block size\s+223 \(automatic\)", text)
    @test occursin(r"Number of blocks\s+4485", text)
    @test occursin(r"Block schedule\s+Sequential", text)
    @test occursin(r"Requested chain length\s+100000", text)
    @test occursin("floor(100000 / 223) = 448", text)
    @test occursin(r"Burn-in passes\s+100", text)
    @test occursin(r"Post-burn-in passes\s+348", text)
    @test occursin(r"Output sampling frequency\s+1", text)
    @test occursin(r"Saved posterior draws\s+348", text)
    fixed = resolve(235)
    @test occursin("235 (fixed)", sprint(JWAS.print_block_schedule, fixed.block_summary, false))
    @test fixed.passes == 425
    explicit = resolve([1, 12, 95, 234])
    text = sprint(JWAS.print_block_schedule, explicit.block_summary, true)
    @test occursin("User-defined starts", text)
    @test occursin("Independent (approximate)", text)
    @test occursin(r"Actual MCMC passes\s+100000", text)
    @test !occursin("floor(", text)
    @test isnothing(resolve(false).block_summary)
    @test_logs (:warn, r"Only 3 posterior draws.*output_samples_frequency") JWAS.warn_short_block_schedule(resolve(true, 100).block_summary)
    @test_logs (:warn, r"Only 9 posterior draws") JWAS.warn_short_block_schedule(resolve(true, 38).block_summary)
    @test_logs JWAS.warn_short_block_schedule(resolve(true, 34).block_summary)
    @test_logs JWAS.warn_short_block_schedule(nothing)
end
