using JWAS, DataFrames, Test, Random

@testset "Marker-effect trace scheduling and disk budget" begin
    mktempdir() do tmp
        rng = MersenneTwister(201)
        calls = hcat([shuffle(rng, repeat(Float32[0, 1, 2], 4)) for _ in 1:20]...)
        y1, y2 = randn(rng, 12), randn(rng, 12)
        function fit_trace(folder, seed; chain_length=10, interval=1, kwargs...)
            global trace_geno = get_genotypes(
                copy(calls), [0.11 0.02; 0.02 0.12]; method="BayesC",
                Pi=Dict([0.0, 0.0] => 0.4, [0.0, 1.0] => 0.15,
                        [1.0, 0.0] => 0.15, [1.0, 1.0] => 0.3),
                G_is_marker_variance=true, estimate_variance=false,
                estimatePi=false, quality_control=false)
            model = build_model("y1 = intercept + trace_geno\ny2 = intercept + trace_geno",
                                [1.0 0.2; 0.2 1.0]; estimate_variance=false)
            data = DataFrame(ID=trace_geno.obsID, y1=y1, y2=y2)
            return runMCMC(model, data; chain_length, output_samples_frequency=interval,
                           output_folder=folder, seed, outputEBV=false, output_heritability=false,
                           printout_model_info=false, kwargs...)
        end

        function keyed_effects(output)
            effects = copy(output["marker effects trace_geno"])
            effects.Marker_ID = map(effects.Marker_ID) do id
                name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
                string(parse(Int, first(split(name, '.'))))
            end
            expected = Set((trait, string(marker)) for trait in ("y1", "y2") for marker in 1:20)
            keys = collect(zip(effects.Trait, effects.Marker_ID))
            @test nrow(effects) == 40
            @test allunique(keys) && Set(keys) == expected
            @test any(x -> 0 < x < 1, effects.Model_Frequency)
            return effects
        end

        for seed in (109, 201)
            reference = nothing
            for (options, count) in ((NamedTuple(), 10), ((; marker_trace_frequency=2), 5),
                                     ((; output_marker_effect_samples=false, disk_guard_ratio=0.0), 0))
                folder = tempname(tmp)
                output = fit_trace(folder, seed; options...)
                record = only(eachrow(output["MCMC metadata"]))
                @test isfile(joinpath(folder, "MCMC_metadata.txt"))
                @test record.retained_draws == 10
                @test record.marker_trace_draws == count
                @test (record.estimated_marker_trace_bytes == 0) == (count == 0)
                @test countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == 11
                bytes = 0
                for trait in ("y1", "y2")
                    path = joinpath(folder, "MCMC_samples_marker_effects_trace_geno_$trait.txt")
                    @test isfile(path) == (count > 0)
                    if count > 0
                        bytes += filesize(path)
                        rows = readlines(path)
                        @test length(rows) == count + 1
                        @test all(row -> length(split(row, ',')) == 20, rows)
                    end
                end
                @test bytes <= record.estimated_marker_trace_bytes
                effects = keyed_effects(output)
                if isnothing(reference)
                    reference = effects
                else
                    joined = innerjoin(reference, effects; on=[:Trait, :Marker_ID],
                                       validate=(true, true), makeunique=true)
                    @test nrow(joined) == 40
                    @test allunique(collect(zip(joined.Trait, joined.Marker_ID)))
                    for col in (:Estimate, :SD, :Model_Frequency)
                        @test joined[!, col] == joined[!, Symbol(col, "_1")]
                    end
                end
            end
        end

        # Trace rows can also fall between summary draws, including for blocks.
        folder = tempname(tmp) * "/"
        output = fit_trace(folder, 201; chain_length=22, fast_blocks=2, burnin=1,
                           interval=3, marker_trace_frequency=2, output_marker_effect_samples=true)
        record = only(eachrow(output["MCMC metadata"]))
        @test record.effective_passes == 11 && record.retained_draws == 3
        @test record.marker_trace_frequency == 2 && record.marker_trace_draws == 5
        @test countlines(joinpath(folder, "MCMC_samples_marker_effects_trace_geno_y1.txt")) == 6
        @test countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == 4

        for (options, msg) in (
            ((; output_marker_effect_samples=true, disk_guard_ratio=0.0), r"disk budget"),
            ((; disk_guard_ratio=1.1), r"disk_guard_ratio"),
            ((; marker_trace_frequency=0), r"marker_trace_frequency"),
            ((; marker_trace_frequency=11), r"marker_trace_frequency"),
            ((; marker_trace_frequency=2, causal_structure=[0 0; 1 0]), r"SEM"))
            folder = tempname(tmp)
            @test_throws msg fit_trace(folder, 201; options...)
            @test !ispath(folder)
        end
    end

    # No sampling or file creation. A synthetic schedule crosses 1 GiB.
    term = (; method="BayesC", ntraits=2, nMarkers=20, markerID=string.(1:20))
    info = (; chain_length=2_000_000, output_samples_frequency=1, burnin=0, RRM=false, double_precision=false,
              output_folder=joinpath(tempdir(), "unused"))
    model = (; M=[term], MCMCinfo=info)
    for requested in (nothing, true)
        plan = @test_logs (:warn, r"Marker-effect traces.*2000000 draws") JWAS.plan_marker_traces(
            model, requested, 1, 0.8, false; available=2_000_000_000)
        @test plan.draws == info.chain_length
        @test_throws r"disk budget" JWAS.plan_marker_traces(
            model, requested, 1, 0.8, false; available=1_500_000_000)
    end
    # Two 16-byte headers plus 32 bytes per draw put this estimate at exactly 1 GiB.
    boundary = (; M=[merge(term, (; nMarkers=1, markerID=[repeat("x", 15)]))],
                 MCMCinfo=merge(info, (; chain_length=2^25 - 1)))
    exact = @test_logs (:warn, r"Marker-effect traces") JWAS.plan_marker_traces(
        boundary, nothing, 1, 0.8, false; available=2^31)
    @test exact.estimated_bytes == 2^30
    @test_logs JWAS.plan_marker_traces(boundary, nothing, 2, 0.8, false; available=2^31)
    @test JWAS.plan_marker_traces(model, false, 1, 0.0, false).estimated_bytes == 0
    @test JWAS.marker_trace_space(model, 1_000, false).row_bytes == 640

    # Free space can shrink during a fit. Check both the initial and later writes.
    @test JWAS.marker_id_bytes("m1") == 3
    @test JWAS.marker_id_bytes("m,2") == 6
    @test JWAS.marker_id_bytes("m\"3") == 7
    for variant in (merge(term, (; method="BayesB")), merge(term, (; ntraits=1, annotations=true)))
        large = (; M=[variant], MCMCinfo=info)
        @test_throws r"disk budget" JWAS.plan_marker_traces(large, false, 1, 0.0, false)
    end
    plan = (; estimated_bytes=100_125, header_bytes=125, row_bytes=1_000, ratio=0.8, frequency=1,
            parameter_frequency=1, parameter_bytes=0, parameter_row_bytes=0)
    @test isnothing(JWAS.check_marker_trace_progress(plan, 1, "."; available=125_000))
    @test isnothing(JWAS.check_marker_trace_progress(plan, 65, "."; available=45_000))
    @test_throws r"disk budget" JWAS.check_marker_trace_progress(plan, 65, "."; available=44_999)
    # At pass 130 the first 64 variance rows and first 43 effect rows have been written.
    mixed = merge(plan, (; frequency=3, parameter_frequency=2, parameter_bytes=50_000, parameter_row_bytes=500))
    @test isnothing(JWAS.check_marker_trace_progress(mixed, 130, "."; available=93_750))
    @test_throws r"disk budget" JWAS.check_marker_trace_progress(mixed, 130, "."; available=93_749)
end
