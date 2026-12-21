using CSV, DataFrames, Test

@testset "Extended test result validation" begin
    report = joinpath(@__DIR__, "..", "..", "benchmarks", "reports", "2026-12-21-bayesc-posterior")
    load_table(name) = CSV.read(joinpath(report, "$name.csv"), DataFrame)
    reference = load_table("posterior")
    backends = (:dense, :cpu, :metal)
    check = ExtendedValidation.check_reference
    @test check(reference, backends)
    cpu = filter(:backend => !=("metal"), reference)
    cpu.Marker_ID = [id == "2" ? " \"002.0\" " : String(id) for id in cpu.Marker_ID]
    @test check(reverse(cpu), (:dense, :cpu))
    @test_throws r"No posterior" check(reference[1:0, :], backends)
    @test_throws r"Incomplete" check(cpu, backends)
    @test_throws r"Duplicate" check(vcat(cpu, first(cpu, 1)), (:dense, :cpu))

    # A stale passed flag must not hide an invalid estimate or target.
    function changed(table, col, value, index=1)
        copy_table = copy(table)
        copy_table[index, col] = value
        return copy_table
    end
    fixed = findfirst(ismissing, reference.ess)
    @test_throws r"fixed inclusion" check(changed(reference, :estimate, 0.9, fixed), backends)
    @test_throws r"comparison failed" check(changed(reference, :passed, false), backends)
    @test_throws r"uncertainty" check(changed(reference, :estimate, 10.0), backends)
    @test_throws r"uncertainty" check(changed(reference, :ess, missing), backends)
    @test_throws r"Inconsistent target" check(changed(reference, :target, reference.target[1] + 1e-5), backends)

    all_chains, all_metrics = load_table("chains"), load_table("mixing")
    panel = ExtendedValidation.check_panel
    select_run(table, backend, width) = filter(r -> r.backend == string(backend) && r.width == width, table)
    for b in backends, w in (1, 4)
        @test panel(select_run(all_chains, b, w), select_run(all_metrics, b, w), b, w)
    end
    chains, metrics = select_run(all_chains, :dense, 1), select_run(all_metrics, :dense, 1)
    @test_throws r"No mixing" panel(chains, empty(metrics), :dense, 1)
    @test_throws r"Duplicate" panel(changed(chains, :seed, chains.seed[2]), metrics, :dense, 1)
    @test_throws r"Incomplete" panel(changed(chains, :seed, 1), metrics, :dense, 1)
    @test_throws r"schedule" panel(changed(chains, :saved_draws, 799), metrics, :dense, 1)
    @test_throws r"resources" panel(changed(chains, :seconds, Inf), metrics, :dense, 1)
    @test_throws r"Incomplete" panel(chains, changed(metrics, :width, 4), :dense, 1)
    for (col, value) in ((:rhat, 1.1), (:ess, 99), (:estimate, NaN), (:mcse, 0.0))
        @test_throws r"poor mixing" panel(chains, changed(metrics, col, value), :dense, 1)
    end
    for col in (:total_seconds, :ess_per_hour, :peak_rss_bytes)
        @test_throws r"throughput" panel(chains, changed(metrics, col, 0), :dense, 1)
    end
end
