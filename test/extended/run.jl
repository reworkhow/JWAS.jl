using Test, CSV, DataFrames

include("budgets.jl")
include("validation.jl")

function run_extended(dest)
    isdir(dest) && !isempty(readdir(dest)) && error("Use an empty JWAS_LONG_TEST_DIR to avoid stale results")
    mkpath(dest)
    println("JWAS extended tests — results in $dest")
    metal = get(ENV, "RUN_METAL_TESTS", "false") == "true"
    backends = metal ? (:dense, :cpu, :metal) : (:dense, :cpu)
    script = joinpath(@__DIR__, "..", "..", "benchmarks", "bayesc_posterior.jl")
    julia = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) --threads=2`
    start = time()
    write(joinpath(dest, "resources.csv"),
          "case,process_status,wall_seconds,sampled_rss_bytes,sampled_scratch_bytes\n")
    summary = joinpath(dest, "summary.md")
    function report(text)
        println(text)
        flush(stdout)
        open(io -> println(io, text), summary, "a")
    end
    report("## JWAS extended tests on Julia $VERSION")
    report("Seeds $(join(ExtendedValidation.SEEDS, ", ")). Each chain retains every pass after burn-in.")
    report("Maximum $(ExtendedBudgets.SECONDS) seconds, 6 GiB worker RSS, 256 MiB scratch and 64 MiB per fit.")
    report("### Exact posterior")
    report("Three panels, 4,608 passes, 512 burn-in, 4,096 retained per chain. Widths 1 and 2.")
    completed = 0
    @testset "JWAS extended tests" begin
        ExtendedBudgets.run_worker(`$julia $script reference $dest`, dest, "reference", start)
        reference = CSV.read(joinpath(dest, "posterior.csv"), DataFrame)
        ExtendedValidation.check_reference(reference, backends)
        @test nrow(reference) == 132 * length(backends)
        report("Passed $(nrow(reference)) posterior comparisons across $(join(backends, ", ")).")
        completed += 1
        report("### Two traits, 3,534 individuals and 1,000 SNPs")
        report("1,000 passes, 200 burn-in, 800 retained per chain. Width 1 is ordinary. Width 4 is sequential.")
        report("\n|Backend|Width|Fit seconds|Peak GiB|Min ESS|Max split R-hat|\n|---|---:|---:|---:|---:|---:|")
        for width in (1, 4), backend in backends
            name = "$(backend)_$width"
            println("Running $name")
            flush(stdout)
            ExtendedBudgets.run_worker(`$julia $script $backend $width $dest`, dest, name, start)
            chains = CSV.read(joinpath(dest, "chains_$name.csv"), DataFrame)
            stats = CSV.read(joinpath(dest, "mixing_$name.csv"), DataFrame)
            ExtendedValidation.check_panel(chains, stats, backend, width)
            peak = maximum(stats.peak_rss_bytes)
            @test peak <= ExtendedBudgets.RAM
            @test maximum(chains.output_bytes) <= ExtendedBudgets.FIT_OUTPUT
            report("|$backend|$width|$(round(sum(chains.seconds);digits=2))|$(round(peak/1024^3;digits=2))|" *
                   "$(floor(Int, minimum(stats.ess)))|$(round(maximum(stats.rhat);digits=4))|")
            completed += 1
        end
    end
    completed == 1 + 2 * length(backends) || error("Incomplete extended test coverage")
    report("\n**Passed all $completed extended cases.** See the CSVs for MCSE, ESS/hour and resource use.")
    write(joinpath(dest, "passed.txt"), "$completed cases passed\n")
end

run_extended(haskey(ENV, "JWAS_LONG_TEST_DIR") ? abspath(ENV["JWAS_LONG_TEST_DIR"]) :
             mktempdir(; prefix="jwas-extended-", cleanup=false))
