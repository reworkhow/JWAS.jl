# Paired end-to-end JWAS runs with 200 retained draws per fit.
include("reproduce.jl")
mkpath(DEST)
mktempdir() do tmp
    JWAS.trace_available_bytes(tmp) > 2^31 || error("Need 2 GiB free for the fit benchmark.")
    analysis(tmp, 123; warmup=true)
    for seed in RUNS
        println("Measuring both formats for 1,024 individuals and 50,000 markers, seed $seed")
        flush(stdout)
        analysis(tmp, seed; n=1024, p=50_000, chain_length=250, burnin=50)
        CSV.write(joinpath(DEST, "fit_measurements.csv"), DataFrame(ROWS))
        CSV.write(joinpath(DEST, "fit_aligned_sample.csv"), DataFrame(EXAMPLES))
    end
end
