# One million SNPs with a minority of continuous features. Keep both the
# original input and genotype precision identical across fresh Julia processes.
include("hybrid_annotations.jl")
include("hybrid_annotations_compare.jl")

const MARKERS = 1_000_000
const COLUMNS = 155
const PASSES = 32

function million_panel(n)
    data = panel(n, :binary, COLUMNS)
    rng = MersenneTwister(172)
    # 120 binary and 20 nonbinary features at 5% density, 15 dense features.
    for j in 121:140
        col = view(data.annotations, :, j)
        for i in eachindex(col)
            iszero(col[i]) || (col[i] = randn(rng))
        end
    end
    randn!(rng, view(data.annotations, :, 141:155))
    return data
end

function run_million(mode, root)
    @assert mode in (:baseline, :auto)
    @assert Sys.isapple() && Threads.threadpool() == :interactive && Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    dir = mkpath(joinpath(root, "million-$mode"))
    println("Julia $VERSION, $(Sys.CPU_NAME), $(pathof(JWAS)), $mode")
    fit(mode, "BayesC", 1, million_panel(2048), 1, tempname(dir), true; passes=PASSES)
    data = million_panel(MARKERS)
    runs = NamedTuple[]
    for seed in SEEDS
        stats, output = fit(mode, "BayesC", 1, data, seed, tempname(dir), false; passes=PASSES)
        prefix = joinpath(dir, "BayesC_1_mixed_$(seed)_")
        CSV.write(prefix * "markers.csv", output["marker effects geno"])
        CSV.write(prefix * "coefficients.csv", output["annotation coefficients geno"])
        row = (; markers=MARKERS, mode, method="BayesC", traits=1, design="mixed", seed, stats...)
        push!(runs, row)
        @show row
        flush(stdout)
    end
    peak = Int(Sys.maxrss())
    CSV.write(joinpath(dir, "runs.csv"), insertcols!(DataFrame(runs), :process_peak_rss => peak))
end

function compare_million(root, dest)
    mkpath(dest)
    mkpath(joinpath(root, "aligned"))
    runs = DataFrame[]
    for mode in ("baseline", "auto")
        table = CSV.read(joinpath(root, "million-$mode", "runs.csv"), DataFrame)
        @assert only(unique(table.mode)) == mode
        @assert sort(table.seed) == collect(SEEDS)
        push!(runs, table)
    end
    results = NamedTuple[]
    for row in eachrow(last(runs))
        append!(results, compare(root, "million-auto", "million-baseline", row, MARKERS, COLUMNS))
    end
    CSV.write(joinpath(dest, "million-runs.csv"), vcat(runs...))
    CSV.write(joinpath(dest, "million-comparisons.csv"), DataFrame(results))
end

if ARGS[1] == "compare"
    compare_million(ARGS[2], ARGS[3])
else
    run_million(Symbol(ARGS[1]), ARGS[2])
end
