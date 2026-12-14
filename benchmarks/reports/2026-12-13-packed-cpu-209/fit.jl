# Run this script separately with the original and updated JWAS projects.
using CSV, DataFrames, JWAS, LinearAlgebra, Random

const MODELS = ("BayesA", "BayesB", "BayesC", "BayesR", "BayesL", "RR-BLUP", "MT-I", "MT-II")
const SEEDS = (42611, 59203)
const ROOT, REVISION = abspath(ARGS[1]), ARGS[2]
const OUT = joinpath(ROOT, REVISION)
const GIB = 2^30
BLAS.set_num_threads(4)

function single_phenotype(b)
    # Same signal and noise generator as the single-trait alphabet comparisons.
    response = randn(MersenneTwister(619), Float32, b.nObs)
    x = similar(response)
    for j in 1:16
        JWAS.decode_marker!(x, b, j)
        BLAS.axpy!(isodd(j) ? 0.18f0 : -0.18f0, x, response)
    end
    return DataFrame(ID=b.obsID, y1=response)
end

function fit(name, seed; warmup=false)
    multi = startswith(name, "MT-")
    panel = joinpath(ROOT, warmup ? "warmup" : "panel")
    prefix = joinpath(panel, "packed")
    n, p = warmup ? (320, 128) : (50_000, 50_000)
    if multi
        ann = hcat(Float64.(isodd.(1:p)), collect(range(-0.5, 0.5; length=p)))
        pi = Dict([0.,0.]=>0.70, [1.,0.]=>0.10, [0.,1.]=>0.10, [1.,1.]=>0.10)
        g = [0.00020 0.00006; 0.00006 0.00024]
        global bench_snps = get_genotypes(prefix, g; storage=:stream, method="BayesC",
            Pi=pi, annotations=ann, G_is_marker_variance=true,
            multi_trait_sampler=(name == "MT-I" ? :I : :II))
    else
        pi = name == "BayesR" ? [0.95, 0.03, 0.015, 0.005] :
             name in ("BayesB", "BayesC") ? 0.99 : 0.0
        global bench_snps = get_genotypes(prefix, 0.20; storage=:stream, method=name,
            Pi=pi, estimatePi=(name == "BayesR"), estimate_variance=true)
    end
    model = nothing
    try
        @assert (bench_snps.nObs, bench_snps.nMarkers) == (n, p)
        @assert bench_snps.markerID == ["snp-$j" for j in 1:p]
        data = multi ? CSV.read(joinpath(panel, "phenotypes.csv"), DataFrame; types=Dict(:ID=>String)) :
                       single_phenotype(bench_snps.stream_backend)
        @assert data.ID == bench_snps.obsID
        formula = "y1 = intercept + bench_snps" * (multi ? "\ny2 = intercept + bench_snps" : "")
        model = build_model(formula, multi ? [0.75 0.22; 0.22 0.90] : 1.0)
        steps, burn = warmup ? (3, 1) : (16, 4)
        path = warmup ? tempname(OUT) : joinpath(OUT, "$name-$seed")
        ispath(path) && error("Output already exists: $path")
        GC.gc()
        println("BEGIN ", REVISION, " ", name, " ", seed, " warmup=", warmup)
        flush(stdout)
        timed = @timed runMCMC(model, data; chain_length=steps, burnin=burn,
            seed, output_samples_frequency=1, output_marker_effect_samples=true,
            marker_trace_format=:binary, marker_trace_frequency=1,
            fast_blocks=false, packed_compute=:cpu, output_folder=path,
            outputEBV=false, output_heritability=false, printout_model_info=false,
            printout_frequency=steps+1, memory_guard=:error, memory_guard_ratio=8GIB/Sys.total_memory())
        peak = Int(Sys.maxrss())
        next_draw = rand(UInt64)
        term = only(model.M)
        @assert size(term.genotypes) == (n, 0) && term.storage_mode === :stream
        @assert model.MCMCinfo.chain_length == steps && model.MCMCinfo.fast_blocks == false
        if multi
            @assert term.annotations.nsteps == 3
            @assert term.multi_trait_sampler === (name == "MT-I" ? :I : :II)
        end
        table = timed.value["marker effects bench_snps"]
        @assert nrow(table) == p * (multi ? 2 : 1)
        CSV.write(joinpath(path, "markers.csv"), table)
        metadata = (; revision=REVISION, method=name, seed, steps, burn,
            fit_seconds=timed.time, allocated_bytes=timed.bytes, peak_rss_bytes=peak,
            output_bytes=sum(filesize, readdir(path; join=true)), next_draw=string(next_draw))
        println("FINISH ", metadata)
        flush(stdout)
        return metadata
    finally
        model === nothing || close(model)
        close(bench_snps)
        global bench_snps = nothing
    end
end

mkpath(OUT)
for name in MODELS
    timing = joinpath(OUT, "$name.csv")
    isfile(timing) && continue
    fit(name, 17; warmup=true)
    rows = [fit(name, seed) for seed in SEEDS]
    CSV.write(timing, DataFrame(rows))
end
