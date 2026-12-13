using JWAS, DataFrames, LinearAlgebra, Random

method, panel, warmup, output, passes_arg, pi_arg, seed_arg, limit_arg, cache_arg = ARGS
method in ("packed-cpu", "packed-metal", "packed-cpu-fast", "packed-metal-fast",
           "dense", "dense-fast") || error("Unknown BayesC benchmark method.")
const USE_METAL = occursin("metal", method)
const FAST = endswith(method, "-fast")
const DENSE = startswith(method, "dense")
if USE_METAL
    @eval using Metal
    Metal.functional() || error("Metal is unavailable.")
end
BLAS.set_num_threads(4)

function input_genotypes(prefix, limit, pi)
    if !DENSE
        limit == 0 || error("Packed fits use all markers in their input.")
        return get_genotypes(prefix, 1.0; storage=:stream, method="BayesC",
                             Pi=pi, estimatePi=false)
    end
    backend = JWAS.load_streaming_backend(prefix)
    try
        p = min(limit, backend.nMarkers)
        bytes = Int128(backend.nObs) * p * sizeof(Float32)
        0 < bytes <= 10_000_000_000 && bytes <= Sys.total_memory() ÷ 6 ||
            error("The dense benchmark is limited to a small RAM-resident panel.")
        dosages = Matrix{Float32}(undef, backend.nObs, p)
        backend.centered = false
        for j in axes(dosages, 2)
            JWAS.decode_marker!(view(dosages, :, j), backend, j)
        end
        geno = get_genotypes(dosages, 1.0; storage=:dense, method="BayesC",
                             Pi=pi, estimatePi=false, copy_genotypes=false,
                             double_precision=false, quality_control=false, center=true)
        geno.obsID = backend.obsID
        geno.markerID = backend.markerID[1:p]
        @assert geno.genotypes === dosages
        for j in (1, cld(p, 2), p)
            observed = sum(x -> abs2(Float64(x)), view(dosages, :, j))
            @assert isapprox(observed, backend.xpRinvx[j]; rtol=3e-6)
        end
        return geno
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function fit_case(label, prefix, folder, passes, pi, seed, limit, cache)
    load_seconds = @elapsed begin
        global geno = input_genotypes(prefix, limit, pi)
    end
    backend = DENSE ? nothing : geno.stream_backend
    try
        n, p = geno.nObs, geno.nMarkers
        if backend !== nothing
            @assert size(geno.genotypes) == (n, 0)
            @assert filesize(backend.data_path) == p * cld(n, 4)
        end
        signal = randn(MersenneTwister(619), Float32, n)
        marker = similar(signal)
        for j in 1:16
            values = if DENSE
                view(geno.genotypes, :, j)
            else
                JWAS.decode_marker!(marker, backend, j)
                marker
            end
            BLAS.axpy!(isodd(j) ? 0.18f0 : -0.18f0, values, signal)
        end
        phenotypes = DataFrame(ID=geno.obsID, y=signal)
        model = build_model("y = intercept + geno", 1.0)
        width = FAST ? isqrt(n) : 1
        chain_length = width * passes
        gpu_baseline = USE_METAL ? Int(Metal.device().currentAllocatedSize) : 0
        gpu_peak = Ref(gpu_baseline)
        gpu_samples = Ref(0)
        timer = if USE_METAL
            Timer(0.25; interval=0.25) do _
                gpu_peak[] = max(gpu_peak[], Int(Metal.device().currentAllocatedSize))
                gpu_samples[] += 1
            end
        end

        println("RUN_START ", label, " n=", n, " p=", p, " passes=", passes,
                " chain_length=", chain_length, " seed=", seed, " pi=", pi,
                " cache_exists=", cache !== nothing && isfile(cache))
        flush(stdout)
        local elapsed, results
        try
            elapsed = @elapsed results = runMCMC(model, phenotypes; fast_blocks=FAST,
                chain_length, seed, output_folder=folder, output_samples_frequency=1,
                output_marker_effect_samples=false, outputEBV=false, output_heritability=false,
                printout_frequency=1, printout_model_info=false,
                packed_compute=USE_METAL ? :metal : :cpu, packed_gram_cache=cache)
            if USE_METAL
                Metal.synchronize()
                gpu_peak[] = max(gpu_peak[], Int(Metal.device().currentAllocatedSize))
            end
        finally
            timer === nothing || close(timer)
        end
        summary = results["marker effects geno"]
        @assert model.MCMCinfo.chain_length == passes
        @assert countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == passes + 1
        @assert nrow(summary) == p && allunique(summary.Marker_ID)
        @assert Set(summary.Marker_ID) == Set(geno.markerID)
        @assert all(isfinite, summary.Estimate) && all(isfinite, summary.SD)
        @assert all(f -> 0 <= f <= 1, summary.Model_Frequency)
        signal_ids = Set(geno.markerID[1:16])
        @assert any(row -> row.Marker_ID in signal_ids && row.Model_Frequency > 0, eachrow(summary))
        if DENSE
            @assert JWAS.genotype_storage_report(only(model.M)).backing_matrix_count == 1
        end
        println("BENCHMARK ", label, " load_seconds=", load_seconds,
                " run_seconds=", elapsed, " maxrss_bytes=", Sys.maxrss(),
                " gpu_baseline_bytes=", gpu_baseline, " gpu_peak_bytes=", gpu_peak[],
                " gpu_samples=", gpu_samples[], " samples=", passes,
                " mean_active=", sum(only(model.M).meanDelta[1]),
                " output_bytes=", sum(filesize, readdir(folder; join=true)))
        flush(stdout)
    finally
        backend === nothing || JWAS.close_streaming_backend!(backend)
        global geno = nothing
    end
    return nothing
end

println("SOURCE ", pathof(JWAS), " Julia=", VERSION, " method=", method,
        " Julia_threads=", Threads.nthreads(), " BLAS_threads=", BLAS.get_num_threads())
USE_METAL && println("METAL ", Base.pkgversion(Metal), " ", Metal.device().name)
mkpath(output)
fit_case("warmup", warmup, joinpath(output, "warmup"), 2, 0.10, 619,
         DENSE ? 1024 : 0, nothing)
GC.gc()
fit_case("target", panel, joinpath(output, "target"), parse(Int, passes_arg),
         parse(Float64, pi_arg), parse(Int, seed_arg), parse(Int, limit_arg),
         cache_arg == "-" ? nothing : cache_arg)
