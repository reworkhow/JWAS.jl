using JWAS, DataFrames, LinearAlgebra, Random

# Usage: julia --threads=8 packed_metal_fast_blocks.jl PREFIX WARMUP_PREFIX
#        OUTPUT_DIR GRAM_CACHE OUTER_PASSES [SSD_DEVICE] [--cpu] [--reuse-gram]
options = filter(arg -> startswith(arg, "--"), ARGS)
all(option -> option in ("--cpu", "--reuse-gram"), options) || error("Unknown benchmark option.")
arguments = filter(arg -> !startswith(arg, "--"), ARGS)
length(arguments) in (5, 6) ||
    error("Expected packed prefix, warm-up prefix, output directory, Gram cache path, outer passes, and optional SSD device.")
prefix, warmup, output_dir, gram_cache_path, passes_text = arguments[1:5]
passes = parse(Int, passes_text)
passes > 0 || error("Expected at least one outer pass.")
ssd_device = length(arguments) == 6 ? arguments[6] : nothing
const BENCHMARK_COMPUTE = "--cpu" in options ? :cpu : :metal
const BENCHMARK_REUSE_GRAM = "--reuse-gram" in options
mkpath(output_dir)
output_dir = abspath(output_dir)
cache_path = abspath(gram_cache_path)
isfile(cache_path) == BENCHMARK_REUSE_GRAM ||
    error("Choose a fresh Gram path for a cold build or pass --reuse-gram with an existing file.")
if BENCHMARK_COMPUTE === :metal
    @eval using Metal
    Metal.functional() || error("The Metal benchmark requires a functional Metal GPU.")
end
BLAS.set_num_threads(4)

function device_mib(device)
    output = read(`/usr/sbin/iostat -Id $device`, String)
    return parse(Float64, last(split(output)))
end

function use_uncached_io(backend)
    descriptor, command, enabled = Cint(Base.fd(backend.io)), Cint(48), Cint(1)
    result = @ccall fcntl(descriptor::Cint, command::Cint; enabled::Cint)::Cint
    result == 0 || error("Could not disable data caching on the packed file descriptor.")
end

function fit_case(label, path, gram_cache, outer_passes, pi, seed; ssd_device=nothing)
    global geno = get_genotypes(path, 1.0; storage=:stream, method="BayesC", Pi=pi, estimatePi=false)
    backend = geno.stream_backend
    model = nothing
    try
        n, p = backend.nObs, backend.nMarkers
        width = isqrt(n)
        starts = collect(1:width:p)
        @assert filesize(backend.data_path) == p * cld(n, 4)
        @assert size(geno.genotypes) == (n, 0)
        ssd_device === nothing || use_uncached_io(backend)

        response = randn(MersenneTwister(619), Float32, n)
        marker = similar(response)
        for j in 1:min(p, 16)
            JWAS.decode_marker!(marker, backend, j)
            BLAS.axpy!(isodd(j) ? 0.18f0 : -0.18f0, marker, response)
        end
        phenotypes = DataFrame(ID=geno.obsID, y=response)
        model = build_model("y = intercept + geno", 1.0)
        # F_NOCACHE applies to a file descriptor. The model has its own reader.
        ssd_device === nothing || use_uncached_io(only(model.M).stream_backend)
        is_metal = BENCHMARK_COMPUTE === :metal
        workspace_bytes = if is_metal
            extension = Base.get_extension(JWAS, :JWASMetalExt)
            extension.fast_block_workspace_bytes(backend, starts)
        else
            JWAS.cpu_fast_block_workspace_bytes(backend, starts)
        end
        outdir = joinpath(output_dir, label)
        is_metal && Metal.synchronize()
        gpu_baseline = is_metal ? Int(Metal.device().currentAllocatedSize) : 0
        gpu_peak = Ref(gpu_baseline)
        samples = Ref(0)
        timer = if is_metal
            Timer(0.25; interval=0.25) do _
                gpu_peak[] = max(gpu_peak[], Int(Metal.device().currentAllocatedSize))
                samples[] += 1
            end
        end
        disk_before = ssd_device === nothing ? 0.0 : device_mib(ssd_device)

        println("RUN_START ", label, " n=", n, " p=", p,
            " block=", width, " outer=", outer_passes, " seed=", seed, " pi=", pi,
            " compute=", BENCHMARK_COMPUTE,
            " cache_exists=", gram_cache !== nothing && isfile(gram_cache))
        flush(stdout)
        local output, seconds
        try
            seconds = @elapsed output = runMCMC(model, phenotypes;
                fast_blocks=true, packed_compute=BENCHMARK_COMPUTE, packed_gram_cache=gram_cache,
                chain_length=width * outer_passes, burnin=0, seed, output_folder=outdir,
                output_samples_frequency=1, output_marker_effect_samples=false,
                printout_frequency=1, printout_model_info=false,
                outputEBV=false, output_heritability=false)
            if is_metal
                Metal.synchronize()
                gpu_peak[] = max(gpu_peak[], Int(Metal.device().currentAllocatedSize))
            end
        finally
            timer === nothing || close(timer)
        end
        peak_rss = Sys.maxrss()
        disk_mib = ssd_device === nothing ? 0.0 : device_mib(ssd_device) - disk_before
        @assert model.MCMCinfo.chain_length == outer_passes
        @assert countlines(joinpath(outdir, "MCMC_samples_residual_variance.txt")) == outer_passes + 1
        summary = output["marker effects geno"]
        @assert nrow(summary) == p
        @assert allunique(summary.Marker_ID)
        @assert Set(summary.Marker_ID) == Set(geno.markerID)
        @assert all(isfinite, summary.Estimate) && all(isfinite, summary.SD) &&
            all(isfinite, summary.Model_Frequency)
        if n >= 50_000 && p >= 16
            signal_ids = Set(view(geno.markerID, 1:16))
            any(row -> row.Marker_ID in signal_ids && row.Model_Frequency > 0, eachrow(summary)) ||
                error("The synthetic fit recovered none of the 16 simulated signal markers.")
        end
        println("METRIC ", label, " elapsed=", seconds, " rss_bytes=", peak_rss,
            " gpu_peak_bytes=", gpu_peak[], " gpu_baseline_bytes=", gpu_baseline,
            " gpu_samples=", samples[], " workspace_bytes=", workspace_bytes,
            " cache_bytes=", gram_cache === nothing ? 0 : filesize(gram_cache),
            " disk_mib=", disk_mib, " mean_active=", sum(only(model.M).meanDelta[1]))
        flush(stdout)
    finally
        model === nothing || close(model)
        close(geno)
        global geno = nothing
    end
    return nothing
end

println("SOURCE ", pathof(JWAS), " Julia=", VERSION, " compute=", BENCHMARK_COMPUTE,
    " Julia_threads=", Threads.nthreads(), " BLAS_threads=", BLAS.get_num_threads())
BENCHMARK_COMPUTE === :metal && println("Metal=", Base.pkgversion(Metal), " device=", Metal.device().name)
fit_case("warmup", warmup, nothing, 2, 0.10, 314)
GC.gc()
original = BENCHMARK_REUSE_GRAM ? stat(cache_path) : nothing
fit_case("sparse", prefix, cache_path, passes, 0.99, 73; ssd_device)
cache_identity = original === nothing ? stat(cache_path) : original
GC.gc()
fit_case("high", prefix, cache_path, passes, 0.10, 314; ssd_device)
reused = stat(cache_path)
@assert (reused.inode, reused.size, reused.mtime) ==
    (cache_identity.inode, cache_identity.size, cache_identity.mtime)
