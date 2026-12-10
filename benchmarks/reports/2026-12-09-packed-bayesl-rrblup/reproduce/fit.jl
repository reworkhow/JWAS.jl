using CSV, DataFrames, JWAS, LinearAlgebra, Random

const FAMILIES = ("BayesL", "RR-BLUP")
const ROUTES = ("dense", "packed-cpu", "packed-metal",
                "dense-fast", "packed-cpu-fast", "packed-metal-fast")
const GENOMIC_VARIANCE = 0.20
const RESIDUAL_VARIANCE = 1.0

function simulated_phenotype(backend)
    effects = zeros(Float32, backend.nMarkers)
    effects[1:16] .= [isodd(j) ? 0.18f0 : -0.18f0 for j in 1:16]
    response = randn(MersenneTwister(619), Float32, backend.nObs)
    marker = similar(response)
    for j in 1:16
        JWAS.decode_marker!(marker, backend, j)
        BLAS.axpy!(effects[j], marker, response)
    end
    return DataFrame(ID=backend.obsID, y=response), DataFrame(Marker_ID=backend.markerID, Truth=effects)
end

function import_genotypes(prefix, family, dense)
    prior = (; method=family, Pi=0.0, estimatePi=false, estimate_variance=true, estimate_scale=false)
    if !dense
        return get_genotypes(prefix, GENOMIC_VARIANCE; storage=:stream, prior...)
    end
    backend = JWAS.load_streaming_backend(prefix)
    try
        dense_bytes = Int128(backend.nObs) * backend.nMarkers * sizeof(Float32)
        dense_bytes <= min(10_000_000_000, Sys.total_memory() ÷ 6) ||
            error("The dense reference matrix exceeds the benchmark RAM allowance.")
        X = Matrix{Float32}(undef, backend.nObs, backend.nMarkers)
        backend.centered = false
        for (marker, column) in enumerate(eachcol(X))
            JWAS.decode_marker!(column, backend, marker)
        end
        input = get_genotypes(X, GENOMIC_VARIANCE; storage=:dense, prior...,
                              center=true, copy_genotypes=false, quality_control=false)
        @assert input.genotypes === X
        input.obsID, input.markerID = backend.obsID, backend.markerID
        for marker in (1, cld(backend.nMarkers, 2), backend.nMarkers)
            norm = sum(x -> abs2(Float64(x)), view(X, :, marker))
            @assert isapprox(norm, backend.xpRinvx[marker]; rtol=3e-6)
        end
        return input
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function fixture_metadata(root, prefix, warmup)
    if warmup
        backend = JWAS.load_streaming_backend(prefix)
        try
            return simulated_phenotype(backend)
        finally
            JWAS.close_streaming_backend!(backend)
        end
    end
    phenotype = CSV.read(joinpath(root, "phenotypes.csv"), DataFrame; types=Dict(:ID=>String, :y=>Float32))
    markers = CSV.read(joinpath(root, "markers.csv"), DataFrame; types=Dict(:Marker_ID=>String))
    return phenotype, markers
end

function check_fit(model, output, folder, family, markers, fast, dense, passes, burnin)
    term = only(model.M)
    @assert model.MCMCinfo.chain_length == passes
    @assert term.method == family && !term.estimatePi && !haskey(output, "pi_geno")
    @assert countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == passes-burnin+1
    @assert countlines(joinpath(folder, "MCMC_samples_marker_effects_variances_geno.txt")) == passes-burnin
    @assert !isfile(joinpath(folder, "MCMC_samples_marker_effects_geno_y.txt"))
    @assert (term.MArray !== false) == (fast && dense)
    if fast && dense
        @assert all(block -> Base.mightalias(block, term.genotypes), term.MArray)
    end
    effects = output["marker effects geno"]
    @assert nrow(effects) == length(markers) && allunique(effects.Marker_ID)
    @assert Set(effects.Marker_ID) == Set(markers)
    @assert all(isfinite, effects.Estimate) && all(x -> isfinite(x) && x >= 0, effects.SD)
    @assert all(isone, effects.Model_Frequency)

    marker_variance, residual_variance = Float64(term.G.val), Float64(model.R.val)
    @assert all(x -> isfinite(x) && x > 0, (marker_variance, residual_variance, term.G.scale))
    local_scale_count = 0
    local_scale_min = local_scale_mean = local_scale_max = missing
    implied_genomic_variance = marker_variance * term.sum2pq
    if family == "BayesL"
        scales = term.gammaArray
        local_scale_count = length(scales)
        @assert local_scale_count == length(markers)
        @assert all(x -> isfinite(x) && x > 0, scales)
        local_scale_min, local_scale_max = extrema(scales)
        local_scale_mean = sum(scales) / local_scale_count
        frequencies = vec(term.alleleFreq)
        implied_genomic_variance = marker_variance *
            sum(i -> 2 * frequencies[i] * (1 - frequencies[i]) * scales[i], eachindex(scales))
    end
    @assert isfinite(implied_genomic_variance) && implied_genomic_variance > 0
    return (; marker_variance, residual_variance, marker_variance_prior_scale=Float64(term.G.scale),
            implied_genomic_variance, local_scale_count, local_scale_min, local_scale_mean, local_scale_max)
end

function fit(root, prefix, folder, family, route, seed, passes, burnin, cache; warmup=false)
    dense, metal, fast = startswith(route, "dense"), occursin("metal", route), endswith(route, "-fast")
    phenotypes, markers = fixture_metadata(root, prefix, warmup)
    load_seconds = @elapsed begin
        global geno = import_genotypes(prefix, family, dense)
    end
    backend = dense ? nothing : geno.stream_backend
    try
        n, p = geno.nObs, geno.nMarkers
        warmup || @assert (n, p) == (50_000, 50_000)
        @assert geno.obsID == phenotypes.ID && geno.markerID == markers.Marker_ID
        dense || @assert size(geno.genotypes) == (n, 0)
        model = build_model("y = intercept + geno", RESIDUAL_VARIANCE)
        width = fast ? isqrt(n) : 1
        chain_length = width * passes
        cache_status = cache === nothing ? "unused" : isfile(cache) ? "reuse" : "build"
        printout_frequency = passes + 1
        println("FIT_BEGIN family=$family route=$route seed=$seed passes=$passes warmup=$warmup")
        flush(stdout)
        elapsed = @elapsed output = runMCMC(
            model, phenotypes; chain_length, burnin, output_samples_frequency=1,
            fast_blocks=fast, independent_blocks=false, output_folder=folder,
            seed, packed_compute=metal ? :metal : :cpu, packed_gram_cache=cache,
            output_marker_effect_samples=false, outputEBV=false, output_heritability=false,
            printout_model_info=false, printout_frequency, memory_guard=:error, memory_guard_ratio=0.40)
        metal && Metal.synchronize()
        model_checks = check_fit(model, output, folder, family, markers.Marker_ID, fast, dense, passes, burnin)
        output_bytes = sum(filesize, filter(isfile, readdir(folder; join=true)))
        dense_backing_bytes = dense ? JWAS.genotype_storage_report(only(model.M)).backing_matrix_bytes : 0
        if dense
            @assert dense_backing_bytes == Int128(n) * p * sizeof(Float32)
        end
        if !warmup
            CSV.write(joinpath(folder, "model_checks.tsv"), DataFrame([model_checks]); delim='\t')
            metadata = (family, route, seed, n, p, passes, burnin, width, chain_length,
                        load_seconds, elapsed, output_bytes, dense_backing_bytes,
                        cache_status, Threads.nthreads(), BLAS.get_num_threads())
            open(joinpath(folder, "run.tsv"), "w") do io
                println(io, join(("family", "route", "seed", "n", "p", "passes", "burnin", "block_width",
                                 "chain_length", "load_seconds", "run_seconds", "output_bytes",
                                 "dense_backing_bytes", "gram_cache", "julia_threads", "blas_threads"), '\t'))
                println(io, join(metadata, '\t'))
            end
            println("FIT_DONE $(join(metadata, '\t'))")
            flush(stdout)
        end
    finally
        backend === nothing || JWAS.close_streaming_backend!(backend)
        global geno = nothing
    end
    return nothing
end

function main(args)
    length(args) == 6 || error("Usage: fit.jl SCRATCH FAMILY ROUTE SEED PASSES BURNIN")
    root, family, route = abspath(args[1]), args[2], args[3]
    seed, passes, burnin = parse.(Int, args[4:6])
    family in FAMILIES && route in ROUTES || error("Unknown family or route.")
    0 <= burnin < passes || error("Require 0 <= burnin < passes.")
    if occursin("metal", route)
        Metal.functional() || error("Metal is not available.")
        println("METAL version=$(Base.pkgversion(Metal)) device=$(Metal.device().name)")
    end
    BLAS.set_num_threads(4)
    println("SOURCE Julia=$VERSION JWAS=$(pathof(JWAS))")
    folder = joinpath(root, "runs", family, route, string(seed))
    ispath(folder) && error("Output folder already exists: $folder")
    mkpath(dirname(folder))
    mktempdir(root; prefix="compile-warmup-") do tmp
        fit(root, joinpath(root, "warmup"), joinpath(tmp, "fit"),
            family, route, 617, 2, 1, nothing; warmup=true)
    end
    GC.gc()
    cache = startswith(route, "packed") && endswith(route, "-fast") ? joinpath(root, "shared.gram") : nothing
    fit(root, joinpath(root, "panel"), folder, family, route, seed, passes, burnin, cache)
end

if length(ARGS) == 6 && occursin("metal", ARGS[3])
    using Metal
end
main(ARGS)
