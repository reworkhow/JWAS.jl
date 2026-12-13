using CSV, DataFrames, JWAS, LinearAlgebra, Random

const ROWS = 50_000
const MARKERS = 50_000
const PASSES = parse(Int, get(ENV, "JWAS_AGREEMENT_PASSES", "360"))
const BURNIN = parse(Int, get(ENV, "JWAS_AGREEMENT_BURNIN", "100"))
const PRIOR_PI = 0.99
const MARKER_VARIANCE_PRIOR_MEAN = 0.04
const METHODS = ("dense", "dense-fast", "packed-cpu", "packed-cpu-fast", "packed-metal", "packed-metal-fast")

function prepare(prefix, root)
    backend = JWAS.load_streaming_backend(prefix)
    try
        @assert backend.nObs == ROWS && backend.nMarkers == MARKERS && backend.centered
        effects = zeros(Float32, MARKERS)
        effects[1:16] .= [isodd(i) ? 0.18f0 : -0.18f0 for i in 1:16]
        response = randn(MersenneTwister(619), Float32, ROWS)
        marker = similar(response)
        for j in findall(!iszero, effects)
            JWAS.decode_marker!(marker, backend, j)
            BLAS.axpy!(effects[j], marker, response)
        end
        # Use rows as columns so that the written design is row-major.
        rng = MersenneTwister(102610)
        holdout = Matrix{Float32}(undef, MARKERS, 512)
        for sample in eachcol(holdout)
            for j in eachindex(sample)
                p = (0.5, 0.125, 0.25)[mod(j, 3)+1]
                sample[j] = Float32((rand(rng) < p) + (rand(rng) < p)) - backend.marker_means[j]
            end
        end
        CSV.write(joinpath(root, "phenotypes.csv"), DataFrame(ID=backend.obsID, y=response))
        CSV.write(joinpath(root, "markers.csv"), DataFrame(Marker_ID=backend.markerID, Truth=effects))
        CSV.write(joinpath(root, "holdout.csv"), DataFrame(
            ID=["heldout_$i" for i in axes(holdout, 2)], Truth=transpose(holdout) * effects))
        open(joinpath(root, "holdout.f32"), "w") do io
            write(io, holdout)
        end
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function load_genotypes(prefix, dense)
    args = (; method="BayesC", Pi=PRIOR_PI, estimatePi=false, estimate_variance=true,
              G_is_marker_variance=true)
    if !dense
        return get_genotypes(prefix, MARKER_VARIANCE_PRIOR_MEAN; storage=:stream, args...)
    end
    backend = JWAS.load_streaming_backend(prefix)
    try
        @assert backend.nObs == ROWS && backend.nMarkers == MARKERS
        # Adopt exactly one dense Float32 matrix, resident in RAM throughout the fit.
        @assert Int128(backend.nObs) * backend.nMarkers * sizeof(Float32) <= 10_000_000_000
        calls = Matrix{Float32}(undef, ROWS, MARKERS)
        backend.centered = false
        for (j, column) in enumerate(eachcol(calls))
            JWAS.decode_marker!(column, backend, j)
        end
        out = get_genotypes(calls, MARKER_VARIANCE_PRIOR_MEAN; storage=:dense,
                            copy_genotypes=false, double_precision=false,
                            center=true, quality_control=false, args...)
        @assert out.genotypes === calls
        out.obsID, out.markerID = backend.obsID, backend.markerID
        for j in (1, 16, 223, 256, 25_000, 50_000)
            @assert isapprox(sum(x -> abs2(Float64(x)), view(calls, :, j)), backend.xpRinvx[j]; rtol=3e-6)
        end
        return out
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function fit(root, prefix, method, chain)
    index = findfirst(==(method), METHODS)
    index === nothing && error("Unknown method $method")
    max_chains = method == "packed-metal-fast" ? 6 : 4
    1 <= chain <= max_chains || error("Chain number must be between one and $max_chains")
    0 <= BURNIN < PASSES || error("Burn-in must be smaller than the number of passes")
    dense, fast, metal = startswith(method, "dense"), endswith(method, "-fast"), occursin("metal", method)
    folder = joinpath(root, "runs", "fixed", method, string(chain))
    ispath(folder) && error("Output folder already exists: $folder")
    mkpath(dirname(folder))
    phenotype = CSV.read(joinpath(root, "phenotypes.csv"), DataFrame; types=Dict(:ID=>String, :y=>Float32))
    markers = CSV.read(joinpath(root, "markers.csv"), DataFrame; types=Dict(:Marker_ID=>String))
    genotype_load = @elapsed begin
        global geno = load_genotypes(prefix, dense)
    end
    backend = dense ? nothing : geno.stream_backend
    try
        @assert (geno.nObs, geno.nMarkers) == (ROWS, MARKERS)
        @assert geno.obsID == phenotype.ID && geno.markerID == markers.Marker_ID
        model = build_model("y = intercept + geno", 1.0)
        chain_length = fast ? isqrt(ROWS) * PASSES : PASSES
        cache = fast && !dense ? joinpath(root, "shared.gram") : nothing
        rng_seed = 64000 + 100 * index + chain
        println("RUN_START $method chain=$chain seed=$rng_seed passes=$PASSES burnin=$BURNIN load=$genotype_load")
        flush(stdout)
        local output
        seconds = @elapsed output = runMCMC(
            model, phenotype; chain_length, burnin=BURNIN, output_samples_frequency=1,
            seed=rng_seed, fast_blocks=fast, independent_blocks=false,
            packed_compute=metal ? :metal : :cpu, packed_gram_cache=cache,
            output_folder=folder, output_marker_effect_samples=true,
            outputEBV=false, output_heritability=false, printout_model_info=false,
            printout_frequency=30, memory_guard=:error, memory_guard_ratio=0.25)
        @assert model.MCMCinfo.chain_length == PASSES
        @assert countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == PASSES-BURNIN+1
        if dense
            @assert JWAS.genotype_storage_report(only(model.M)).backing_matrix_count == 1
        end
        effect_summary = output["marker effects geno"]
        @assert nrow(effect_summary) == MARKERS && allunique(effect_summary.Marker_ID)
        @assert Set(effect_summary.Marker_ID) == Set(markers.Marker_ID)
        @assert all(isfinite, effect_summary.Estimate) && all(isfinite, effect_summary.SD)
        open(joinpath(folder, "run.tsv"), "w") do io
            println(io, "scenario\tmethod\tchain\tseed\tstarting_pi\tburnin\tpasses\telapsed_seconds")
            println(io, join(("fixed", method, chain, rng_seed, PRIOR_PI, BURNIN, PASSES, seconds), '\t'))
        end
        println("RUN_DONE $method chain=$chain elapsed=$seconds maxrss_bytes=$(Sys.maxrss())")
        flush(stdout)
    finally
        backend === nothing || JWAS.close_streaming_backend!(backend)
        global geno = nothing
    end
end

root, method = ARGS[1:2]
root = abspath(root)
prefix = joinpath(root, "panel")
if method == "prepare"
    BLAS.set_num_threads(1)
    prepare(prefix, root)
else
    if occursin("metal", method)
        @eval using Metal
        Metal.functional() || error("Metal is unavailable.")
    end
    BLAS.set_num_threads(startswith(method, "dense") ? 4 : 1)
    fit(root, prefix, method, parse(Int, ARGS[3]))
end
