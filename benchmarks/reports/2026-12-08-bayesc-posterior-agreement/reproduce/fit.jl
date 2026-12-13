using CSV, DataFrames, JWAS, LinearAlgebra, Metal, Random

root, scenario = ARGS
root = abspath(root)
scenario in ("fixed", "estimated") || error("Choose fixed or estimated Pi.")
Metal.functional() || error("Metal is unavailable.")
BLAS.set_num_threads(4)
const PASSES = 2_000
const BURNIN = 500
const STARTING_MARKER_VARIANCE = 0.04
const METHOD_ORDER = ("packed-cpu", "packed-metal", "dense",
                      "packed-cpu-fast", "packed-metal-fast", "dense-fast")
const INITIAL_PI = (0.65, 0.8, 0.9, 0.97)
const ACTUAL = scenario == "estimated"

function read_panel(prefix, root)
    backend = JWAS.load_streaming_backend(prefix)
    try
        @assert backend.nObs == 50_000 && backend.nMarkers == 512
        @assert backend.centered
        beta = zeros(Float32, backend.nMarkers)
        beta[1:16] .= [isodd(i) ? 0.18f0 : -0.18f0 for i in 1:16]
        response = randn(MersenneTwister(619), Float32, backend.nObs)
        marker = similar(response)
        for j in findall(!iszero, beta)
            JWAS.decode_marker!(marker, backend, j)
            BLAS.axpy!(beta[j], marker, response)
        end
        if !isfile(joinpath(root, "markers.csv"))
            rng = MersenneTwister(102610)
            heldout = Matrix{Float32}(undef, 1_024, backend.nMarkers)
            for (j, column) in enumerate(eachcol(heldout))
                allele_probability = (0.50, 0.125, 0.25)[mod(j, 3)+1]
                for i in eachindex(column)
                    call = (rand(rng) < allele_probability) + (rand(rng) < allele_probability)
                    column[i] = Float32(call) - backend.marker_means[j]
                end
            end
            CSV.write(joinpath(root, "markers.csv"), DataFrame(Marker_ID=backend.markerID, Truth=beta))
            CSV.write(joinpath(root, "holdout.csv"), DataFrame(
                ID=["heldout_$i" for i in axes(heldout, 1)], Truth=heldout * beta))
            open(joinpath(root, "holdout.f32"), "w") do io
                write(io, permutedims(heldout))
            end
        end
        return DataFrame(ID=backend.obsID, y=response), copy(backend.markerID)
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function load_panel(prefix, dense, pi)
    kwargs = (; method="BayesC", Pi=pi, estimatePi=ACTUAL, estimate_variance=true,
                G_is_marker_variance=true)
    if !dense
        return get_genotypes(prefix, STARTING_MARKER_VARIANCE; storage=:stream, kwargs...)
    end
    backend = JWAS.load_streaming_backend(prefix)
    try
        @assert backend.nObs * backend.nMarkers * sizeof(Float32) < 110_000_000
        calls = Matrix{Float32}(undef, backend.nObs, backend.nMarkers)
        backend.centered = false
        for (j, column) in enumerate(eachcol(calls))
            JWAS.decode_marker!(column, backend, j)
        end
        out = get_genotypes(calls, STARTING_MARKER_VARIANCE; storage=:dense,
                            copy_genotypes=false, double_precision=false,
                            center=true, quality_control=false, kwargs...)
        @assert out.genotypes === calls
        out.obsID = backend.obsID
        out.markerID = backend.markerID
        for j in (1, 16, 223, 512)
            @assert isapprox(sum(x -> abs2(Float64(x)), view(calls, :, j)), backend.xpRinvx[j]; rtol=3e-6)
        end
        return out
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function run_fit(prefix, phenotype, expected_markers, method, index, chain, root)
    folder = joinpath(root, "runs", scenario, method, string(chain))
    ispath(folder) && error("Output folder already exists: $folder")
    mkpath(dirname(folder))
    dense, fast, metal = startswith(method, "dense"), endswith(method, "-fast"), occursin("metal", method)
    pi = ACTUAL ? INITIAL_PI[chain] : 0.99
    rng_seed = 17001 + index * 100 + chain + (ACTUAL ? 10_000 : 0)
    global geno = load_panel(prefix, dense, pi)
    backend = dense ? nothing : geno.stream_backend
    try
        @assert geno.obsID == phenotype.ID && geno.markerID == expected_markers
        model = build_model("y = intercept + geno", 1.0)
        width = isqrt(geno.nObs)
        chain_length = fast ? width * PASSES : PASSES
        shared_cache = fast && !dense ? joinpath(root, "shared.gram") : nothing
        println("AGREEMENT_START $scenario $method chain=$chain seed=$rng_seed pi=$pi")
        flush(stdout)
        local output
        elapsed = @elapsed output = runMCMC(
            model, copy(phenotype); chain_length, burnin=BURNIN, output_samples_frequency=1,
            seed=rng_seed, fast_blocks=fast, independent_blocks=false,
            packed_compute=metal ? :metal : :cpu, packed_gram_cache=shared_cache,
            output_folder=folder, output_marker_effect_samples=true,
            outputEBV=false, output_heritability=false, printout_model_info=false)
        @assert model.MCMCinfo.chain_length == PASSES
        @assert countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == PASSES-BURNIN+1
        effects = output["marker effects geno"]
        @assert length(expected_markers) == nrow(effects) && allunique(effects.Marker_ID)
        @assert Set(effects.Marker_ID) == Set(expected_markers)
        @assert all(isfinite, effects.Estimate) && all(isfinite, effects.SD)
        open(joinpath(folder, "run.tsv"), "w") do io
            println(io, "scenario\tmethod\tchain\tseed\tstarting_pi\tburnin\tpasses\telapsed_seconds")
            println(io, join((scenario, method, chain, rng_seed, pi, BURNIN, PASSES, elapsed), '\t'))
        end
        println("AGREEMENT_DONE $scenario $method chain=$chain elapsed=$elapsed")
        flush(stdout)
    finally
        backend === nothing || JWAS.close_streaming_backend!(backend)
        global geno = nothing
    end
end

phenotype, expected_markers = read_panel(joinpath(root, "panel"), root)
for (index, method) in enumerate(METHOD_ORDER)
    for chain in 1:4
        folder = joinpath(root, "runs", scenario, method, string(chain))
        isfile(joinpath(folder, "run.tsv")) && continue
        run_fit(joinpath(root, "panel"), phenotype, expected_markers, method, index, chain, root)
        GC.gc()
    end
end
