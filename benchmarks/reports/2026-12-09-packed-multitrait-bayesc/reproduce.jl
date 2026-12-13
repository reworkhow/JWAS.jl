using CSV, DataFrames, JWAS, LinearAlgebra, Random, Statistics

const PEOPLE, MARKERS = 3_000, 2_048
const SEEDS = (42611, 59203)
const ORDINARY_PASSES, ORDINARY_BURNIN = 96, 24
const FAST_WIDTH, FAST_PASSES, FAST_BURNIN = 16, 24, 8
const SAMPLE_FREQUENCY = 2
const METAL_TILE_WIDTH = 128
const TRAITS = ("y1", "y2")
const ROUTES = ("dense", "packed-cpu", "packed-metal",
                "dense-fast", "packed-cpu-fast", "packed-metal-fast")

function logical_bytes(path)
    return sum((filesize(joinpath(dir, file)) for (dir, _, files) in walkdir(path)
                for file in files); init=0)
end

function prepare_panel(root, people, markers)
    @assert people * markers * sizeof(Float32) < 32_000_000
    mkpath(root)
    rng = MersenneTwister(76542)
    people_ids = ["sample-$i" for i in 1:people]
    marker_ids = ["snp-$i" for i in 1:markers]
    calls = Matrix{UInt8}(undef, people, markers)
    for j in axes(calls, 2)
        p = 0.18 + 0.24 * rand(rng)
        for i in axes(calls, 1)
            calls[i, j] = (rand(rng) < p) + (rand(rng) < p)
        end
    end

    raw = joinpath(root, "genotypes.csv")
    open(raw, "w") do io
        println(io, "ID,", join(marker_ids, ','))
        for i in axes(calls, 1)
            print(io, people_ids[i])
            for j in axes(calls, 2)
                print(io, ',', calls[i, j])
            end
            println(io)
        end
    end
    @assert filesize(raw) < 14_000_000
    prefix = joinpath(root, "packed")
    prepare_streaming_genotypes(raw; output_prefix=prefix, quality_control=false,
                               conversion_mode=:lowmem, disk_guard_ratio=0.1)

    y1 = Vector{Union{Missing,Float32}}(randn(rng, Float32, people))
    y2 = Vector{Union{Missing,Float32}}(0.35f0 .* y1 .+ randn(rng, Float32, people))
    for j in 1:min(16, markers)
        column = view(calls, :, j)
        centered = Float32.(column) .- Float32(mean(column))
        y1 .+= (isodd(j) ? 0.22f0 : -0.22f0) .* centered
        y2 .+= (j <= 8 ? 0.19f0 : -0.19f0) .* centered
    end
    y1[5:19:end] .= missing
    y2[12:19:end] .= missing
    CSV.write(joinpath(root, "phenotypes.csv"), DataFrame(ID=people_ids, y1=y1, y2=y2))
    return prefix
end

function import_genotypes(prefix, dense)
    G = Float64[0.009 0.004; 0.004 0.011]
    pi = Dict([0.0, 0.0] => 0.65, [1.0, 0.0] => 0.12,
              [0.0, 1.0] => 0.11, [1.0, 1.0] => 0.12)
    nmarkers = parse(Int, JWAS._read_streaming_manifest(prefix * ".meta")["nMarkers"])
    ann = hcat(Float64.(isodd.(1:nmarkers)), collect(range(-0.5, 0.5; length=nmarkers)))
    priors = (; method="BayesC", Pi=pi, annotations=ann, G_is_marker_variance=true,
              multi_trait_sampler=:I)
    dense || return get_genotypes(prefix, G; storage=:stream, priors...)
    backend = JWAS.load_streaming_backend(prefix)
    try
        bytes = Int128(backend.nObs) * backend.nMarkers * sizeof(Float32)
        bytes <= min(32_000_000, Sys.total_memory() ÷ 16) || error("Dense reference exceeds the RAM allowance.")
        X = Matrix{Float32}(undef, backend.nObs, backend.nMarkers)
        backend.centered = false
        for (marker, column) in enumerate(eachcol(X))
            JWAS.decode_marker!(column, backend, marker)
        end
        input = get_genotypes(X, G; priors..., quality_control=false, copy_genotypes=false)
        @assert input.genotypes === X
        input.obsID, input.markerID = backend.obsID, backend.markerID
        for j in (1, cld(nmarkers, 2), nmarkers)
            @assert isapprox(sum(x -> abs2(Float64(x)), view(X, :, j)), backend.xpRinvx[j]; rtol=3e-6)
        end
        return input
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function fit(root, route, seed, folder, cache; warmup=false)
    dense = startswith(route, "dense")
    metal = occursin("metal", route)
    fast = endswith(route, "-fast")
    panel = joinpath(root, warmup ? "warmup" : "panel")
    phenotypes = CSV.read(joinpath(panel, "phenotypes.csv"), DataFrame; types=Dict(:ID=>String))
    load_seconds = @elapsed global benchmark_mt_genotypes = import_genotypes(joinpath(panel, "packed"), dense)
    term = benchmark_mt_genotypes
    try
        people, markers = term.nObs, term.nMarkers
        warmup || @assert (people, markers) == (PEOPLE, MARKERS)
        @assert term.obsID == phenotypes.ID
        dense || @assert size(term.genotypes) == (people, 0)
        model = build_model("y1 = intercept + benchmark_mt_genotypes\ny2 = intercept + benchmark_mt_genotypes",
                            Float64[0.75 0.22; 0.22 0.9])
        passes = warmup ? 2 : fast ? FAST_PASSES : ORDINARY_PASSES
        burnin = warmup ? 1 : fast ? FAST_BURNIN : ORDINARY_BURNIN
        sample_frequency = warmup ? 1 : SAMPLE_FREQUENCY
        chain_length = fast ? FAST_WIDTH * passes : passes
        cache_status = cache === nothing ? "none" : isfile(cache) ? "reused" : "built"
        elapsed = @elapsed result = runMCMC(model, phenotypes; chain_length, burnin,
            output_samples_frequency=sample_frequency, fast_blocks=fast ? FAST_WIDTH : false,
            packed_compute=metal ? :metal : :cpu, packed_block_size=METAL_TILE_WIDTH,
            packed_gram_cache=cache, output_folder=folder, output_marker_effect_samples=false,
            outputEBV=false, output_heritability=false, seed, memory_guard=:error,
            memory_guard_ratio=0.25, printout_model_info=false, printout_frequency=passes+1)
        @assert model.MCMCinfo.chain_length == passes
        @assert only(model.M).annotations.nsteps == 3
        effects = result["marker effects benchmark_mt_genotypes"]
        @assert nrow(effects) == 2 * markers && all(isfinite, effects.Estimate)
        coefficients = result["annotation coefficients benchmark_mt_genotypes"]
        @assert nrow(coefficients) == 9 && all(isfinite, coefficients.Estimate)
        @assert allunique(zip(coefficients.Step, coefficients.Annotation))
        @assert !any(startswith("MCMC_samples_marker_effects_benchmark_mt_genotypes_y"), readdir(folder))
        warmup && return nothing
        bytes = logical_bytes(folder)
        CSV.write(joinpath(folder, "effect_comparison_input.csv"), effects)
        CSV.write(joinpath(folder, "annotation_comparison_input.csv"), coefficients)
        return (; route, seed, people, markers, passes, burnin, sample_frequency, chain_length,
                saved_draws=(passes-burnin) ÷ sample_frequency,
                fast_block_width=fast ? FAST_WIDTH : 0,
                ordinary_metal_tile_width=metal && !fast ? METAL_TILE_WIDTH : 0,
                load_seconds, run_seconds=elapsed,
                output_bytes=bytes, cache_status, gram_bytes=cache === nothing ? 0 : filesize(cache),
                julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads())
    finally
        dense || JWAS.close_streaming_backend!(term.stream_backend)
        global benchmark_mt_genotypes = nothing
    end
end

function child(root, route)
    BLAS.set_num_threads(1)
    if occursin("metal", route)
        Metal.functional() || error("Metal requires an Apple GPU.")
    end
    mktempdir(root; prefix="warmup-") do warm
        fit(root, route, 682, joinpath(warm, "fit"), nothing; warmup=true)
    end
    cache = startswith(route, "packed") && endswith(route, "-fast") ?
        joinpath(root, "shared-fast-gram.bin") : nothing
    records = NamedTuple[]
    for seed in SEEDS
        GC.gc()
        push!(records, fit(root, route, seed, joinpath(root, "$route-$seed"), cache))
    end
    CSV.write(joinpath(root, "$route-metrics.csv"), DataFrame(records))
end

marker_id(value) = replace(strip(String(value)), r"^[\"']+|[\"']+$" => "")

function effect_table(folder, expected_keys, which)
    effects = CSV.read(joinpath(folder, "effect_comparison_input.csv"), DataFrame;
                       types=Dict(:Trait=>String, :Marker_ID=>String))
    effects.Trait = strip.(String.(effects.Trait))
    effects.Marker_ID = marker_id.(effects.Marker_ID)
    keys = collect(zip(effects.Trait, effects.Marker_ID))
    @assert length(keys) == length(expected_keys) && allunique(keys) && Set(keys) == expected_keys
    return select(effects, :Trait, :Marker_ID, :Estimate => Symbol(which, :_effect),
                  :Model_Frequency => Symbol(which, :_inclusion))
end

function annotation_max_difference(reference, test)
    coefs(folder) = CSV.read(joinpath(folder, "annotation_comparison_input.csv"), DataFrame)
    keys = [:Step, :Annotation]
    left, right = coefs(reference), coefs(test)
    @assert nrow(left) == nrow(right) == 9
    @assert Set(zip(left.Step, left.Annotation)) == Set(zip(right.Step, right.Annotation))
    aligned = innerjoin(select(left, keys..., :Estimate=>:dense),
                        select(right, keys..., :Estimate=>:packed); on=keys, validate=(true, true))
    @assert nrow(aligned) == 9
    return maximum(abs, aligned.dense .- aligned.packed)
end

function compare(root)
    expected_keys = Set((trait, "snp-$marker") for trait in TRAITS for marker in 1:MARKERS)
    summary, sample = NamedTuple[], DataFrame()
    for route in ROUTES[2:end], seed in SEEDS
        startswith(route, "packed") || continue
        baseline = endswith(route, "-fast") ? "dense-fast" : "dense"
        reference, test = joinpath(root, "$baseline-$seed"), joinpath(root, "$route-$seed")
        joined = innerjoin(effect_table(reference, expected_keys, :dense),
                          effect_table(test, expected_keys, :packed);
                          on=[:Trait, :Marker_ID], validate=(true, true))
        keys = collect(zip(joined.Trait, joined.Marker_ID))
        @assert nrow(joined) == length(expected_keys) && allunique(keys) && Set(keys) == expected_keys
        @assert all(isfinite, joined.dense_effect) && all(isfinite, joined.packed_effect)
        for trait in TRAITS
            rows = filter(:Trait=>==(trait), joined)
            @assert nrow(rows) == MARKERS
            difference = rows.dense_effect .- rows.packed_effect
            push!(summary, (; route, seed, trait, matched_markers=nrow(rows),
                    effect_correlation=cor(rows.dense_effect, rows.packed_effect),
                    inclusion_correlation=cor(rows.dense_inclusion, rows.packed_inclusion),
                    effect_rmse=sqrt(mean(abs2, difference)), effect_max_difference=maximum(abs, difference),
                    annotation_max_difference=annotation_max_difference(reference, test)))
            chosen = filter(:Marker_ID=>in(("snp-1", "snp-2", "snp-10", "snp-2048")), rows)
            @assert nrow(chosen) == 4
            chosen.route = fill(route, nrow(chosen))
            chosen.seed = fill(seed, nrow(chosen))
            append!(sample, chosen)
        end
    end
    return DataFrame(summary), sample
end

function measurement(log, label)
    hit = match(Regex("^\\s*(\\d+)\\s+" * label, "m"), log)
    return hit === nothing ? missing : parse(Int, hit.captures[1])
end

function main(out)
    Sys.isapple() || error("This reproducer compares Apple Metal and measures macOS process memory.")
    mkpath(out)
    mktempdir(; prefix="jwas-packed-mt-bench-") do root
        prepare_panel(joinpath(root, "warmup"), 320, 32)
        prepare_panel(joinpath(root, "panel"), PEOPLE, MARKERS)
        panel = joinpath(root, "panel")
        project = dirname(Base.active_project())
        rows = DataFrame()
        for route in ROUTES
            log = joinpath(root, "$route.log")
            cmd = `/usr/bin/time -l $(Base.julia_cmd()) --startup-file=no --threads=2 --project=$project $(abspath(@__FILE__)) --fit $root $route`
            completed = open(log, "w") do io
                process = run(pipeline(addenv(ignorestatus(cmd), "OPENBLAS_NUM_THREADS"=>"1",
                    "JULIA_NUM_PRECOMPILE_TASKS"=>"2"), stdout=io, stderr=io))
                success(process)
            end
            completed || error("Benchmark route $route failed:\n" * join(last(readlines(log), 32), '\n'))
            report = CSV.read(joinpath(root, "$route-metrics.csv"), DataFrame; stringtype=String)
            text = read(log, String)
            report.peak_rss_bytes = fill(measurement(text, "maximum resident set size"), nrow(report))
            report.peak_footprint_bytes = fill(measurement(text, "peak memory footprint"), nrow(report))
            append!(rows, report; promote=true)
            println("Completed $route, run seconds ", report.run_seconds)
            flush(stdout)
        end
        comparisons, sample = compare(root)
        packed_bytes = sum(isdir(path) ? logical_bytes(path) : filesize(path)
                           for path in readdir(panel; join=true) if startswith(basename(path), "packed."))
        resources = DataFrame([(; dense_genotype_bytes=PEOPLE*MARKERS*sizeof(Float32),
                                  genotype_csv_bytes=filesize(joinpath(panel, "genotypes.csv")),
                                  packed_bytes,
                                  shared_cache_bytes=filesize(joinpath(root, "shared-fast-gram.bin")),
                                  scratch_artifact_bytes=logical_bytes(root))])
        CSV.write(joinpath(out, "measurements.csv"), rows)
        CSV.write(joinpath(out, "comparisons.csv"), comparisons)
        CSV.write(joinpath(out, "joined_sample.csv"), sample)
        CSV.write(joinpath(out, "artifacts.csv"), resources)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 3 && ARGS[1] == "--fit"
        if occursin("metal", ARGS[3])
            using Metal
        end
        child(ARGS[2], ARGS[3])
    else
        length(ARGS) <= 1 || error("Usage: reproduce.jl [report-directory]")
        main(isempty(ARGS) ? (@__DIR__) : abspath(only(ARGS)))
    end
end
