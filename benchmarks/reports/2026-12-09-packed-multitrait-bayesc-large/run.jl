using CSV, DataFrames, JWAS, LinearAlgebra, Statistics

const N_INDIVIDUALS, N_MARKERS = 50_000, 50_000
const SEEDS = (42611, 59203)
const TRAITS = ("y1", "y2")
const ROUTES = ("dense", "packed-cpu", "packed-metal",
                "dense-fast", "packed-cpu-fast", "packed-metal-fast")
const FAST_WIDTH, METAL_WIDTH = 32, 256
const BENCHMARK_PROFILE = get(ENV, "JWAS_MT_BENCH_PROFILE", "short")
BENCHMARK_PROFILE in ("short", "long") || error("JWAS_MT_BENCH_PROFILE must be short or long")
const ORDINARY_PASSES, ORDINARY_BURNIN, ORDINARY_FREQUENCY =
    BENCHMARK_PROFILE == "long" ? (192, 48, 4) : (16, 4, 2)
const FAST_PASSES, FAST_BURNIN, FAST_FREQUENCY =
    BENCHMARK_PROFILE == "long" ? (48, 12, 1) : (6, 1, 1)
const BLAS_THREADS = 4
const MODEL_NAME = "large_mt_bench_genotypes"
const GIB = 2^30

is_dense(route) = startswith(route, "dense")
is_metal(route) = occursin("metal", route)
is_fast(route) = endswith(route, "-fast")
rss_limit(route) = (is_dense(route) ? 20 : 10) * GIB

function logical_bytes(path)
    return sum((filesize(joinpath(dir, file)) for (dir, _, files) in walkdir(path)
                for file in files); init=0)
end

function check_headroom(root, route)
    pressure = read(`memory_pressure -Q`, String)
    message = match(r"System-wide memory free percentage: (\d+)%", pressure)
    message === nothing && error("Cannot verify macOS memory headroom")
    free_fraction = parse(Int, message.captures[1]) / 100
    threshold = is_dense(route) ? 0.40 : 0.25
    free_fraction >= threshold || error("Too little host memory headroom for $route")
    total_ram = Sys.total_memory()
    is_dense(route) && total_ram < 48 * GIB && error("Dense reference requires at least 48 GiB system RAM")
    df_fields = split(split(chomp(read(`df -kP $root`, String)), '\n')[end])
    parse(Int, df_fields[4]) * 1024 >= 10 * GIB || error("Less than 10 GiB of free scratch space")
    logical_bytes(root) <= 2 * GIB || error("Benchmark scratch files exceed 2 GiB")
    return free_fraction
end

function check_fit_resources(root, route, pid)
    check_headroom(root, route)
    pid === nothing && return nothing
    rss_kib = tryparse(Int, strip(read(ignorestatus(`/bin/ps -o rss= -p $pid`), String)))
    if rss_kib !== nothing && rss_kib * 1024 > rss_limit(route)
        error("Benchmark $route exceeds its peak RSS limit of $(rss_limit(route) ÷ GIB) GiB")
    end
    return nothing
end

function run_timed_fit(check_resources, command, log)
    mktemp() do pid_file, _
        # The shell records the timed child's PID and replaces itself with Julia.
        timed = `/usr/bin/time -l /bin/sh -c 'echo "$$" > "$1" || exit 1; shift; exec "$@"' timed-fit $pid_file $command`
        isolated = ignorestatus(Cmd(timed; detach=true))
        open(log, "w") do io
            process = run(pipeline(addenv(isolated, "OPENBLAS_NUM_THREADS"=>"4",
                "JULIA_NUM_PRECOMPILE_TASKS"=>"2"), stdout=io, stderr=io); wait=false)
            group = try
                getpid(process)
            catch
                process_running(process) && rethrow()
                return success(process)
            end
            try
                while process_running(process)
                    check_resources(tryparse(Int, strip(read(pid_file, String))))
                    sleep(1)
                end
            catch
                # The timer and its Julia child share an isolated POSIX process group.
                ccall(:kill, Cint, (Cint, Cint), -group, Base.SIGKILL)
                wait(process)
                rethrow()
            end
            return success(process)
        end
    end
end

function import_genotypes(prefix, dense)
    marker_ids = readlines(prefix * ".markerid.txt")
    annotations = hcat(Float64.(isodd.(eachindex(marker_ids))),
                       collect(range(-0.5, 0.5; length=length(marker_ids))))
    G = [0.00020 0.00006; 0.00006 0.00024]
    Pi = Dict([0.0, 0.0] => 0.70, [1.0, 0.0] => 0.10,
              [0.0, 1.0] => 0.10, [1.0, 1.0] => 0.10)
    priors = (; method="BayesC", Pi, annotations, G_is_marker_variance=true, multi_trait_sampler=:I)
    if !dense
        return get_genotypes(prefix, G; storage=:stream, priors...)
    end

    backend = JWAS.load_streaming_backend(prefix)
    try
        expected = Int128(backend.nObs) * backend.nMarkers * sizeof(Float32)
        expected <= min(10_000_000_000, Sys.total_memory() ÷ 5) ||
            error("Dense matrix exceeds the 10 GB allocation bound")
        X = Matrix{Float32}(undef, backend.nObs, backend.nMarkers)
        backend.centered = false
        for (marker, column) in enumerate(eachcol(X))
            JWAS.decode_marker!(column, backend, marker)
        end
        term = get_genotypes(X, G; priors..., quality_control=false, copy_genotypes=false)
        term.genotypes === X || error("Dense genotype import made a second matrix")
        term.obsID, term.markerID = backend.obsID, backend.markerID
        for j in (1, cld(length(marker_ids), 2), length(marker_ids))
            @assert isapprox(sum(x -> abs2(Float64(x)), view(X, :, j)),
                             backend.xpRinvx[j]; rtol=3e-6)
        end
        return term
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function run_fit(root, route, seed; warmup=false)
    dense, metal, fast = is_dense(route), is_metal(route), is_fast(route)
    name = warmup ? "warmup-fit-$route-$seed" : "$route-$seed"
    folder = joinpath(root, name)
    (ispath(folder) || islink(folder)) &&
        error("Fit output already exists at $folder. Move the previous output before retrying or use a fresh scratch directory.")
    panel = joinpath(root, warmup ? "warmup" : "panel")
    phenotype_seconds = @elapsed phenotypes = CSV.read(joinpath(panel, "phenotypes.csv"),
                                                       DataFrame; types=Dict(:ID=>String))
    import_seconds = @elapsed global large_mt_bench_genotypes =
        import_genotypes(joinpath(panel, "packed"), dense)
    term = large_mt_bench_genotypes
    try
        people, markers = term.nObs, term.nMarkers
        warmup || @assert (people, markers) == (N_INDIVIDUALS, N_MARKERS)
        @assert term.obsID == phenotypes.ID
        @assert size(term.genotypes) == (people, dense ? markers : 0)
        resident_genotypes = sizeof(term.genotypes)
        model_seconds = @elapsed model = build_model(
            "y1 = intercept + large_mt_bench_genotypes\ny2 = intercept + large_mt_bench_genotypes",
            [0.75 0.22; 0.22 0.90])
        @assert only(model.M).genotypes === term.genotypes
        passes = warmup ? 2 : fast ? FAST_PASSES : ORDINARY_PASSES
        burnin = warmup ? 1 : fast ? FAST_BURNIN : ORDINARY_BURNIN
        frequency = warmup ? 1 : fast ? FAST_FREQUENCY : ORDINARY_FREQUENCY
        chain_length = fast ? FAST_WIDTH * passes : passes
        cache = !warmup && fast && !dense ? joinpath(root, "shared-fast-gram.bin") : nothing
        cache_status = cache === nothing ? "none" : isfile(cache) ? "reused" : "built"
        println("FIT route=$route seed=$seed warmup=$warmup pass_count=$passes imported_s=$import_seconds")
        flush(stdout)
        result = nothing
        fit_seconds = @elapsed result = runMCMC(model, phenotypes; chain_length, burnin,
            output_samples_frequency=frequency, fast_blocks=fast ? FAST_WIDTH : false,
            packed_compute=metal ? :metal : :cpu, packed_block_size=METAL_WIDTH,
            packed_gram_cache=cache, output_folder=folder, output_marker_effect_samples=false,
            outputEBV=false, output_heritability=false, seed, memory_guard=:error,
            memory_guard_ratio=rss_limit(route)/Sys.total_memory(),
            shared_genotypes=dense, printout_model_info=false, printout_frequency=passes+1)
        @assert model.MCMCinfo.chain_length == passes
        @assert only(model.M).annotations.nsteps == 3
        if dense
            storage = JWAS.genotype_storage_report(only(model.M))
            @assert storage.backing_matrix_count == 1
            @assert storage.backing_matrix_bytes == resident_genotypes
        end
        effects = result["marker effects " * MODEL_NAME]
        @assert nrow(effects) == 2 * markers && all(isfinite, effects.Estimate)
        coefficients = result["annotation coefficients " * MODEL_NAME]
        @assert nrow(coefficients) == 9 && all(isfinite, coefficients.Estimate)
        @assert allunique(zip(coefficients.Step, coefficients.Annotation))
        @assert !any(startswith("MCMC_samples_marker_effects_" * MODEL_NAME), readdir(folder))
        warmup && return nothing
        println("FIT_DONE route=$route seed=$seed fit_seconds=$fit_seconds")
        return (; route, seed, people, markers, passes, burnin, sample_frequency=frequency,
                chain_length, saved_draws=(passes-burnin) ÷ frequency,
                fast_block_width=fast ? FAST_WIDTH : 0,
                ordinary_metal_tile_width=metal && !fast ? METAL_WIDTH : 0,
                phenotype_seconds, import_seconds, model_seconds, fit_seconds,
                resident_genotype_matrix_bytes=resident_genotypes, output_bytes=logical_bytes(folder),
                cache_status, gram_bytes=cache === nothing ? 0 : filesize(cache),
                julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads())
    finally
        dense || JWAS.close_streaming_backend!(term.stream_backend)
        global large_mt_bench_genotypes = nothing
    end
end

function child(root, route, seed)
    BLAS.set_num_threads(BLAS_THREADS)
    Threads.nthreads() == 2 || error("Benchmark child needs two Julia threads")
    route in ROUTES && seed in SEEDS || error("Invalid benchmark route or seed")
    headroom = check_headroom(root, route)
    is_metal(route) && !Metal.functional() && error("Metal requires a functional Apple GPU")
    run_fit(root, route, seed; warmup=true)
    GC.gc(true)
    check_headroom(root, route)
    metrics = run_fit(root, route, seed)
    CSV.write(joinpath(root, "metrics-$route-$seed.csv"),
              DataFrame([merge(metrics, (; prefit_headroom_percent=round(Int, 100 * headroom)))]))
end

marker_id(value) = replace(strip(String(value)), r"^[\"']+|[\"']+$" => "")

function effect_table(folder, expected_keys, which)
    effects = CSV.read(joinpath(folder, "marker_effects_" * MODEL_NAME * ".txt"), DataFrame;
                       types=Dict(:Trait=>String, :Marker_ID=>String))
    effects.Trait = strip.(String.(effects.Trait))
    effects.Marker_ID = marker_id.(effects.Marker_ID)
    keys = collect(zip(effects.Trait, effects.Marker_ID))
    @assert length(keys) == length(expected_keys) && allunique(keys) && Set(keys) == expected_keys
    return select(effects, :Trait, :Marker_ID, :Estimate => Symbol(which, :_effect),
                  :Model_Frequency => Symbol(which, :_inclusion))
end

function compare_annotations(reference, test)
    coefs(folder) = CSV.read(joinpath(folder, "annotation_coefficients_" * MODEL_NAME * ".txt"), DataFrame)
    columns = [:Step, :Annotation]
    left, right = coefs(reference), coefs(test)
    @assert nrow(left) == nrow(right) == 9
    @assert Set(zip(left.Step, left.Annotation)) == Set(zip(right.Step, right.Annotation))
    rows = innerjoin(select(left, columns..., :Estimate=>:dense),
                     select(right, columns..., :Estimate=>:packed); on=columns, validate=(true, true))
    @assert nrow(rows) == 9
    return maximum(abs, rows.dense .- rows.packed)
end

function marker_keys(root)
    marker_ids = marker_id.(readlines(joinpath(root, "panel", "packed.markerid.txt")))
    @assert length(marker_ids) == N_MARKERS && allunique(marker_ids)
    expected_keys = Set((trait, marker) for trait in TRAITS for marker in marker_ids)
    return marker_ids, expected_keys
end

function checked_effect_join(left, right, expected_keys, left_label, right_label)
    joined = innerjoin(effect_table(left, expected_keys, left_label),
                       effect_table(right, expected_keys, right_label);
                       on=[:Trait, :Marker_ID], validate=(true, true))
    keys = collect(zip(joined.Trait, joined.Marker_ID))
    @assert nrow(joined) == length(expected_keys) && allunique(keys) && Set(keys) == expected_keys
    @assert all(isfinite, joined[!, Symbol(left_label, :_effect)])
    @assert all(isfinite, joined[!, Symbol(right_label, :_effect)])
    return joined
end

function compare(root)
    marker_ids, expected_keys = marker_keys(root)
    sample_markers = Set(marker_ids[[1, 2, 10, cld(N_MARKERS, 2), N_MARKERS]])
    summary, sample = NamedTuple[], DataFrame()
    for route in filter(!is_dense, ROUTES), seed in SEEDS
        baseline = is_fast(route) ? "dense-fast" : "dense"
        reference, test = joinpath(root, "$baseline-$seed"), joinpath(root, "$route-$seed")
        joined = checked_effect_join(reference, test, expected_keys, :dense, :packed)
        annotation_difference = compare_annotations(reference, test)
        for trait in TRAITS
            rows = filter(:Trait=>==(trait), joined)
            @assert nrow(rows) == N_MARKERS
            difference = rows.dense_effect .- rows.packed_effect
            push!(summary, (; route, seed, trait, matched_markers=nrow(rows),
                    effect_correlation=cor(rows.dense_effect, rows.packed_effect),
                    inclusion_correlation=cor(rows.dense_inclusion, rows.packed_inclusion),
                    effect_rmse=sqrt(mean(abs2, difference)), effect_max_difference=maximum(abs, difference),
                    annotation_max_difference=annotation_difference))
            chosen = filter(:Marker_ID=>in(sample_markers), rows)
            @assert nrow(chosen) == length(sample_markers)
            chosen.route = fill(route, nrow(chosen))
            chosen.seed = fill(seed, nrow(chosen))
            append!(sample, chosen)
        end
    end
    return DataFrame(summary), sort!(sample, [:route, :seed, :Trait, :Marker_ID])
end

function compare_seeds(root)
    marker_ids, expected_keys = marker_keys(root)
    summary, sample = NamedTuple[], DataFrame()
    for route in ROUTES
        first_seed, second_seed = (joinpath(root, "$route-$seed") for seed in SEEDS)
        joined = checked_effect_join(first_seed, second_seed, expected_keys, :first_seed, :second_seed)
        for trait in TRAITS
            rows = filter(:Trait=>==(trait), joined)
            @assert nrow(rows) == N_MARKERS
            push!(summary, (; route, seed1=SEEDS[1], seed2=SEEDS[2], trait,
                matched_markers=nrow(rows),
                effect_correlation=cor(rows.first_seed_effect, rows.second_seed_effect),
                inclusion_correlation=cor(rows.first_seed_inclusion, rows.second_seed_inclusion)))
        end
        chosen = filter(:Marker_ID=>in(marker_ids[[1, 2, N_MARKERS]]), joined)
        @assert nrow(chosen) == 6
        chosen.route = fill(route, nrow(chosen))
        append!(sample, chosen)
    end
    return DataFrame(summary), sort!(sample, [:route, :Trait, :Marker_ID])
end

function measurement(log, label)
    hit = match(Regex("^\\s*(\\d+)\\s+" * label, "m"), log)
    hit === nothing && error("Missing macOS process measurement: $label")
    return parse(Int, hit.captures[1])
end

function main(root, out)
    Sys.isapple() || error("The Metal benchmark requires an Apple silicon Mac")
    mkpath(out)
    project = dirname(Base.active_project())
    rows = DataFrame()
    for route in ROUTES, seed in SEEDS
        check_headroom(root, route)
        log = joinpath(root, "$route-$seed.log")
        metrics_path = joinpath(root, "metrics-$route-$seed.csv")
        if !isfile(metrics_path)
            println("Starting $route seed=$seed")
            flush(stdout)
            cmd = `$(Base.julia_cmd()) --startup-file=no --threads=2 --project=$project $(abspath(@__FILE__)) --fit $root $route $seed`
            completed = run_timed_fit(cmd, log) do pid
                check_fit_resources(root, route, pid)
            end
            completed || error("Benchmark $route seed $seed failed:\n" * join(last(readlines(log), 32), '\n'))
        end
        report = CSV.read(metrics_path, DataFrame; stringtype=String)
        expected_schedule = is_fast(route) ? (FAST_PASSES, FAST_BURNIN, FAST_FREQUENCY) :
                            (ORDINARY_PASSES, ORDINARY_BURNIN, ORDINARY_FREQUENCY)
        observed_schedule = (only(report.passes), only(report.burnin), only(report.sample_frequency))
        observed_schedule == expected_schedule ||
            error("Scratch data for $route seed $seed use a different chain schedule. Use a fresh scratch directory.")
        text = read(log, String)
        report.peak_rss_bytes = [measurement(text, "maximum resident set size")]
        report.peak_footprint_bytes = [measurement(text, "peak memory footprint")]
        @assert report.peak_rss_bytes[1] <= rss_limit(route)
        process_time = match(r"^\s*([\d.]+)\s+real\s+([\d.]+)\s+user"m, text)
        process_time === nothing && error("Missing whole-process elapsed time")
        report.process_wall_seconds = [parse(Float64, process_time.captures[1])]
        setup_messages = collect(eachmatch(r"workspace setup completed in ([\d.]+) seconds", text))
        report.packed_setup_seconds = [
            isempty(setup_messages) ? missing : parse(Float64, last(setup_messages).captures[1])
        ]
        append!(rows, report; promote=true)
        CSV.write(joinpath(out, "measurements.csv"), rows)
        println("Completed $route seed=$seed fit_s=$(report.fit_seconds[1]) peak_rss=$(report.peak_rss_bytes[1])")
        flush(stdout)
    end
    comparisons, sample = compare(root)
    seed_agreement, seed_sample = compare_seeds(root)
    # Inspect several of the explicit key matches before publishing summaries.
    show(stdout, MIME"text/plain"(), first(sample, 4))
    println()
    show(stdout, MIME"text/plain"(), first(seed_sample, 4))
    println()
    panel = joinpath(root, "panel")
    resources = DataFrame([(; dense_genotype_bytes=N_INDIVIDUALS*N_MARKERS*sizeof(Float32),
        packed_payload_bytes=filesize(joinpath(panel, "packed.jgb2")),
        packed_bytes=sum(filesize, filter(path -> startswith(basename(path), "packed."), readdir(panel; join=true))),
        shared_cache_bytes=filesize(joinpath(root, "shared-fast-gram.bin")),
        scratch_artifact_bytes=logical_bytes(root))])
    CSV.write(joinpath(out, "comparisons.csv"), comparisons)
    CSV.write(joinpath(out, "joined_sample.csv"), sample)
    CSV.write(joinpath(out, "seed_agreement.csv"), seed_agreement)
    CSV.write(joinpath(out, "seed_joined_sample.csv"), seed_sample)
    CSV.write(joinpath(out, "artifacts.csv"), resources)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 4 && ARGS[1] == "--fit"
        is_metal(ARGS[3]) && (@eval using Metal)
        child(ARGS[2], ARGS[3], parse(Int, ARGS[4]))
    else
        length(ARGS) in (1, 2) || error("Usage: run.jl scratch-directory [report-directory]")
        main(abspath(first(ARGS)), length(ARGS) == 1 ? (@__DIR__) : abspath(last(ARGS)))
    end
end
