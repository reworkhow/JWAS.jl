# The original pilot and the production cache check use different JWAS revisions.
# See the corresponding benchmark reports for the commands.
using JWAS, LinearAlgebra, Random, DataFrames, CSV, Statistics, DelimitedFiles, Mmap

const MODE = Symbol(ARGS[1])
const DIR = abspath(ARGS[2])
const N, P, WIDTH = 16_384, 1027, 32
const SEEDS = (42611, 59203)
const STEPS, BURN = 192, 32
const PREFIX = joinpath(DIR, "panel")
const IDS = ["snp$j" for j in 1:P]
const SWEEP = Ref(0)
const CACHE = Ref(:warm)
const SCRATCH_PAYLOAD = MODE == :prepare ? "" : tempname(DIR; cleanup=true)
const WORK = Ref{Any}(nothing)
const SWEEP_NS = Ref(UInt64(0))
const SETUP_NS = Ref(UInt64(0))
const PROFILE = NamedTuple[]
BLAS.set_num_threads(3)

function prepare()
    mkpath(DIR)
    rng = MersenneTwister(732)
    calls = zeros(UInt8, P)
    data = DataFrame(ID=["a$i" for i in 1:N], y=zeros(N), z=zeros(N))
    open(joinpath(DIR, "calls.csv"), "w") do io
        println(io, "ID,", join(IDS, ','))
        for i in 1:N
            for j in 1:P
                p = 0.15 + 0.03 * (j % 12)
                calls[j] = (rand(rng) < p) + (rand(rng) < p)
            end
            data.y[i] = 0.35 * calls[5] - 0.25 * calls[21] + randn(rng)
            data.z[i] = 0.22 * calls[5] + 0.3 * calls[17] + randn(rng)
            print(io, data.ID[i], ',')
            join(io, calls, ',')
            println(io)
        end
    end
    CSV.write(joinpath(DIR, "data.csv"), data)
    prepare_streaming_genotypes(joinpath(DIR, "calls.csv"); output_prefix=PREFIX, quality_control=false)
end

# Use a separate uncached copy so that opening and validating the normal packed
# files cannot pre-warm the payload used by the bypass experiment.
function uncache(io)
    Sys.isapple() || error("The cache comparison requires macOS.")
    # F_GLOBAL_NOCACHE applies to this scratch file only. fcntl is variadic on Apple Silicon.
    rc = ccall(:fcntl, Cint, (Cint, Cint, Cint...), fd(io), 55, 1)
    Base.systemerror("F_GLOBAL_NOCACHE", rc != 0)
end

function disk_read_bytes()
    # macOS RUSAGE_INFO_V2. Two UInt64s for the UUID, then 16 fields before reads.
    info = zeros(UInt64, 20)
    rc = ccall(:proc_pid_rusage, Cint, (Cint, Cint, Ptr{UInt64}), getpid(), 2, info)
    Base.systemerror("proc_pid_rusage", rc != 0)
    return Int(info[19])
end

function setup(backend)
    if CACHE[] == :bypass
        close(backend.io)
        backend.io = open(SCRATCH_PAYLOAD)
        uncache(backend.io)
    end
    if MODE == :gram
        return JWAS.make_cpu_fast_block_workspace(backend, collect(1:WIDTH:P), nothing)
    elseif MODE == :tile
        return (; backend, packed=zeros(UInt8, backend.stride_bytes * WIDTH), tile=zeros(Float32, N, WIDTH))
    end
    return nothing
end

# Intercept the first sweep to select the scratch reader for the macOS
# disk test. Both production cases invoke their revision's own sampler.
const OrdinaryWorkspace = isdefined(JWAS, :CPUPackedOrdinaryWorkspace) ? JWAS.CPUPackedOrdinaryWorkspace : Nothing
function JWAS.packed_mt_bayesc_sweep!(w::OrdinaryWorkspace, geno::JWAS.Genotypes, residuals, vare)
    if SWEEP[] == 0
        start = time_ns()
        WORK[] = setup(geno.stream_backend)
        SETUP_NS[] = time_ns() - start
    end
    SWEEP[] += 1
    start = time_ns()
    if MODE == :profile && 11 <= SWEEP[] <= 18
        profile_sweep!(geno, residuals, vare)
    elseif MODE in (:single, :profile, :optimized)
        invoke(JWAS.packed_mt_bayesc_sweep!, Tuple{OrdinaryWorkspace,Any,Any,Any}, w, geno, residuals, vare)
    else
        tiled!(WORK[], geno, residuals, vare)
    end
    SWEEP_NS[] += time_ns() - start
    return nothing
end

# Sample the operations separately on a different run. Instrumenting each
# marker would distort the end-to-end measurements, especially for short dots.
function profile_sweep!(geno, residuals, vare)
    T = eltype(first(residuals))
    state = JWAS.packed_mt_bayesc_state(geno, vare, T)
    x, proj = zeros(T, N), zeros(T, 1, 2)
    seconds, allocated = zeros(4), zeros(Int, 4)
    for j in 1:P
        decode = @timed JWAS.decode_marker!(x, geno.stream_backend, j)
        dots = @timed for t in 1:2
            proj[1,t] = dot(x, residuals[t])
        end
        draw = @timed JWAS.packed_mt_bayesc_draw_marker!(state, proj, 1, j)
        update = @timed for t in 1:2
            d = draw.value[t]
            iszero(d) || axpy!(d, x, residuals[t])
        end
        for (k, record) in enumerate((decode, dots, draw, update))
            seconds[k] += record.time
            allocated[k] += record.bytes
        end
    end
    for (k, stage) in enumerate((:decode, :dots, :draw, :residual))
        SWEEP[] > 11 && push!(PROFILE, (; cache=CACHE[], sweep=SWEEP[], stage,
                                         seconds=seconds[k], allocated=allocated[k]))
    end
end

function tiled!(w, geno, residuals, vare)
    T = eltype(first(residuals))
    state = JWAS.packed_mt_bayesc_state(geno, vare, T)
    proj = Matrix{T}(undef, WIDTH, 2)
    changes = Matrix{Float32}(undef, WIDTH, 2)
    seekstart(w.backend.io)
    offset = 0
    for first_marker in 1:WIDTH:P
        n = min(WIDTH, P - first_marker + 1)
        tile = JWAS.decode_cpu_fast_block!(w, first_marker, n)
        if MODE == :tile
            for row in 1:n
                x = view(tile, :, row)
                for t in 1:2
                    proj[row, t] = dot(x, residuals[t])
                end
                update = JWAS.packed_mt_bayesc_draw_marker!(state, proj, row, first_marker + row - 1)
                for t in 1:2
                    iszero(update[t]) || axpy!(update[t], x, residuals[t])
                end
            end
        else
            projection = view(proj, 1:n, :)
            delta = view(changes, 1:n, :)
            gram = reshape(view(w.grams, offset+1:offset+n^2), n, n)
            for t in 1:2
                mul!(view(projection, :, t), transpose(tile), residuals[t])
            end
            # One ordered visit per SNP. Fast blocks repeat the visits.
            JWAS.packed_mt_bayesc_block!(state, projection, delta, gram, first_marker, 1)
            for t in 1:2
                d = view(delta, :, t)
                all(iszero, d) || JWAS.bayesc_block_residual!(residuals[t], tile, d)
            end
            offset += n^2
        end
    end
end

# Initial positive sequence, capped at the number of draws. Diagnostic for R[1,1] only.
function effective_size(x)
    centered = x .- mean(x)
    n = length(x)
    ac(k) = dot(view(centered, 1:n-k), view(centered, 1+k:n)) / sum(abs2, centered)
    tau = -1.0
    for k in 0:2:n-2
        pair = ac(k) + ac(k+1)
        pair > 0 || break
        tau += 2pair
    end
    return n / max(1.0, tau)
end

function fit(seed, cache; warmup=false)
    data = CSV.read(joinpath(DIR, "data.csv"), DataFrame)
    pi = Dict([0.,0.]=>0.98, [1.,0.]=>0.0075, [0.,1.]=>0.0075, [1.,1.]=>0.005)
    global tile_geno = get_genotypes(PREFIX, [0.04 0.01; 0.01 0.04]; storage=:stream,
        method="BayesC", Pi=pi, estimatePi=false, G_is_marker_variance=true,
        multi_trait_sampler=:I, estimate_variance=false)
    model = build_model("y = intercept + tile_geno; z = intercept + tile_geno", [1.0 0.1; 0.1 1.0])
    try
        @assert tile_geno.markerID == IDS && tile_geno.nObs == N
        if cache == :bypass && warmup
            open(SCRATCH_PAYLOAD, "w") do out
                write(out, read(tile_geno.stream_backend.data_path))
                flush(out)
                Base.systemerror("fsync", ccall(:fsync, Cint, (Cint,), fd(out)) != 0)
            end
        end
        if cache == :bypass
            # A no-cache descriptor can still hit pages cached during the copy.
            # Drop only those of our private payload before starting the timer.
            open(SCRATCH_PAYLOAD) do io
                uncache(io)
                Mmap.sync!(Mmap.mmap(io), 0x10 | 0x02) # Darwin MS_SYNC | MS_INVALIDATE
            end
        end
        folder = tempname(DIR)
        SWEEP[] = SWEEP_NS[] = 0
        WORK[] = nothing
        CACHE[] = cache
        steps, burn = warmup ? (6, 2) : MODE == :profile ? (18, 2) : (STEPS, BURN)
        GC.gc()
        io_before = disk_read_bytes()
        run = @timed runMCMC(model, data; chain_length=steps, burnin=burn, seed,
            output_samples_frequency=1, fast_blocks=false, packed_compute=:cpu, outputEBV=false,
            output_heritability=false, output_marker_effect_samples=false, printout_model_info=false,
            output_folder=folder)
        reads = disk_read_bytes() - io_before
        @assert SWEEP[] == steps
        samples = readdlm(joinpath(folder, "MCMC_samples_residual_variance.txt"), ',', Float64; skipstart=1)[:, 1]
        @assert length(samples) == steps - burn && std(samples) > 0
        eff = effective_size(samples)
        if !warmup
            logical = steps * cld(N, 4) * P
            @assert (cache == :warm ? reads < logical / 20 : reads >= logical * 0.85) (cache, reads, logical)
            MODE == :profile || CSV.write(joinpath(DIR, "$(MODE)_$(cache)_$seed.csv"),
                                          run.value["marker effects tile_geno"])
            if MODE in (:single, :optimized)
                cp(joinpath(folder, "MCMC_samples_residual_variance.txt"),
                   joinpath(DIR, "$(MODE)_$(cache)_$(seed)_residuals.txt"))
            end
        end
        return (; method=MODE, cache, seed, steps, burn, reads, seconds=run.time,
                sweep_seconds=SWEEP_NS[]/1e9, setup_seconds=SETUP_NS[]/1e9,
                allocated=run.bytes, peak_rss=Sys.maxrss(), ess=eff,
                ess_per_hour=3600eff/run.time, mcse=std(samples)/sqrt(eff))
    finally
        close(model)
        close(tile_geno)
        WORK[] = nothing
    end
end

function measure()
    rows = NamedTuple[]
    for cache in (:warm, :bypass)
        fit(10, cache; warmup=true)
        for seed in SEEDS
            empty!(PROFILE)
            result = fit(seed, cache)
            @show result
            flush(stdout)
            if MODE == :profile
                append!(rows, [merge((; seed), row) for row in PROFILE])
            else
                push!(rows, result)
            end
        end
    end
    CSV.write(joinpath(DIR, "$(MODE)_times.csv"), DataFrame(rows))
end

# Check the projection after a single ordered pass using immediate residuals as
# an independent reference for the cross-product updates, including a short tile.
function check_tiles()
    rng = MersenneTwister(801)
    for width in (3, WIDTH), seed in SEEDS
        x = rand(rng, Float32[-1, 0, 1], 73, width)
        gram = x'x
        original = randn(rng, Float32, 73, 2)
        pi = Dict([i, j]=>0.25 for i in 0:1 for j in 0:1)
        geno = (; ntraits=2, method="BayesC", annotations=false, multi_trait_sampler=:I, π=pi,
            G=(val=Float32[0.4 0.05; 0.05 0.3],), mpRinvm=diag(gram),
            α=[zeros(Float32, width) for _ in 1:2], β=[zeros(Float32, width) for _ in 1:2],
            δ=[ones(Float32, width) for _ in 1:2])
        R = Float32[1.0 0.1; 0.1 1.0]
        reference = JWAS.packed_mt_bayesc_state(deepcopy(geno), R)
        residual = copy(original)
        Random.seed!(seed)
        for j in 1:width
            column = view(x, :, j)
            projection = column' * residual
            d = JWAS.packed_mt_bayesc_draw_marker!(reference, projection, 1, j)
            for trait in 1:2
                axpy!(d[trait], column, view(residual, :, trait))
            end
        end
        Random.seed!(seed)
        state = JWAS.packed_mt_bayesc_state(geno, R)
        projection = x'original
        delta = similar(projection)
        JWAS.packed_mt_bayesc_block!(state, projection, delta, gram, 1, 1)
        for trait in 1:2
            JWAS.bayesc_block_residual!(view(original, :, trait), x, view(delta, :, trait))
        end
        @assert isapprox(original, residual; atol=3e-5, rtol=3e-5)
        @assert isapprox(projection, x'residual; atol=3e-5, rtol=3e-5)
    end
    println("Checked projections and residuals for both widths and seeds.")
end

function canonical(id)
    name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
    occursin(r"^[+-]?\d+(?:\.0+)?$", name) ? string(parse(Int, first(split(name, '.')))) : name
end

function compare(; production=false)
    out = joinpath(DIR, "report")
    mkpath(out)
    methods = production ? (:single, :optimized) : (:single, :tile, :gram)
    rows, samples = NamedTuple[], DataFrame[]
    function load_table(method, cache, seed, trait)
        table = CSV.read(joinpath(DIR, "$(method)_$(cache)_$seed.csv"), DataFrame)
        @assert nrow(table) == 2P && Set(table.Trait) == Set(["y", "z"])
        keep = table[table.Trait .== trait, [:Marker_ID, :Estimate, :SD, :Model_Frequency]]
        keep.Marker_ID = canonical.(keep.Marker_ID)
        @assert nrow(keep) == P && allunique(keep.Marker_ID) && Set(keep.Marker_ID) == Set(IDS)
        return keep
    end
    if production
        for cache in (:warm, :bypass), seed in SEEDS, method in methods
            @assert read(joinpath(DIR, "single_warm_$(seed)_residuals.txt")) ==
                    read(joinpath(DIR, "$(method)_$(cache)_$(seed)_residuals.txt"))
        end
    end
    for cache in (:warm, :bypass), seed in SEEDS, trait in ("y", "z"), method in methods
        a = load_table(:single, :warm, seed, trait)
        b = load_table(method, cache, seed, trait)
        joined = innerjoin(a, b; on=:Marker_ID, validate=(true, true), renamecols="_reference"=>"_tested")
        @assert nrow(joined) == P && allunique(joined.Marker_ID) && Set(joined.Marker_ID) == Set(IDS)
        sample = joined[in.(joined.Marker_ID, Ref(("snp5", "snp21", "snp2", "snp1027"))), :]
        @assert nrow(sample) == 4
        push!(samples, hcat(DataFrame(method=fill(method, 4), cache=fill(cache, 4),
            seed=fill(seed, 4), trait=fill(trait, 4)), sample))
        for metric in (:Estimate, :SD, :Model_Frequency)
            l = joined[!, string(metric, "_reference")]
            r = joined[!, string(metric, "_tested")]
            @assert all(isfinite, l) && all(isfinite, r)
            method == :gram || @assert isequal(l, r)
            push!(rows, (; method, cache, seed, trait, metric, n=nrow(joined), corr=cor(l, r),
                max_abs=maximum(abs.(l .- r)), rms=sqrt(mean(abs2, l .- r))))
        end
    end
    runs = vcat([CSV.read(joinpath(DIR, "$(m)_times.csv"), DataFrame) for m in methods]...)
    @assert nrow(runs) == length(methods) * length(SEEDS) * 2
    CSV.write(joinpath(out, "measurements.csv"), runs)
    if !production
        profile = CSV.read(joinpath(DIR, "profile_times.csv"), DataFrame)
        @assert nrow(profile) == length(SEEDS) * 2 * 7 * 4
        CSV.write(joinpath(out, "profile.csv"), combine(groupby(profile, [:cache, :stage]),
            :seconds => median => :median_seconds, :allocated => median => :median_bytes))
    end
    CSV.write(joinpath(out, "comparisons.csv"), DataFrame(rows))
    CSV.write(joinpath(out, "joined_sample.csv"), vcat(samples...))
end

if MODE == :prepare
    prepare()
elseif MODE == :optimized
    OrdinaryWorkspace === Nothing && error("Use the updated JWAS project for optimized.")
    measure()
elseif MODE in (:single, :tile, :gram, :profile)
    OrdinaryWorkspace === Nothing ||
        error("Use the JWAS project at 18ac94e6 for this historical pilot. See benchmarks/reports/2026-12-13-packed-cpu-ordered-tiles/README.md.")
    measure()
elseif MODE == :compare_production
    compare(; production=true)
elseif MODE in (:compare, :check)
    check_tiles()
    MODE == :compare && compare()
else
    error("Select prepare, single, tile, gram, profile, check, compare, optimized or compare_production.")
end
