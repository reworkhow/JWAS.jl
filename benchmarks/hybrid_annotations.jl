# Usage and controls in reports/2026-12-21-hybrid-annotations/README.md
using JWAS, CSV, DataFrames, LinearAlgebra, Random

const LARGE = get(ARGS, 3, "main") == "large"
const N, P, A = LARGE ? (128, 65536, 120) : (128, 8192, 48)
const SEEDS = (1711, 1712, 1713)
const CASES = [("BayesC", 1), ("BayesR", 1), ("BayesC", 2), ("BayesR", 2)]

function panel(p, design, columns=A)
    rng = MersenneTwister(171)
    calls = Float64.(rand(rng, Bool, N, p) + rand(rng, Bool, N, p))
    y = calls[:, 1:12] * (0.15 .* randn(rng, 12, 2)) + randn(rng, N, 2)
    data = DataFrame(ID=string.(1:N), y1=y[:, 1], y2=y[:, 2])
    annotations = zeros(p, columns)
    for j in 1:columns
        # The supplemental check gives every column the same numeric density.
        kind = design isa Real ? 0 : design == :binary ? 1 : design == :dense ? 6 : mod1(j, 6)
        density = kind == 0 ? design : (0.05, 0.05, 0.10, 0.25, 0.30, 1.0)[kind]
        n = round(Int, p * density)
        rows = randperm(rng, p)[1:n]
        annotations[rows, j] .= kind == 1 ? 1.0 : randn(rng, n)
    end
    return (; calls, data, annotations)
end

# Darwin PROC_PIDTASKINFO returns a struct with resident size in the second UInt64.
function rss(buf)
    bytes = ccall(:proc_pidinfo, Cint, (Cint, Cint, UInt64, Ptr{UInt64}, Cint),
                  getpid(), 4, 0, buf, sizeof(buf))
    bytes >= 16 || error("Unable to sample RSS")
    return Int(buf[2])
end

function monitor(f)
    buf = zeros(UInt64, 32)
    ready = Threads.Atomic{Bool}(false)
    done = Threads.Atomic{Bool}(false)
    task = Threads.@spawn :default begin
        peak = 0
        ready[] = true
        while !done[]
            peak = max(peak, rss(buf))
            ccall(:usleep, Cint, (Cuint,), 5000)
            GC.safepoint()
        end
        peak
    end
    while !ready[]
        yield()
    end
    local result
    try
        result = @timed f()
    finally
        done[] = true
    end
    return result, max(fetch(task), rss(buf))
end

function fit(mode, method, traits, panel, seed, folder, warmup; passes=64)
    options = mode == :baseline || mode == :auto ? (;) :
              mode == :shuffle ? (; shuffle_annotations=true) : (; annotation_storage=:dense)
    multi = traits == 2
    Pi = method == "BayesR" ? 0.0 : multi ?
        Dict([0.,0.]=>0.90, [1.,0.]=>0.03, [0.,1.]=>0.03, [1.,1.]=>0.04) : 0.94
    G = multi ? [0.2 0.025; 0.025 0.2] : 0.2
    R = multi ? [1.0 0.15; 0.15 1.0] : 1.0
    formula = multi ? "y1 = intercept + geno\ny2 = intercept + geno" : "y1 = intercept + geno"
    data = copy(panel.data)
    chain_length, burnin = warmup ? (4, 0) : (passes, passes ÷ 4)
    global geno = nothing
    GC.gc()
    timed, peak = monitor() do
        setup = @timed begin
            global geno = get_genotypes(panel.calls, G; method, Pi, annotations=panel.annotations,
                quality_control=false, copy_genotypes=true, double_precision=true, options...)
            build_model(formula, R)
        end
        model = setup.value
        fit_time = @timed runMCMC(model, data; seed, chain_length, burnin, output_samples_frequency=4,
            output_folder=folder, output_marker_effect_samples=false, outputEBV=false,
            output_heritability=false, printout_model_info=false)
        return (; model, setup_seconds=setup.time, mcmc_seconds=fit_time.time, output=fit_time.value)
    end
    (; model, setup_seconds, mcmc_seconds, output) = timed.value
    ann = only(model.M).annotations
    @assert only(output["MCMC metadata"].retained_draws) == (chain_length-burnin) ÷ 4
    @assert size(ann.design_matrix) == (size(panel.annotations, 1), size(panel.annotations, 2)+1)
    lhs_bytes = hasproperty(ann, :lhs) && ann.lhs isa AbstractMatrix ? Base.summarysize(ann.lhs) : 0
    stats = (; setup_seconds, mcmc_seconds, total_seconds=timed.time, allocated_bytes=timed.bytes,
             sampled_rss=peak, design_bytes=Base.summarysize(ann.design_matrix), lhs_bytes)
    return stats, output
end

function main(mode, dir)
    @assert mode in (:baseline, :auto, :shuffle, :dense)
    @assert Sys.isapple() && Threads.threadpool() == :interactive && Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    mkpath(dir)
    println("Julia $VERSION, $(Sys.CPU_NAME), $(pathof(JWAS)), $mode")
    small = panel(1024, :mixed)
    times = NamedTuple[]
    function run(method, traits, design, data, seed; warmup=false)
        folder = tempname(dir)
        stats, output = fit(mode, method, traits, data, seed, folder, warmup)
        if !warmup
            key = "$(method)_$(traits)_$(design)_$seed"
            CSV.write(joinpath(dir, key * "_markers.csv"), output["marker effects geno"])
            CSV.write(joinpath(dir, key * "_coefficients.csv"), output["annotation coefficients geno"])
            row = (; mode, method, traits, design, seed, stats...)
            push!(times, row)
            @show row
        end
        flush(stdout)
    end
    cases = LARGE ? [("BayesC", 1), ("BayesR", 2)] : CASES
    for (method, traits) in cases
        run(method, traits, :mixed, small, 1; warmup=true)
    end
    for design in (LARGE ? (:mixed,) : (:binary, :mixed, :dense))
        data = panel(P, design)
        for (method, traits) in cases, seed in SEEDS
            run(method, traits, design, data, seed)
        end
    end
    peak_rss = Int(Sys.maxrss())
    CSV.write(joinpath(dir, "runs.csv"), insertcols!(DataFrame(times), :process_peak_rss => peak_rss))
    @show peak_rss
    if !LARGE && mode in (:auto, :dense)
        # Keep the larger density check out of the process memory comparison above.
        sensitivity = NamedTuple[]
        for density in (0.05, 0.10, 0.25, 0.30, 0.50)
            data = panel(32768, density, 96)
            for seed in SEEDS
                stats, _ = fit(mode, "BayesC", 1, data, seed, tempname(dir), false)
                push!(sensitivity, (; mode, density, seed, stats...))
            end
        end
        CSV.write(joinpath(dir, "density.csv"), DataFrame(sensitivity))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(Symbol(ARGS[1]), abspath(ARGS[2]))
end
