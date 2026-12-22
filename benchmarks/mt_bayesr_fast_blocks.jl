# julia --project=. --startup-file=no --threads=2 benchmarks/mt_bayesr_fast_blocks.jl <output-directory>
using CSV, DataFrames, JWAS, LinearAlgebra, Random, Statistics
include("bayesc_mixing.jl")

const N, P, WIDTH = 3072, 128, 8
const SEEDS = (1201, 1202, 1203)
const MODES = (:ordinary, :sequential, :independent)
const KEYS = [:Trait, :Marker_ID]
const EXPECTED = Set((t, j) for t in ("y1", "y2"), j in 1:P)

function panel()
    rng = MersenneTwister(172)
    X = zeros(Float64, N, P)
    for i in 1:N, haplotype in 1:2
        allele = false
        for j in 1:P
            # Preserve correlation both within and across block boundaries.
            persistence = (j - 1) % WIDTH == 0 ? 0.25 : 0.65
            if j == 1 || rand(rng) >= persistence
                allele = rand(rng) < 0.35
            end
            X[i, j] += allele
        end
    end
    annotations = hcat(Float64.(rand(rng, P) .< 0.3), randn(rng, P))
    effects = zeros(P, 2)
    effects[[3, 8, 9, 33, 53, 72, 94, 121], :] =
        [0.51 0.28; -0.29 0.0; 0.0 0.34; 0.16 -0.32; 0.23 0.19; -0.4 0.0; 0.0 0.38; 0.18 0.22]
    R = [1.0 0.3; 0.3 1.0]
    Y = X * effects + randn(rng, N, 2) * cholesky(R).U
    pheno = DataFrame(ID=string.(1:N), y1=Y[:, 1], y2=Y[:, 2])
    return (; X, annotations, R, pheno)
end

function fit(data, mode, seed, tmp; warmup=false)
    global panel_geno = get_genotypes(data.X, [0.3 0.07; 0.07 0.3]; method="BayesR",
        annotations=data.annotations, quality_control=false, double_precision=true)
    model = build_model("y1 = intercept + panel_geno\ny2 = intercept + panel_geno", copy(data.R))
    pheno = copy(data.pheno)
    folder = tempname(tmp)
    # Match marker visits during and after burn-in and retain the same number of draws.
    visits = warmup ? 64 : 4096
    passes = mode == :ordinary ? visits : visits ÷ WIDTH
    burnin = passes ÷ 4
    interval = mode == :ordinary ? WIDTH : 1
    fast_blocks = mode == :ordinary ? false : WIDTH
    GC.gc()
    run = @timed runMCMC(model, pheno; seed, chain_length=visits, burnin, fast_blocks,
        independent_blocks=mode == :independent, output_samples_frequency=interval,
        output_marker_effect_samples=false, outputEBV=false, output_heritability=false,
        printout_model_info=false, output_folder=folder)
    output = run.value
    meta = only(eachrow(output["MCMC metadata"]))
    @assert meta.effective_passes == passes && meta.retained_draws == (passes - burnin) ÷ interval
    @assert meta.burnin == burnin && meta.output_samples_frequency == interval
    @assert model.MCMCinfo.fast_blocks == (mode == :ordinary ? false : collect(1:WIDTH:P))
    @assert model.MCMCinfo.independent_blocks == (mode == :independent)
    R = CSV.read(joinpath(folder, "MCMC_samples_residual_variance.txt"), DataFrame)
    @assert nrow(R) == meta.retained_draws && all(isfinite, R.y1_y1) && all(isfinite, R.y2_y2)
    @assert all(isfinite, output["annotation coefficients panel_geno"].Estimate)
    stats = (; mode, seed, visits, passes, burnin, interval, retained=meta.retained_draws,
             seconds=run.time, allocated_bytes=run.bytes)
    return (; stats, R, markers=output["marker effects panel_geno"])
end

function marker_key(id)
    label = strip(replace(string(id), '"' => "", '\'' => ""))
    return parse(Int, replace(label, r"^snp_?"i => "", r"\.0+$" => ""))
end

function check_keys(table)
    @assert nrow(table) == length(EXPECTED) && !any(nonunique(table, KEYS))
    @assert Set(zip(table.Trait, table.Marker_ID)) == EXPECTED
    return table
end

function align(fits, seed)
    tables = map(MODES) do mode
        raw = fits[mode, seed].markers
        table = DataFrame(Trait=String.(raw.Trait), Marker_ID=marker_key.(raw.Marker_ID))
        table[!, Symbol(mode, :_effect)] = Float64.(raw.Estimate)
        table[!, Symbol(mode, :_pip)] = Float64.(raw.Model_Frequency)
        check_keys(table)
    end
    aligned = reduce(tables) do left, right
        check_keys(innerjoin(left, right; on=KEYS, validate=(true, true)))
    end
    @assert all(c -> all(isfinite, c), eachcol(aligned[:, 3:end]))
    aligned.seed .= seed
    return aligned
end

function main(dest)
    BLAS.set_num_threads(1)
    println("Julia $VERSION, $(Sys.CPU_NAME), $(Threads.nthreads()) Julia threads, $(BLAS.get_num_threads()) BLAS threads")
    mkpath(dest)
    data = panel()
    fits = Dict{Tuple{Symbol,Int}, NamedTuple}()
    mktempdir() do tmp
        for mode in MODES
            fit(data, mode, 1, tmp; warmup=true)
        end
        for (i, seed) in enumerate(SEEDS), mode in circshift(collect(MODES), i - 1)
            result = fit(data, mode, seed, tmp)
            fits[mode, seed] = result
            @show result.stats
        end
    end

    aligned = vcat([align(fits, seed) for seed in SEEDS]...)
    sample = filter(row -> row.Marker_ID in (3, 10, 121) && row.seed == first(SEEDS), aligned)
    show(stdout, sample; allcols=true, allrows=true)
    println()
    CSV.write(joinpath(dest, "aligned.csv"), sort(aligned, [:seed, :Trait, :Marker_ID]))
    CSV.write(joinpath(dest, "runs.csv"), DataFrame([fits[m, s].stats for m in MODES for s in SEEDS]))
    for group in groupby(aligned, [:seed, :Trait]), mode in (:sequential, :independent)
        effects = group[!, Symbol(mode, :_effect)]
        pips = group[!, Symbol(mode, :_pip)]
        println((; seed=first(group.seed), trait=first(group.Trait), mode,
                 effect_cor=cor(effects, group.ordinary_effect),
                 effect_rmse=sqrt(mean(abs2, effects - group.ordinary_effect)),
                 pip_mae=mean(abs, pips - group.ordinary_pip)))
    end
    for mode in MODES, name in ("y1_y1", "y2_y2")
        elapsed = sum(fits[mode, seed].stats.seconds for seed in SEEDS)
        samples = hcat([fits[mode, seed].R[!, name] for seed in SEEDS]...)
        diagnostics = BayesCMixing.diagnostics(samples, elapsed)
        println((; mode, name, posterior_mean=mean(samples), ess_per_second=diagnostics.ess / elapsed,
                 rhat=diagnostics.rhat, mcse=diagnostics.mcse))
    end
end

main(abspath(only(ARGS)))
