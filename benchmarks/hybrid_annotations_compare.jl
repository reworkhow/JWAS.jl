# Compare the production outputs from hybrid_annotations.jl by trait and SNP.
using CSV, DataFrames, Statistics

const KEYS = [:Trait, :Marker_ID]
const FEATURES = [:Annotation, :Step]
const CLASSES = [:Class1_Frequency, :Class2_Frequency, :Class3_Frequency, :Class4_Frequency]

function marker_key(id)
    raw = strip(c -> isspace(c) || c in ('"', '\''), string(id))
    return parse(Int, replace(raw, r"^snp_?"i => "", r"\.0+$" => ""))
end

function check_markers(table, traits, p)
    @assert nrow(table) == traits * p && !any(nonunique(table, KEYS))
    @assert Set(table.Trait) == Set("y$t" for t in 1:traits)
    for group in groupby(table, :Trait)
        @assert nrow(group) == p && allunique(group.Marker_ID) && Set(group.Marker_ID) == Set(1:p)
    end
    return table
end

function marker_table(path, traits, p, mode)
    raw = CSV.read(path, DataFrame; types=Dict(:Marker_ID=>String))
    raw.Marker_ID = marker_key.(raw.Marker_ID)
    check_markers(raw, traits, p)
    out = select(raw, KEYS)
    metrics = [:Estimate, :SD, :Model_Frequency]
    hasproperty(raw, :Class1_Frequency) && append!(metrics, CLASSES)
    for metric in metrics
        @assert all(isfinite, raw[!, metric])
        out[!, Symbol(mode, "_", metric)] = raw[!, metric]
    end
    return out
end

function coefficients(path, steps, cols)
    raw = CSV.read(path, DataFrame)
    hasproperty(raw, :Step) || (raw.Step .= "single")
    @assert nrow(raw) == steps * (cols + 1) && !any(nonunique(raw, FEATURES))
    @assert all(isfinite, raw.Estimate) && all(isfinite, raw.SD)
    return raw
end

function compare(root, dir, stem, r, p, cols)
    key = "$(r.method)_$(r.traits)_$(r.design)_$(r.seed)"
    file(which, label) = joinpath(root, which, key * "_" * label * ".csv")
    b = marker_table(file(stem, "markers"), r.traits, p, :baseline)
    c = marker_table(file(dir, "markers"), r.traits, p, :candidate)
    aligned = check_markers(innerjoin(b, c; on=KEYS, validate=(true, true)), r.traits, p)
    CSV.write(joinpath(root, "aligned", "$(dir)_$key.csv"), aligned)
    steps = r.method == "BayesC" ? (r.traits == 1 ? 1 : 3) : (r.traits == 1 ? 3 : 7)
    base_coef = coefficients(file(stem, "coefficients"), steps, cols)
    cand_coef = coefficients(file(dir, "coefficients"), steps, cols)
    matched = innerjoin(base_coef, cand_coef; on=FEATURES, validate=(true, true),
                        renamecols="_baseline"=>"_candidate")
    @assert nrow(matched) == nrow(base_coef) == nrow(cand_coef)
    sample = filter(row -> row.Marker_ID in (1, 10, p), aligned)
    fields = (; markers=p, mode=r.mode, method=r.method, traits=r.traits, design=r.design, seed=r.seed)
    if r.seed == 1711 && r.design == "mixed" && (p >= 1_000_000 || (r.traits == 2 && r.method == "BayesR"))
        println(fields)
        show(stdout, select(sample, KEYS, :baseline_Estimate, :candidate_Estimate,
                            :baseline_Model_Frequency, :candidate_Model_Frequency); allcols=true)
        println()
    end
    stats = NamedTuple[]
    for g in groupby(aligned, :Trait)
        diff = g.candidate_Estimate - g.baseline_Estimate
        pdiff = g.candidate_Model_Frequency - g.baseline_Model_Frequency
        class_max_abs = r.method == "BayesR" ?
            maximum(maximum(abs, g[!, Symbol("candidate_", k)] - g[!, Symbol("baseline_", k)])
                    for k in CLASSES) : missing
        push!(stats, (; fields..., trait=first(g.Trait), effect_max_abs=maximum(abs, diff),
                      effect_rmse=sqrt(mean(abs2, diff)),
                      effect_cor=cor(g.baseline_Estimate, g.candidate_Estimate),
                      sd_max_abs=maximum(abs, g.candidate_SD - g.baseline_SD),
                      pip_max_abs=maximum(abs, pdiff), pip_mae=mean(abs, pdiff), class_max_abs,
                      coefficient_max_abs=maximum(abs, matched.Estimate_baseline - matched.Estimate_candidate),
                      coefficient_sd_max_abs=maximum(abs, matched.SD_baseline - matched.SD_candidate)))
    end
    return stats
end

function compare_runs(root, dest)
    mkpath(dest)
    mkpath(joinpath(root, "aligned"))
    runs = DataFrame[]
    comparisons = NamedTuple[]
    for (prefix, p, cols) in (("", 8192, 48), ("large-", 65536, 120))
        stem = prefix * "original"
        modes = prefix == "" ? ("original", "auto", "shuffle", "dense") : ("original", "auto")
        for mode in modes
            dir = prefix * mode
            table = CSV.read(joinpath(root, dir, "runs.csv"), DataFrame)
            @assert nrow(table) == (prefix == "" ? 36 : 6)
            @assert !any(nonunique(table, [:method, :traits, :seed, :design]))
            @assert all(g -> Set(g.seed) == Set(1711:1713), groupby(table, [:method, :traits, :design]))
            @assert only(unique(table.mode)) == (mode == "original" ? "baseline" : mode)
            push!(runs, insertcols!(table, 1, :markers=>p))
            mode == "original" && continue
            for r in eachrow(table)
                append!(comparisons, compare(root, dir, stem, r, p, cols))
            end
        end
    end
    CSV.write(joinpath(dest, "runs.csv"), vcat(runs...))
    CSV.write(joinpath(dest, "comparisons.csv"), DataFrame(comparisons))
    density = vcat([CSV.read(joinpath(root, m, "density.csv"), DataFrame) for m in ("auto", "dense")]...)
    @assert nrow(density) == 30 && !any(nonunique(density, [:mode, :density, :seed]))
    CSV.write(joinpath(dest, "density.csv"), density)
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare_runs(ARGS...)
end
