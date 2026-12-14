# Compare paired runs of fit.jl. The integrated marker table and trace may have
# different orderings, so each is keyed independently before checking values.
using CSV, DataFrames, JWAS

const METHODS = ("BayesA", "BayesB", "BayesC", "BayesR", "BayesL", "RR-BLUP", "MT-I", "MT-II")
const SEEDS = (42611, 59203)
const PASSES = 5:16

function marker_id(id)
    raw = strip(c -> isspace(c) || c in ('"', '\''), string(id))
    m = match(r"^(?:snp-)?\+?(\d+)(?:\.0+)?$", raw)
    isnothing(m) && error("Invalid simulated marker ID $id")
    return "snp-$(parse(Int, only(m.captures)))"
end

function verify_keys(table, expected)
    @assert nrow(table) == length(expected) && allunique(table.Marker_ID)
    @assert Set(table.Marker_ID) == expected
    return table
end

function read_fit(folder, model, traits, expected)
    metrics = [:Estimate, :SD, :Model_Frequency]
    if model == "BayesR"
        append!(metrics, [Symbol("Class$(i)_Frequency") for i in 1:4])
        push!(metrics, :MediumLarge_Frequency)
    end
    # The runner exports both the returned table and the standard summary.
    returned, saved = map(("markers.csv", "marker_effects_bench_snps.txt")) do name
        summary = CSV.read(joinpath(folder, name), DataFrame;
                           types=Dict(:Trait=>String, :Marker_ID=>String), strict=true)
        @assert nrow(summary) == length(expected) * length(traits) && Set(summary.Trait) == Set(traits)
        @assert Set(propertynames(summary)) == Set([:Trait, :Marker_ID, metrics...])
        summary.Marker_ID = marker_id.(summary.Marker_ID)
        summary
    end
    return (; folder, returned, saved, metrics)
end

function read_trait(fit, trait, expected)
    returned, saved = map((fit.returned, fit.saved)) do table
        verify_keys(table[table.Trait .== trait, [:Marker_ID, fit.metrics...]], expected)
    end
    joined = innerjoin(returned, saved; on=:Marker_ID, validate=(true, true), renamecols=""=>"_saved")
    verify_keys(joined, expected)
    for field in fit.metrics
        check_exact(joined[!, field], joined[!, "$(field)_saved"], "$(fit.folder) $trait $field")
    end
    path = joinpath(fit.folder, "MCMC_samples_marker_effects_bench_snps_$trait.jwas")
    meta = marker_trace_info(path)
    @assert meta.genotype == "bench_snps" && meta.trait == trait && meta.precision == Float32
    @assert meta.nmarkers == length(expected) && meta.iterations == PASSES
    columns = verify_keys(DataFrame(Marker_ID=marker_id.(meta.marker_ids), column=1:meta.nmarkers), expected)
    keyed = innerjoin(returned, columns; on=:Marker_ID, validate=(true, true))
    draws = read_marker_effects(path)
    @assert size(draws) == (length(PASSES), length(expected))
    return verify_keys(keyed, expected), draws
end

function check_exact(x, y, label)
    @assert size(x) == size(y)
    for i in eachindex(x, y)
        (isfinite(x[i]) && isequal(x[i], y[i])) ||
            error("$label differs at aligned index $i: $(x[i]) vs $(y[i])")
    end
end

# BayesA/B write one variance per SNP without a text header. They use the
# genotype term's marker order, recorded in the corresponding binary trace.
function check_snp_variances(a, b, paired, n)
    filename = "MCMC_samples_marker_effects_variances_bench_snps.txt"
    left, right = joinpath(a.folder, filename), joinpath(b.folder, filename)
    @assert countlines(left) == countlines(right) == length(PASSES)
    left_columns, right_columns = paired.column_original, paired.column_optimized
    for (i, (x, y)) in enumerate(zip(eachline(left), eachline(right)))
        l, r = split(x, ','), split(y, ',')
        @assert length(l) == length(r) == n
        for row in 1:n
            isequal(l[left_columns[row]], r[right_columns[row]]) ||
                error("SNP variance differs for $(paired.Marker_ID[row]) at iteration $(PASSES[i])")
        end
    end
end

function check_other_outputs(a, b, model, traits)
    files = readdir(a.folder)
    @assert files == readdir(b.folder)
    excluded = ["markers.csv", "marker_effects_bench_snps.txt"]
    append!(excluded, ["MCMC_samples_marker_effects_bench_snps_$t.jwas" for t in traits])
    if model in ("BayesA", "BayesB")
        push!(excluded, "MCMC_samples_marker_effects_variances_bench_snps.txt")
    end
    @assert issubset(["location_parameters.txt", "residual_variance.txt", "MCMC_metadata.txt",
                      "MCMC_samples_residual_variance.txt", "MCMC_samples_pi_bench_snps.txt",
                      "MCMC_samples_marker_effects_variances_bench_snps.txt"], files)
    if startswith(model, "MT-")
        @assert "annotation_coefficients_bench_snps.txt" in files
    end
    for file in setdiff(files, excluded)
        read(joinpath(a.folder, file)) == read(joinpath(b.folder, file)) ||
            error("$file differs for $(basename(a.folder))")
    end
    @assert countlines(joinpath(a.folder, "MCMC_samples_residual_variance.txt")) == length(PASSES) + 1
end

function timings(root, revision, model)
    runs = CSV.read(joinpath(root, revision, "$model.csv"), DataFrame; types=Dict(:next_draw=>String))
    @assert nrow(runs) == length(SEEDS) && Set(runs.seed) == Set(SEEDS)
    @assert all(==(revision), runs.revision) && all(==(model), runs.method)
    @assert all(==(last(PASSES)), runs.steps) && all(==(first(PASSES)-1), runs.burn)
    runs.validation_bytes = [filesize(joinpath(root, revision, "$model-$seed", "markers.csv"))
                             for seed in runs.seed]
    runs.jwas_output_bytes = runs.output_bytes .- runs.validation_bytes
    @assert all(>(0), runs.jwas_output_bytes) && all(>(0), runs.fit_seconds)
    return runs
end

function compare(root; n=50_000)
    report = mkpath(joinpath(root, "report"))
    aligned = mkpath(joinpath(root, "aligned"))
    expected = Set("snp-$j" for j in 1:n)
    rows, samples, measurements = NamedTuple[], DataFrame[], DataFrame[]
    for model in METHODS
        original = timings(root, "original", model)
        optimized = timings(root, "optimized", model)
        append!(measurements, (original, optimized))
        traits = startswith(model, "MT-") ? ["y1", "y2"] : ["y1"]
        for seed in SEEDS
            case = "$model-$seed"
            before = only(original.next_draw[original.seed .== seed])
            after = only(optimized.next_draw[optimized.seed .== seed])
            @assert parse(UInt64, before) == parse(UInt64, after) case
            a, b = [read_fit(joinpath(root, rev, case), model, traits, expected)
                    for rev in ("original", "optimized")]
            for trait in traits
                left, x = read_trait(a, trait, expected)
                right, y = read_trait(b, trait, expected)
                paired = innerjoin(left, right; on=:Marker_ID, validate=(true, true),
                                   renamecols="_original"=>"_optimized")
                verify_keys(paired, expected)
                for field in a.metrics
                    check_exact(paired[!, "$(field)_original"], paired[!, "$(field)_optimized"],
                                "$case $trait $field")
                end
                u = x[:, paired.column_original]
                v = y[:, paired.column_optimized]
                check_exact(u, v, "$case $trait marker draws")
                model in ("BayesA", "BayesB") && check_snp_variances(a, b, paired, n)
                paired.final_draw_original = u[end, :]
                paired.final_draw_optimized = v[end, :]
                select!(paired, Not([:column_original, :column_optimized]))
                insertcols!(paired, 1, :method=>model, :seed=>seed, :Trait=>trait)
                CSV.write(joinpath(aligned, "$case-$trait.csv"), paired)
                selected = Set(["snp-1", "snp-2", "snp-$(cld(n,2))", "snp-$n"])
                push!(samples, verify_keys(paired[in.(paired.Marker_ID, Ref(selected)), :], selected))
                push!(rows, (; method=model, seed, trait, markers=nrow(paired), draws=length(PASSES),
                              summary_values=n*length(a.metrics), effect_values=length(u),
                              snp_variance_values=model in ("BayesA", "BayesB") ? length(u) : 0,
                              exact_summaries=true, exact_draws=true, exact_next_rng=true))
            end
            check_other_outputs(a, b, model, traits)
            println("Exact agreement for $case")
        end
    end
    CSV.write(joinpath(report, "comparisons.csv"), DataFrame(rows))
    CSV.write(joinpath(report, "joined_sample.csv"), vcat(samples...; cols=:union))
    CSV.write(joinpath(report, "measurements.csv"), vcat(measurements...))
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare(abspath(only(ARGS)))
end
