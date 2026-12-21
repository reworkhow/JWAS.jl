# Shared by the regression test and the reproducible mixing benchmark.
# build_model looks for its genotype term in Main.
using JWAS, CSV, DataFrames, Statistics, Random, LinearAlgebra

include("bayesc_exact.jl")
include(joinpath(@__DIR__, "..", "..", "benchmarks", "bayesc_mixing.jl"))

function validation_marker_id(raw)
    id = strip(c -> isspace(c) || c in ('"', '\''), string(raw))
    isempty(id) && throw(ArgumentError("Empty marker ID"))
    occursin(r"^[+-]?\d+(?:\.0+)?$", id) ? string(parse(BigInt, first(split(id, '.')))) : String(id)
end

function validation_join(left, right, marker_ids)
    expected = Set(validation_marker_id.(marker_ids))
    @assert length(expected) == length(marker_ids)
    function checked(table)
        ids = validation_marker_id.(table.Marker_ID)
        @assert length(ids) == length(expected) && allunique(ids) && Set(ids) == expected
        normalized = DataFrame(table; copycols=false)
        normalized.Marker_ID = ids
        return normalized
    end
    result = innerjoin(checked(left), checked(right); on=:Marker_ID, validate=(true, true))
    @assert nrow(result) == length(expected) && allunique(result.Marker_ID)
    @assert Set(result.Marker_ID) == expected
    return result
end

function validation_panel(file, prefix, ids, marker_ids, X, Y, G, R, Pi)
    traits = ["y1", "y2"]
    @assert size(X) == (length(ids), length(marker_ids)) && size(Y) == (length(ids), 2)
    @assert allunique(ids) && allunique(validation_marker_id.(marker_ids))
    return (; file, prefix, ids, marker_ids, traits, X, Y, G, R, Pi)
end

function tiny_bayesc_panel(dir, scenario)
    @assert scenario in (:complete, :partial, :gaussian)
    # Two correlated SNPs in a block, then one in the final partial block.
    calls = [0 0 2; 0 1 1; 1 0 0; 2 2 1; 1 2 2; 0 0 0;
             2 1 0; 2 2 2; 1 1 1; 0 1 2; 1 0 1; 2 2 0]
    X = calls .- mean(calls; dims=1)
    Y = Union{Missing,Float64}[-0.8 0.4; 0.3 -0.7; 0.7 0.1; 1.0 0.8;
        -0.2 -0.8; -0.6 0.5; 1.1 -0.5; 0.8 -1.7; -0.3 0.5; -1.2 -1.2; 0.6 0.1; 0.3 0.6]
    if scenario != :complete
        Y[[2, 4, 10], 1] .= missing
        Y[[1, 7, 11], 2] .= missing
    end
    ids, marker_ids = string.(1:size(X, 1)), ["snp10", "2", "snp1"]
    file = joinpath(dir, "calls.csv")
    CSV.write(file, hcat(DataFrame(ID=ids), DataFrame(calls, marker_ids)))
    prefix = prepare_streaming_genotypes(file; output_prefix=joinpath(dir, "packed"),
                                         quality_control=false, center=true)
    G = [0.30 0.13; 0.13 0.25]
    R = [0.80 0.36; 0.36 0.95]
    Pi = scenario == :gaussian ? Dict([1., 1.] => 1.0) :
        Dict([0., 0.] => 0.42, [0., 1.] => 0.12, [1., 0.] => 0.18, [1., 1.] => 0.28)
    return validation_panel(file, prefix, ids, marker_ids, X, Y, G, R, Pi)
end

function validation_chain(panel, backend, width, seed, passes, burnin, folder)
    @assert backend in (:dense, :cpu, :metal)
    storage = backend === :dense ? :dense : :stream
    source = backend === :dense ? panel.file : panel.prefix
    rng = MersenneTwister(seed + 100_000)
    starts = randn(rng, size(panel.X, 2), 2) * cholesky(panel.G).U
    locations = randn(rng, 2)
    global validation_genotypes = get_genotypes(source, copy(panel.G); storage,
        method="BayesC", center=true, quality_control=false, Pi=deepcopy(panel.Pi),
        multi_trait_sampler=:I, G_is_marker_variance=true, estimatePi=false,
        estimate_variance=false, starting_value=vec(starts))
    model = nothing
    try
        @assert validation_genotypes.obsID == panel.ids
        model = build_model("y1 = intercept + validation_genotypes\ny2 = intercept + validation_genotypes",
                            copy(panel.R); estimate_variance=false)
        data = DataFrame(ID=panel.ids, y1=panel.Y[:, 1], y2=panel.Y[:, 2])
        seconds = @elapsed out = runMCMC(model, data; seed, starting_value=locations,
            chain_length=passes * width, burnin, output_samples_frequency=1,
            fast_blocks=width == 1 ? false : width, independent_blocks=false,
            packed_compute=backend === :metal ? :metal : :cpu, packed_block_size=min(128, size(panel.X, 2)),
            output_folder=folder, output_marker_effect_samples=true, marker_trace_format=:binary,
            output_samples_for_all_parameters=true, outputEBV=false, output_heritability=false,
            printout_model_info=false)
        meta = only(eachrow(out["MCMC metadata"]))
        @assert meta.effective_passes == passes && meta.burnin == burnin
        @assert meta.retained_draws == meta.marker_trace_draws == passes - burnin
        @assert only(model.M).G.val ≈ panel.G && model.R.val ≈ panel.R
        @assert all(isapprox(only(model.M).π[k], v; atol=1e-7) for (k,v) in panel.Pi)
        return (; out, seconds, seed, folder, passes, burnin)
    finally
        isnothing(model) || close(model)
        close(validation_genotypes)
        global validation_genotypes = nothing
    end
end

# Align the genotype columns, binary trace and posterior summaries by ID.
function validation_draws(panel, chain, trait)
    path = joinpath(chain.folder, "MCMC_samples_marker_effects_validation_genotypes_$trait.jwas")
    header = marker_trace_info(path)
    @assert header.trait == trait && header.iterations == (chain.burnin+1):chain.passes
    ids = panel.marker_ids
    genotype = DataFrame(Marker_ID=ids, genotype_col=eachindex(ids))
    trace = DataFrame(Marker_ID=header.marker_ids, trace_col=eachindex(header.marker_ids))
    summary = chain.out["marker effects validation_genotypes"]
    @assert nrow(summary) == 2 * length(ids)
    cols = validation_join(genotype, trace, ids)
    aligned = validation_join(cols, filter(:Trait => ==(trait), summary), ids)
    draws = read_marker_effects(path)
    @assert size(draws) == (chain.passes - chain.burnin, length(ids))
    @assert all(isfinite, draws)
    return aligned, draws
end

# Preserve keys through pooling. Cross-check the reported posterior summaries
# against the retained draws before using those draws to estimate MC uncertainty.
function validation_estimates(panel, reference, chain)
    estimates = Dict{Tuple{String,String,String},Tuple{Float64,Vector{Float64}}}()
    function record(trait, id, quantity, target, reported, draws)
        @assert length(draws) == chain.passes - chain.burnin
        # The running inclusion frequency is stored in Float32.
        @assert isapprox(reported, mean(draws); atol=quantity == "pip" ? 1e-5 : 2e-6, rtol=2e-6)
        estimates[(trait, id, quantity)] = (target, draws)
    end
    for trait in panel.traits
        aligned, draws = validation_draws(panel, chain, trait)
        target = select(filter(:Trait => ==(trait), reference.markers), Not(:Trait))
        rows = validation_join(aligned, target, panel.marker_ids)
        for row in eachrow(rows)
            x = Float64.(draws[:, row.trace_col])
            record(trait, row.Marker_ID, "mean", row.mean, row.Estimate, x)
            record(trait, row.Marker_ID, "second", row.second, row.SD^2 + row.Estimate^2, x.^2)
            record(trait, row.Marker_ID, "pip", row.pip, row.Model_Frequency, Float64.(x .!= 0))
        end
        intercept = only(eachrow(filter(:Trait => ==(trait), reference.intercepts)))
        location = only(eachrow(filter(:Trait => ==(trait), chain.out["location parameters"])))
        path = joinpath(chain.folder, "MCMC_samples_$trait.intercept.txt")
        x = parse.(Float64, readlines(path)[2:end])
        record(trait, "intercept", "mean", intercept.mean, location.Estimate, x)
        record(trait, "intercept", "second", intercept.second, location.SD^2 + location.Estimate^2, x.^2)
    end
    return estimates
end

function validate_posterior(panel, scenario, backend, width;
                            seeds=(42611, 59203), passes=2304, burnin=256)
    ref = BayesCExact.posterior(panel.X, panel.Y, panel.G, panel.R, panel.Pi;
                                marker_ids=panel.marker_ids, traits=panel.traits)
    @assert allunique(seeds)
    runs = map(seeds) do seed
        mktempdir() do tmp
            chain = validation_chain(panel, backend, width, seed, passes, burnin, joinpath(tmp, "fit"))
            validation_estimates(panel, ref, chain)
        end
    end
    @assert all(keys(run) == keys(first(runs)) for run in runs)
    @assert length(first(runs)) == 2 * (3 * length(panel.marker_ids) + 2)
    rows = map(sort!(collect(keys(first(runs))))) do key
        trait, id, quantity = key
        target = first(runs)[key][1]
        draws = hcat((run[key][2] for run in runs)...)
        estimate = mean(draws)
        if quantity == "pip" && scenario == :gaussian
            # In this submodel inclusion is deterministic. ESS is undefined.
            @assert target == 1 && all(isone, draws)
            ess, mcse, rhat = missing, 0.0, missing
            passed = estimate == target
        else
            d = BayesCMixing.diagnostics(draws)
            ess, mcse, rhat = d.ess, d.mcse, d.rhat
            # Reject stuck chains even if their inflated uncertainty covers the target.
            passed = ess >= 400 && rhat < 1.05 && abs(estimate - target) <= 6 * mcse
        end
        (; scenario, backend, width, Trait=trait, Marker_ID=id, quantity, target, estimate,
           ess, mcse, rhat, passed)
    end
    return DataFrame(rows)
end
