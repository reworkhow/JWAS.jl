# Run in a separate Julia process for each revision. See README.md.
using CSV, DataFrames, JWAS, LinearAlgebra, Random

BLAS.set_num_threads(1)
const n, p, iterations = 128, 512, 64

function dataset(tmpdir)
    rng = MersenneTwister(206)
    calls = rand(rng, 0:2, n, p)
    ids = string.("animal", 1:n)
    path = joinpath(tmpdir, "genotypes.csv")
    genotypes = DataFrame(calls, :auto)
    insertcols!(genotypes, 1, :ID => ids)
    CSV.write(path, genotypes)
    prefix = JWAS.prepare_streaming_genotypes(path; output_prefix=joinpath(tmpdir, "packed"))
    traits = DataFrame(ID=ids)
    for t in 1:4
        traits[!, "y$t"] = 0.45f0 .* (calls[:, t] .- 1) .+ randn(rng, Float32, n)
    end
    return prefix, traits
end

function fit(tmpdir, prefix, traits, nt, support, seed)
    G = [i == j ? 0.005 : 0.001 for i in 1:nt, j in 1:nt]
    R = [i == j ? 0.95 : 0.25 for i in 1:nt, j in 1:nt]
    labels = support === :full ? Iterators.product(fill((0.0, 1.0), nt)...) :
                                 (zeros(nt), ones(nt))
    Pi = Dict(collect(label) => 1 / length(labels) for label in labels)
    global packed_geno = get_genotypes(prefix, G; method="BayesC", storage=:stream,
        G_is_marker_variance=true, estimate_variance=false, Pi, estimatePi=false,
        multi_trait_sampler=:II)
    try
        formulas = ["y$t = intercept + packed_geno" for t in 1:nt]
        model = build_model(join(formulas, '\n'), R; estimate_variance=false)
        data = select(traits, 1:(nt+1))
        folder = tempname(tmpdir)
        GC.gc()
        run = @timed runMCMC(model, data; chain_length=iterations, burnin=8,
            output_samples_frequency=4, seed, fast_blocks=false, packed_compute=:cpu,
            output_folder=folder, outputEBV=false, output_heritability=false,
            output_marker_effect_samples=false, printout_model_info=false)
        @assert only(model.M).multi_trait_sampler === :II
        @assert size(only(model.M).genotypes) == (n, 0)
        @assert nrow(run.value["marker effects packed_geno"]) == nt * p
        return (; traits=nt, support, states=length(Pi), seed, seconds=run.time,
                allocated_bytes=run.bytes, gc_seconds=run.gctime)
    finally
        JWAS.close_streaming_backend!(packed_geno.stream_backend)
        global packed_geno = nothing
    end
end

mktempdir() do tmpdir
    prefix, traits = dataset(tmpdir)
    rows = NamedTuple[]
    for nt in (2, 4), support in (:full, :restricted)
        fit(tmpdir, prefix, traits, nt, support, 17)  # warm-up
        for seed in (106, 207, 308)
            push!(rows, fit(tmpdir, prefix, traits, nt, support, seed))
        end
    end
    CSV.write(only(ARGS), DataFrame(rows))
end
