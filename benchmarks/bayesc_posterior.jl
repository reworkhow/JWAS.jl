# Run each backend and schedule in a fresh Julia process for a separate peak RSS.
# See reports/2026-12-21-bayesc-posterior/README.md for the commands.
include(joinpath(@__DIR__, "..", "test", "reference", "bayesc_chains.jl"))

function reference_run(backends, dest)
    seeds = (42611, 59203, 83743, 90149)
    passes, burnin = 4608, 512
    results = DataFrame[]
    for scenario in (:complete, :partial, :gaussian)
        mktempdir() do tmp
            panel = tiny_bayesc_panel(tmp, scenario)
            for backend in backends, width in (1, 2)
                rows = validate_posterior(panel, scenario, backend, width; seeds, passes, burnin)
                @info "Compared with exact posterior" scenario backend width passed=count(rows.passed)
                push!(results, rows)
            end
        end
    end
    table = reduce(vcat, results)
    mkpath(dest)
    CSV.write(joinpath(dest, "posterior.csv"), table)
    @assert all(table.passed)
end

function mixing_panel(dir, backend)
    file = JWAS.Datasets.dataset("genotypes_1000snps.txt"; dataset_name="simulated_omics")
    data = CSV.read(file, DataFrame; types=Float32)
    ids = string.(Int.(data.ID))
    markers = names(data)[2:end]
    X = Matrix(data[!, 2:end])
    @assert size(X) == (3534, 1000) && first(ids) == "584"
    X .-= mean(X; dims=1)
    prefix = backend == :dense ? nothing :
        prepare_streaming_genotypes(file; output_prefix=joinpath(dir, "packed"),
                                    quality_control=false, center=true)
    rng = MersenneTwister(210)
    G = [0.025 0.012; 0.012 0.030]
    R = [0.80 0.36; 0.36 0.95]
    Pi = Dict([0., 0.] => 0.94, [0., 1.] => 0.01, [1., 0.] => 0.02, [1., 1.] => 0.03)
    effects = randn(rng, size(X, 2), 2) * cholesky(G).U
    for row in eachrow(effects)
        u = rand(rng)
        row[1] *= u >= 0.95
        row[2] *= (0.94 <= u < 0.95 || u >= 0.97)
    end
    Y = Matrix{Union{Missing,Float64}}(X * effects + randn(rng, size(X, 1), 2) * cholesky(R).U)
    Y[1:10:end, 1] .= missing
    Y[6:10:end, 2] .= missing
    return validation_panel(file, prefix, ids, markers, X, Y, G, R, Pi)
end

function mixing_run(backend, width, dest)
    seeds = [42611, 59203, 83743, 90149]
    passes, burnin = 1000, 200
    traces = Dict((trait, stat) => zeros(passes - burnin, length(seeds))
                  for trait in ("y1", "y2"), stat in ("active_snps", "score_584"))
    rows = NamedTuple[]
    mktempdir() do root
        panel = mixing_panel(root, backend)
        for (idx, seed) in enumerate([123; seeds])
            mktempdir(root) do tmp
                warmup = idx == 1
                GC.gc()
                chain = validation_chain(panel, backend, width, seed,
                    warmup ? 8 : passes, warmup ? 2 : burnin, joinpath(tmp, "fit"))
                for trait in panel.traits
                    aligned, draws = validation_draws(panel, chain, trait)
                    # Use the same keys to select each marker's effect and centered dosage.
                    active = vec(sum(!iszero, draws; dims=2))
                    score = draws[:, aligned.trace_col] * panel.X[1, aligned.genotype_col]
                    if !warmup
                        traces[(trait, "active_snps")][:, idx-1] .= active
                        traces[(trait, "score_584")][:, idx-1] .= score
                    end
                end
                warmup && return
                output_bytes = sum(filesize, readdir(chain.folder; join=true))
                push!(rows, (; backend, width, seed, chain_length=passes*width, passes, burnin,
                              saved_draws=passes-burnin, seconds=chain.seconds, output_bytes))
                @info "Completed BayesC fit" backend width seed seconds=chain.seconds
            end
        end
    end
    total = sum(row.seconds for row in rows)
    stats = [ (; backend, width, trait, quantity, estimate=mean(draws),
                 BayesCMixing.diagnostics(draws, total)...)
              for ((trait, quantity), draws) in sort!(collect(traces); by=first)]
    peak_rss_bytes = Sys.maxrss()
    mkpath(dest)
    CSV.write(joinpath(dest, "chains_$(backend)_$(width).csv"), rows)
    CSV.write(joinpath(dest, "mixing_$(backend)_$(width).csv"),
              [merge(row, (; total_seconds=total, peak_rss_bytes)) for row in stats])
end

if abspath(PROGRAM_FILE) == @__FILE__
    backend = Symbol(ARGS[1])
    metal = backend == :metal || (backend == :reference && get(ENV, "RUN_METAL_TESTS", "false") == "true")
    if metal
        using Metal
        @assert Metal.functional()
    end
    BLAS.set_num_threads(4)
    if backend == :reference
        reference_run(metal ? (:dense, :cpu, :metal) : (:dense, :cpu), ARGS[2])
    else
        width = parse(Int, ARGS[2])
        @assert backend in (:dense, :cpu, :metal) && width in (1, 4)
        mixing_run(backend, width, ARGS[3])
    end
end
