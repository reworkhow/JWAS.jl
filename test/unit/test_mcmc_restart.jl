using Test, JWAS, Random, DataFrames, CSV

@testset "Restart packed HMC BayesC on completed outer passes" begin
    mktempdir() do root
        rng = MersenneTwister(347)
        n, m = 41, 59 # Partial packed byte and partial last fast block.
        ids = ["row$i" for i in 1:n]
        markers = ["snp$j" for j in 1:m]
        X = rand(rng, 0:2, n, m)
        X[1, 1], X[2, 1] = 0, 2
        data = DataFrame(ID=ids, y=randn(rng, n))
        A = Float64[isodd(j ÷ k) for j in 1:m, k in (1, 3, 7)]
        function panel(label, matrix)
            file = joinpath(root, label * ".csv")
            CSV.write(file, hcat(DataFrame(ID=ids), DataFrame(matrix, markers)))
            prepare_packed_genotypes(file; quality_control=false, output_prefix=joinpath(root, label))
        end
        packed = panel("G", X)
        learned = BayesCProbit(intercept_mean=-1.5, intercept_sd=0.5,
                              slope_variance_prior=(shape=3.0, scale=0.08))
        fixed = BayesCProbit(intercept_mean=-1.5, intercept_sd=0.5, slope_sd=0.2)

        # Open a new packed reader, create a fresh model and use a new output
        # directory on every call. Only the checkpoint carries chain state.
        function fit(label, passes; seed=981, cfg=learned, prefix=packed, phenotypes=data,
                     annotations=A, width=7, burnin=4, frequency=3, kwargs...)
            folder = joinpath(root, label)
            global restart_term = get_genotypes(prefix, 0.02; storage=:packed, method="BayesC",
                G_is_marker_variance=true, estimate_variance=true, estimatePi=true, Pi=0.92,
                annotations, shuffle_annotations=true, annotation_sampler=cfg)
            model = nothing
            try
                model = build_model("y = intercept + restart_term", 1.0)
                out = runMCMC(model, copy(phenotypes); chain_length=width*passes, burnin, seed,
                    fast_blocks=width, better_mixing=true, compute=:cpu, packed_gram_cache=nothing,
                    output_folder=folder, output_samples_frequency=frequency,
                    output_marker_effect_samples=false, outputEBV=false, output_heritability=false,
                    printout_model_info=false, kwargs...)
                following = rand(UInt64, 8)
                mi = only(model.M)
                ann = mi.annotations
                @test length(mi.markerID) == m && allunique(mi.markerID)
                @test Set(mi.markerID) == Set(markers)
                values = (only(mi.α), only(mi.β), only(mi.δ), mi.π, only(mi.meanAlpha),
                          only(mi.meanAlpha2), only(mi.meanDelta), mi.mean_pi, mi.mean_pi2)
                marker_state = Dict(id => map(x -> x[j], values) for (j,id) in enumerate(mi.markerID))
                state = (marker_state, model.sol, model.solMean, model.solMean2, model.R.val,
                         model.meanVare, model.meanVare2, mi.G.val, mi.meanVara, mi.meanVara2,
                         ann.coefficients, ann.variance, ann.mean_coefficients, ann.mean_coefficients2)
                samples = name -> readlines(joinpath(folder, "MCMC_samples_" * name * ".txt"))
                # Marker variances have no header. The other two traces do.
                traces = (samples("annotation_restart_term")[2:end],
                          samples("residual_variance")[2:end],
                          samples("marker_effects_variances_restart_term"))
                return (; state, following, traces, moves=out["Better mixing"],
                         segment=get(out, "MCMC continuation", nothing))
            finally
                isnothing(model) || close(model)
                close(restart_term)
            end
        end

        @testset "Cumulative passes and posterior moments, seed $seed" for (seed,cfg) in
                ((981, learned), (1162, fixed))
            a = joinpath(root, "first-$seed.chk")
            b = joinpath(root, "second-$seed.chk")
            reference = fit("whole-$seed", 40; seed, cfg)
            # The last write at pass 12 is off both the save and thinning grids.
            first_run = fit("first-$seed", 12; seed, cfg, checkpoint_file=a, checkpoint_frequency=5)
            @test isfile(a)
            original = read(a)
            second_run = fit("second-$seed", 26; seed=seed+1, cfg, resume_from=a,
                             checkpoint_file=b, checkpoint_frequency=0)
            @test read(a) == original
            @test isfile(b)
            last_run = fit("last-$seed", 40; seed=seed+2, cfg, resume_from=b)
            @test isnothing(reference.segment)
            @test Tuple(only(eachrow(first_run.segment))) == (1, 12, 0, 2)
            @test Tuple(only(eachrow(second_run.segment))) == (13, 26, 2, 5)
            @test Tuple(only(eachrow(last_run.segment))) == (27, 40, 7, 5)
            @test last_run.state == reference.state
            @test last_run.following == reference.following
            @test last_run.moves == reference.moves
            @test only(last_run.moves.hmc_attempts) == 40
            for i in eachindex(reference.traces)
                parts = (first_run.traces[i], second_run.traces[i], last_run.traces[i])
                @test length.(parts) == (2, 5, 5)
                @test vcat(parts...) == reference.traces[i]
            end
        end

        @testset "Reject incompatible or damaged state" begin
            saved = joinpath(root, "first-981.chk")
            original = read(saved)
            changed = copy(data)
            changed.y[1] += 0.5
            altered = copy(A)
            altered[1, 1] = 1 - altered[1, 1]
            # Preserve marker IDs, means and norms while changing the panel.
            other = copy(X)
            other[1, 1], other[2, 1] = 2, 0
            shifted = panel("other", other)
            for (i, setting) in enumerate(((; phenotypes=changed), (; annotations=altered),
                                          (; prefix=shifted), (; cfg=fixed), (; width=8),
                                          (; burnin=3), (; frequency=2)))
                @test_throws ArgumentError fit("changed-$i", 40; resume_from=saved, setting...)
            end
            @test_throws ArgumentError fit("no-extra-passes", 12; resume_from=saved)
            broken = joinpath(root, "damaged.chk")
            damaged = copy(original)
            damaged[end] ⊻= 0x01
            write(broken, damaged)
            @test_throws ArgumentError fit("damaged", 40; resume_from=broken)
            write(broken, original[1:end÷2])
            @test_throws ArgumentError fit("truncated", 40; resume_from=broken)
            @test_throws ArgumentError fit("clobber", 40; checkpoint_file=saved)
            @test_throws ArgumentError fit("negative", 40; checkpoint_file=broken, checkpoint_frequency=-1)
            @test_throws ArgumentError fit("missing-file", 40; checkpoint_frequency=2)
            @test_throws ArgumentError fit("missing-source", 40; resume_from=joinpath(root, "absent.chk"))
            @test_throws ArgumentError fit("local", 40; checkpoint_file=joinpath(root, "local.chk"),
                                           local_exchanges=true, better_mixing_window=14)
            @test read(saved) == original
        end
    end
end
