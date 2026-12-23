using Test, JWAS, Random, Distributions, DataFrames, LinearAlgebra

@testset "Global two-trait BayesR mixture update" begin
    # Use asymmetric counts to distinguish trait order, including empty states.
    counts = [9 2 0 3; 4 1 1 0; 1 2 3 4; 0 0 2 5]
    pairs = [(a, b) for a in 1:4 for b in 1:4 for _ in 1:counts[a, b]]
    classes = [first.(pairs), last.(pairs)]
    concentration = Float64[1 + counts[a, b] for (a, b) in JWAS.ANNOTATED_BAYESR_MT_STATES]
    for seed in (37, 1203)
        actual = JWAS.sample_bayesr_joint_pi(classes, MersenneTwister(seed))
        expected = rand(MersenneTwister(seed), Dirichlet(concentration))
        @test actual == expected
        @test length(actual) == 16 && all(>(0), actual)
        @test sum(actual) ≈ 1
    end
    @test_throws ArgumentError JWAS.sample_bayesr_joint_pi([[1, 2]])
    @test_throws DimensionMismatch JWAS.sample_bayesr_joint_pi([[1, 2], [1]])
end

@testset "Two-trait BayesR without annotations" begin
    rng = MersenneTwister(168)
    n, p = 32, 13
    data = DataFrame(ID=string.(1:n), y1=randn(rng, n), y2=randn(rng, n))
    calls = rand(rng, 0:2, n, p)
    eq = "y1 = intercept + joint_r_input; y2 = intercept + joint_r_input"
    G = [0.25 0.04; 0.04 0.30]
    function global_model(; kwargs...)
        global joint_r_input = get_genotypes(calls, G; method="BayesR",
            quality_control=false, copy_genotypes=true, kwargs...)
        return build_model(eq)
    end

    # A global vector and repeated per-marker rows use the same covariance conversion.
    model = global_model()
    term = only(model.M)
    pi = copy(term.π)
    JWAS.genetic2marker(term, pi)
    global_covariance = copy(term.G.val)
    JWAS.genetic2marker(term, repeat(permutedims(pi), p, 1))
    @test term.G.val ≈ global_covariance rtol=1e-6
    @test term.G.val[1, 2] > 0

    mktempdir() do dir
        function fit(model, blocks, independent, seed; verbose=false)
            runMCMC(model, copy(data); chain_length=12, burnin=2, output_samples_frequency=1,
                seed, fast_blocks=blocks, independent_blocks=independent,
                output_folder=tempname(dir), outputEBV=false, output_heritability=false,
                printout_model_info=verbose)
        end
        for (blocks, independent) in ((false, false), ([1, 5, 10], false), ([1, 5, 10], true))
            model = global_model()
            output = fit(model, blocks, independent, 168; verbose=blocks === false)
            term = only(model.M)
            @test term.annotations === false
            @test length(term.π) == 16 && all(>(0), term.π)
            @test sum(term.π) ≈ 1
            @test term.π != pi
            @test !haskey(output, "annotation coefficients joint_r_input")
            summary = output["pi_joint_r_input"]
            @test nrow(summary) == 16
            @test sum(summary.Estimate) ≈ 1
            @test all(>(0), summary.SD)
            markers = output["marker effects joint_r_input"]
            @test nrow(markers) == 2p
            @test Set(zip(markers.Trait, markers.Marker_ID)) ==
                  Set((t, string(j)) for t in ("y1", "y2") for j in 1:p)
            @test all(isfinite, markers.Estimate)
            @test all(isapprox.(markers.Model_Frequency, 1 .- markers.Class1_Frequency))

            # A fixed asymmetric point mass must select the requested pair on every sweep.
            fixed = zeros(16)
            fixed[JWAS.annotated_bayesr_mt_state_index((3, 1))] = 1.0
            model = global_model(; Pi=fixed, G_is_marker_variance=true, estimatePi=false)
            output = fit(model, blocks, independent, 169)
            @test only(model.M).π == fixed
            @test all(==(3), only(model.M).δ[1])
            @test all(==(1), only(model.M).δ[2])
            @test !haskey(output, "pi_joint_r_input")
        end
        disconnected = zeros(16)
        disconnected[[1, end]] .= 0.5
        @test_throws r"connected" fit(global_model(; Pi=disconnected, estimatePi=false), false, false, 170)
        model = global_model(; Pi=disconnected)
        fit(model, false, false, 170)
        @test all(>(0), only(model.M).π)
        @test_throws r"constraint=false" fit(global_model(; constraint=true), false, false, 171)
    end
end

@testset "Two-trait BayesR joint posterior for one SNP" begin
    # Centered genotypes make the two intercepts orthogonal to the SNP effect.
    # Conditional on the class pair, the two marginal regression estimates
    # are normal with covariance R/(x'x) + D*G*D, D = diag(sqrt(gamma)).
    x = repeat([-1.,0.,1.], 12)
    G, R = [0.24 -0.06; -0.06 0.18], [1.0 0.3; 0.3 1.2]
    b = [0.36, -0.24]
    data = DataFrame(ID=string.(eachindex(x)), y1=b[1]*x, y2=b[2]*x)
    calls = DataFrame(ID=data.ID, rsTest=x .+ 1)
    pairs = JWAS.ANNOTATED_BAYESR_MT_STATES
    scale = sqrt.([0., 0.01, 0.1, 1.])
    likelihood = map(collect(pairs)) do (a, c)
        D = Diagonal([scale[a],scale[c]])
        pdf(MvNormal(R / dot(x,x) + D*G*D), b)
    end
    mktempdir() do tmp
        for estimatePi in (true, false)
            # With one SNP, integrating out Dirichlet(1,...,1) gives 1/16 per class.
            prior = estimatePi ? fill(1/16, 16) : JWAS.annotated_bayesr_mt_default_row()
            posterior = LinearAlgebra.normalize(prior .* likelihood, 1)
            expected = [sum(posterior[k] for k in eachindex(pairs) if pairs[k][t] == c)
                        for t in 1:2, c in 1:4]
            observed = zeros(2, 4)
            sampled_pi = zeros(16)
            seeds = (168, 172, 193)
            for seed in seeds
                global oracle_bayesr = get_genotypes(calls, G; method="BayesR", G_is_marker_variance=true,
                    double_precision=true, estimatePi, estimate_variance=false)
                model = build_model("y1 = intercept + oracle_bayesr; y2 = intercept + oracle_bayesr", R; estimate_variance=false)
                result = runMCMC(model, copy(data); chain_length=14000, burnin=2000, seed,
                    output_samples_frequency=4, output_folder=tempname(tmp), output_heritability=false,
                    outputEBV=false, output_marker_effect_samples=false, printout_model_info=false)
                markers = result["marker effects oracle_bayesr"]
                keyed = Dict((string(row.Trait), strip(string(row.Marker_ID), '"')) => row for row in eachrow(markers))
                @test length(keyed) == nrow(markers) == 2
                @test Set(keys(keyed)) == Set([("y1","rsTest"), ("y2","rsTest")])
                for t in 1:2, c in 1:4
                    observed[t,c] += keyed[("y$t", "rsTest")][Symbol("Class$(c)_Frequency")] / length(seeds)
                end
                if estimatePi
                    for row in eachrow(result["pi_oracle_bayesr"])
                        sampled_pi[Int(row.π)] += row.Estimate / length(seeds)
                    end
                end
            end
            # Compare pooled Monte Carlo means to the exact posterior.
            @test maximum(abs.(observed - expected)) < 0.04
            if estimatePi
                # Conditional posterior mean of Pi is (1 + class counts) / 17.
                @test maximum(abs.(sampled_pi - (1 .+ posterior) ./ 17)) < 0.005
            end
        end
    end
end
