using Test, JWAS, CSV, DataFrames

@testset "Two-trait starting values from the workflow manual" begin
    manual = joinpath(@__DIR__, "..", "..", "docs", "src", "manual", "workflow.md")
    section = split(read(manual, String), "### Starting values for two traits"; limit=2)[2]
    example = match(r"```julia\nusing JWAS, DataFrames\n(.*?)\n```"s, section).captures[1]
    mktempdir() do dir
        cd(dir) do
            # Only the genotype term needs to be visible in Main for build_model.
            try
                panel, model, output = Base.include_string(Main, """
                    let
                        global example_snps
                        $example
                        (example_snps, fit, results)
                    end
                    """, manual)
                @test panel.markerID == ["snp9", "snp2", "snp7", "snp3"]
                @test panel.α == [0.01, 0.02, 0.03, 0.04, -0.05, -0.06, -0.07, -0.08]
                @test first.(split.(JWAS.getNames(model), ':')) == ["y", "z"]
                @test nrow(output["marker effects example_snps"]) == 8
            finally
                global example_snps = nothing
            end
        end
    end
end

@testset "Starting values at sampler precision" begin
    mktempdir() do dir
        data = DataFrame(ID=string.(1:6), y=[0.3, 0.8, 1.5, 0.2, 0.6, 1.4],
                         z=[0.2, 0.1, 0.5, 0.4, 1.0, 0.6], age=1:6)
        path = joinpath(dir, "geno.csv")
        CSV.write(path, DataFrame(ID=data.ID, snp9=[0, 1, 2, 0, 1, 2], snp2=[1, 0, 2, 2, 1, 0]))
        packed = prepare_streaming_genotypes(path; output_prefix=joinpath(dir, "packed"),
                                             quality_control=false)

        function fit(; method="BayesC", storage=:dense, markers=false, locations=false,
                     two=false, Pi=two ? 0.0 : 0.2, double_precision=false, fast_blocks=false)
            variance = two ? [1.0 0.0; 0.0 1.0] : 1.0
            global starts_geno = get_genotypes(storage == :dense ? path : packed, variance;
                storage, method, Pi, starting_value=markers, double_precision, quality_control=false,
                G_is_marker_variance=true, estimatePi=false, estimate_variance=false)
            model = nothing
            try
                formula = "y = intercept + age + starts_geno" * (two ? "; z = intercept + starts_geno" : "")
                model = build_model(formula, variance; estimate_variance=false)
                set_covariate(model, "age")
                runMCMC(model, copy(data); chain_length=8, seed=52, fast_blocks, double_precision,
                        starting_value=locations, output_folder=tempname(dir), outputEBV=false,
                        printout_model_info=false, output_heritability=false, output_marker_effect_samples=false)
                return model
            finally
                close(starts_geno)
                model === nothing || close(model)
                global starts_geno = nothing
            end
        end

        for storage in (:dense, :stream)
            for invalid in (NaN, Inf, -Inf, 1e40)
                @test_throws r"starts_geno.*trait z.*snp2.*finite in Float32" fit(;
                    storage, markers=[0.0, 0.1, 0.0, invalid], two=true)
                @test_throws r"y:age.*finite in Float32" fit(; storage, locations=[0.0, invalid])
            end
            for method in ("BayesB", "BayesC")
                @test_throws r"snp2.*Pi" fit(; storage, method, markers=[0.0, 0.1], Pi=[0.2, 1.0])
            end
            @test_throws r"snp9.*BayesR Pi" fit(; storage, method="BayesR",
                markers=[0.1, 0.0], Pi=[1.0, 0.0, 0.0, 0.0], fast_blocks=[1, 2])
            accepted = fit(; storage, markers=[0.2, 0.0], locations=[0.5, 0.1], Pi=[0.2, 1.0])
            @test all(isfinite, accepted.sol)
            @test iszero(only(only(accepted.M).α)[2])
        end
        @test_throws r"Expected 4 starting values.*starts_geno" fit(; two=true, markers=[0.0, 0.1])
        @test_throws r"Expected 2 starting values.*location" fit(; locations=[0.0])
        @test_throws r"snp2.*real number" fit(; markers=[0.0, missing])
        @test_throws r"snp9.*finite in Float64" fit(; double_precision=true, markers=[NaN, 0.0])
        @test_throws r"y:intercept.*finite in Float64" fit(; double_precision=true, locations=[Inf, 0.0])
        @test JWAS.checked_starting_values(identity, [1e40], 1, Float64, "test") == [1e40]

        # Positive initial mass must cover every nonzero trait.
        joint = Dict([0., 0.] => 0.25, [1., 0.] => 0.5, [0., 1.] => 0.25, [1., 1.] => 0.)
        for method in ("BayesC", "BayesB")
            @test_throws r"Starting marker effects.*snp9.*Pi" fit(; method, two=true,
                markers=[0.1, 0., 0.2, 0.], Pi=joint)
            accepted = fit(; method, two=true, markers=[0.1, 0., 0., 0.2], Pi=joint)
            @test all(isfinite, accepted.sol)
        end
    end
end

@testset "BayesR latent effects and starting classes" begin
    term = (; name="geno", markerID=["snp9", "snp2"], trait_names=["y", "z"])
    effects = [Float32[0.0, 0.3], Float32[0.1, -0.3]]
    priors = fill(1.0 / 16, 2, 16)
    classes, beta = JWAS.bayesr_initial_state(term, effects, priors)
    @test classes == [[1, 4], [4, 4]]
    for t in eachindex(effects)
        @test sqrt.(JWAS.BAYESR_GAMMA[classes[t]]) .* beta[t] ≈ effects[t]
    end
    classes, beta = JWAS.bayesr_initial_state(term, effects[1:1], [0.0, 1.0, 0.0, 0.0])
    @test only(classes) == [2, 2]
    @test only(beta) ≈ [0.0, 3.0]
    @test_throws r"snp9.*finite in Float32" JWAS.bayesr_initial_state(
        term, [Float32[floatmax(Float32), 0]], [0.9, 0.1, 0.0, 0.0])
end
