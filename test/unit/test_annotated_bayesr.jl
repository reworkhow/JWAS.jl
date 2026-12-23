using Test
using JWAS
using CSV
using DataFrames
using Distributions
using JWAS.Datasets
using Random

@testset "Annotated BayesR API and validation" begin
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals"), DataFrame, delim=',', missingstring=["NA"])

    function bayesr_annotation_run_error(model, phenotypes; kwargs...)
        outdir = tempname()
        err = try
            runMCMC(
                model,
                phenotypes;
                chain_length=10,
                burnin=0,
                output_samples_frequency=5,
                output_folder=outdir,
                seed=123,
                outputEBV=false,
                output_heritability=false,
                printout_model_info=false,
                kwargs...,
            )
            nothing
        catch exc
            exc
        end
        isdir(outdir) && rm(outdir, recursive=true)
        return err
    end

    @testset "accepts dense single-trait annotations with Jian-style startup" begin
        annotations = rand(Float64, 5, 2)
        start_pi = Float64[0.95, 0.03, 0.015, 0.005]
        geno = get_genotypes(
            genofile, 1.0;
            method="BayesR",
            annotations=annotations,
            Pi=start_pi,
            separator=',',
            quality_control=false,
        )

        @test geno.method == "BayesR"
        @test geno.annotations !== false
        @test size(geno.annotations.coefficients) == (size(annotations, 2) + 1, 3)
        @test size(geno.annotations.snp_pi) == (geno.nMarkers, 4)
        @test geno.annotations.design_matrix[:, 1] == ones(size(annotations, 1))
        @test geno.annotations.coefficients[1, :] ≈ quantile.(Normal(), [0.05, 0.4, 0.25])
        @test all(iszero, geno.annotations.coefficients[2:end, :])
        @test geno.annotations.mu ≈ geno.annotations.design_matrix * geno.annotations.coefficients
        @test geno.annotations.snp_pi == repeat(reshape(start_pi, 1, :), geno.nMarkers, 1)
    end

    @testset "rejects unsupported BayesR annotation modes" begin
        annotations = rand(Float64, 5, 2)

        mktempdir() do tmpdir
            cd(tmpdir) do
                open("annotated_bayesr_mt_stream.csv", "w") do io
                    println(io, "ID,m1,m2,m3,m4,m5")
                    println(io, "a1,0,1,2,1,0")
                    println(io, "a2,1,0,1,2,1")
                    println(io, "a3,2,1,0,1,2")
                    println(io, "a4,0,2,1,0,1")
                end
                prefix = JWAS.prepare_streaming_genotypes(
                    "annotated_bayesr_mt_stream.csv";
                    separator=',',
                    header=true,
                    quality_control=false,
                    center=true,
                )
                priors = [1.0 0.2; 0.2 1.0]
                global annotated_bayesr_mt_stream = get_genotypes(
                    prefix, priors; method="BayesR", storage=:stream, annotations,
                )
                stream_pheno = DataFrame(
                    ID=["a1", "a2", "a3", "a4"],
                    y1=Float32[1.0, -0.2, 0.5, -0.8],
                    y2=Float32[0.1, 0.2, -0.1, 0.3],
                )
                try
                    model = build_model("y1 = intercept + annotated_bayesr_mt_stream\ny2 = intercept + annotated_bayesr_mt_stream",
                                        priors)
                    err = bayesr_annotation_run_error(model, stream_pheno; memory_guard=:off)
                    @test err isa ErrorException
                    @test occursin("storage=:dense", sprint(showerror, err))
                    blocked = bayesr_annotation_run_error(model, stream_pheno; fast_blocks=2)
                    @test blocked isa ArgumentError
                    @test occursin("requires BayesC", sprint(showerror, blocked))
                finally
                    JWAS.close_streaming_backend!(annotated_bayesr_mt_stream.stream_backend)
                end
            end
        end

        begin
            global annotated_bayesr_rrm = get_genotypes(
                genofile, 1.0;
                method="BayesR",
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
            model_rrm = build_model("y1 = intercept + annotated_bayesr_rrm", 1.0)
            err_rrm = bayesr_annotation_run_error(model_rrm, phenotypes; RRM=ones(Float64, 1, 1))
            @test err_rrm isa Exception
        end

        begin
            phenotypes_mt = DataFrame(
                ID=copy(phenotypes.ID),
                y1=copy(phenotypes.y1),
                y2=Float32.(coalesce.(phenotypes.y1, 0.0)),
            )
            global annotated_bayesr_mt_rrm = get_genotypes(
                genofile,
                [1.0 0.2; 0.2 1.0];
                method="BayesR",
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
            model_mt_rrm = build_model(
                "y1 = intercept + annotated_bayesr_mt_rrm\ny2 = intercept + annotated_bayesr_mt_rrm",
                [1.0 0.2; 0.2 1.0],
            )
            err_mt_rrm = bayesr_annotation_run_error(model_mt_rrm, phenotypes_mt; RRM=ones(Float64, 1, 1))
            @test err_mt_rrm isa Exception
        end

        begin
            err_three_trait = try
                global annotated_bayesr_three_trait = get_genotypes(
                    genofile,
                    [1.0 0.2 0.1; 0.2 1.0 0.3; 0.1 0.3 1.0];
                    method="BayesR",
                    annotations=annotations,
                    separator=',',
                    quality_control=false,
                )
                build_model(
                    "y1 = intercept + annotated_bayesr_three_trait\n" *
                    "y2 = intercept + annotated_bayesr_three_trait\n" *
                    "y3 = intercept + annotated_bayesr_three_trait",
                    [1.0 0.2 0.1; 0.2 1.0 0.3; 0.1 0.3 1.0],
                )
                nothing
            catch exc
                exc
            end
            @test err_three_trait isa Exception
        end

        begin
            phenotypes_mt = DataFrame(
                ID=copy(phenotypes.ID),
                y1=copy(phenotypes.y1),
                y2=Float32.(coalesce.(phenotypes.y1, 0.0)),
            )
            global annotated_bayesr_constraint = get_genotypes(
                genofile,
                [1.0 0.2; 0.2 1.0];
                method="BayesR",
                annotations=annotations,
                separator=',',
                quality_control=false,
                constraint=true,
            )
            model_constraint = build_model(
                "y1 = intercept + annotated_bayesr_constraint\ny2 = intercept + annotated_bayesr_constraint",
                [1.0 0.2; 0.2 1.0],
            )
            err_constraint = bayesr_annotation_run_error(model_constraint, phenotypes_mt)
            @test err_constraint isa Exception
        end
    end

    @testset "initializes dense 2-trait annotated BayesR state" begin
        annotations = rand(Float64, 5, 2)
        global annotated_bayesr_mt = get_genotypes(
            genofile,
            [1.0 0.25; 0.25 1.0];
            method="BayesR",
            annotations=annotations,
            separator=',',
            quality_control=false,
        )
        model = build_model(
            "y1 = intercept + annotated_bayesr_mt\ny2 = intercept + annotated_bayesr_mt",
            [1.0 0.2; 0.2 1.0],
        )
        ann = model.M[1].annotations

        @test model.M[1].ntraits == 2
        @test ann !== false
        @test ann.nsteps == 7
        @test ann.nclasses == 16
        @test size(ann.coefficients) == (size(annotations, 2) + 1, 7)
        @test size(ann.snp_pi) == (model.M[1].nMarkers, 16)
        @test all(abs.(sum(ann.snp_pi, dims=2) .- 1.0) .< 1e-10)
    end

    @testset "Two-trait annotated BayesR fast blocks" begin
        rng = MersenneTwister(172)
        n, p = 16, 7
        data = DataFrame(ID=string.(1:n), y1=randn(rng, n), y2=randn(rng, n),
                         weights=repeat([0.5, 1.0, 2.0, 1.0], 4))
        global mt_block_bayesr = get_genotypes(
            rand(rng, 0:2, n, p), [0.3 0.1; 0.1 0.4]; method="BayesR",
            annotations=randn(rng, p, 2), quality_control=false)

        mktempdir() do tmp
            function fit(blocks, independent, starts, chain_length)
                model = build_model("y1 = intercept + mt_block_bayesr\ny2 = intercept + mt_block_bayesr",
                                    [1.0 0.2; 0.2 1.0])
                folder = tempname(tmp)
                output = runMCMC(model, copy(data); chain_length, burnin=2, output_samples_frequency=2,
                    fast_blocks=blocks, independent_blocks=independent, heterogeneous_residuals=true,
                    seed=172, output_folder=folder, printout_model_info=false,
                    output_marker_effect_samples=false, outputEBV=false, output_heritability=false)

                term = only(model.M)
                @test model.MCMCinfo.fast_blocks == starts
                @test model.MCMCinfo.independent_blocks == independent
                @test size.(term.MArray, 2) == diff([starts; p + 1])
                @test all(block -> parent(block) === term.genotypes, term.MArray)
                metadata = only(eachrow(output["MCMC metadata"]))
                @test metadata.effective_passes == 6
                samples = joinpath(folder, "MCMC_samples_residual_variance.txt")
                @test metadata.retained_draws == 2 == countlines(samples) - 1

                markers = output["marker effects mt_block_bayesr"]
                @test nrow(markers) == 2p
                @test Set(zip(markers.Trait, markers.Marker_ID)) ==
                      Set((t, string(j)) for t in ("y1", "y2") for j in 1:p)
                @test all(isfinite, markers.Estimate)
                @test all(isapprox.(markers.Model_Frequency, 1 .- markers.Class1_Frequency))
                @test nrow(output["pi_mt_block_bayesr"]) == 16
                @test vec(sum(term.annotations.snp_pi, dims=2)) ≈ ones(p)
                coefficients = output["annotation coefficients mt_block_bayesr"]
                @test nrow(coefficients) == 3 * 7
                @test all(isfinite, coefficients.Estimate)
                return coefficients
            end

            # Automatic width is four. Explicit starts already count outer passes.
            sequential = fit(true, false, [1, 5], 24)
            independent = fit(4, true, [1, 5], 24)
            @test independent == fit(true, true, [1, 5], 24)
            @test independent != sequential
            fit([1, 3, 6], false, [1, 3, 6], 6)
        end
    end

    @testset "multi-trait BayesR genetic2marker uses class scales" begin
        global annotated_bayesr_g = get_genotypes(
            genofile,
            [2.0 0.4; 0.4 1.5];
            method="BayesR",
            annotations=rand(Float64, 5, 2),
            separator=',',
            quality_control=false,
        )
        model = build_model(
            "y1 = intercept + annotated_bayesr_g\ny2 = intercept + annotated_bayesr_g",
            [1.0 0.2; 0.2 1.0],
        )
        Mi = model.M[1]
        Mi.annotations.snp_pi .= 0.0
        Mi.annotations.snp_pi[:, JWAS.annotated_bayesr_mt_state_index([4, 4])] .= 1.0

        JWAS.genetic2marker(Mi, Mi.annotations.snp_pi)

        @test Mi.G.val ≈ Mi.genetic_variance.val ./ Mi.sum2pq atol=1e-6 rtol=1e-6
    end

    @testset "rejects degenerate annotated BayesR Pi splits" begin
        annotations = rand(Float64, 5, 2)

        err_p3 = try
            get_genotypes(
                genofile, 1.0;
                method="BayesR",
                Pi=Float64[0.95, 0.03, 0.02, 0.0],
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
            nothing
        catch exc
            exc
        end
        @test err_p3 isa Exception
        @test occursin("classes 3 and 4", sprint(showerror, err_p3))

        err_p2 = try
            get_genotypes(
                genofile, 1.0;
                method="BayesR",
                Pi=Float64[0.95, 0.0, 0.0, 0.05],
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
            nothing
        catch exc
            exc
        end
        @test err_p2 isa Exception
        @test occursin("classes 2 versus 3/4", sprint(showerror, err_p2))
    end

    @testset "annotated BayesR startup is deterministic across RNG seeds" begin
        annotations = rand(Float64, 5, 2)
        start_pi = Float64[0.95, 0.03, 0.015, 0.005]

        Random.seed!(2026)
        geno_a = get_genotypes(
            genofile, 1.0;
            method="BayesR",
            annotations=annotations,
            Pi=start_pi,
            separator=',',
            quality_control=false,
        )

        Random.seed!(2027)
        geno_b = get_genotypes(
            genofile, 1.0;
            method="BayesR",
            annotations=annotations,
            Pi=start_pi,
            separator=',',
            quality_control=false,
        )

        @test geno_a.annotations.coefficients == geno_b.annotations.coefficients
        @test geno_a.annotations.mu == geno_b.annotations.mu
        @test geno_a.annotations.snp_pi == geno_b.annotations.snp_pi
    end

    @testset "initialized BayesR annotation container shape" begin
        annotations = rand(Float64, 5, 2)
        geno = get_genotypes(
            genofile, 1.0;
            method="BayesR",
            annotations=annotations,
            separator=',',
            quality_control=false,
        )

        @test size(geno.annotations.coefficients) == (size(annotations, 2) + 1, 3)
        @test size(geno.annotations.mean_coefficients) == (size(annotations, 2) + 1, 3)
        @test size(geno.annotations.mean_coefficients2) == (size(annotations, 2) + 1, 3)
        @test size(geno.annotations.liability) == (geno.nMarkers, 3)
        @test size(geno.annotations.mu) == (geno.nMarkers, 3)
        @test size(geno.annotations.lower_bound) == (geno.nMarkers, 3)
        @test size(geno.annotations.upper_bound) == (geno.nMarkers, 3)
        @test size(geno.annotations.snp_pi) == (geno.nMarkers, 4)
    end

    @testset "multi-trait BayesR state helpers" begin
        states = JWAS.annotated_bayesr_mt_state_keys()

        @test length(states) == 16
        @test states[1] == [1, 1]
        @test states[end] == [4, 4]
        @test length(unique(Tuple.(states))) == 16

        for (idx, state) in enumerate(states)
            @test JWAS.annotated_bayesr_mt_state_index(state) == idx
        end

        @test JWAS.annotated_bayesr_mt_pattern([1, 1]) == [0.0, 0.0]
        @test JWAS.annotated_bayesr_mt_pattern([3, 1]) == [1.0, 0.0]
        @test JWAS.annotated_bayesr_mt_pattern([1, 4]) == [0.0, 1.0]
        @test JWAS.annotated_bayesr_mt_pattern([2, 3]) == [1.0, 1.0]
    end

    @testset "binary annotation bounds helper" begin
        lower = fill(999.0, 4)
        upper = fill(999.0, 4)

        JWAS.annotation_binary_bounds!(lower, upper, Int[0, 1, 1, 0])

        @test lower == [-Inf, 0.0, 0.0, -Inf]
        @test upper == [0.0, Inf, Inf, 0.0]
    end

    @testset "BayesR annotation model update builds 4-class snp_pi" begin
        annotations = rand(Float64, 5, 2)
        geno = get_genotypes(
            genofile, 1.0;
            method="BayesR",
            annotations=annotations,
            separator=',',
            quality_control=false,
        )
        geno.δ = [Int[1, 2, 3, 4, 2]]

        JWAS.update_marker_annotation_model!(geno)

        @test size(geno.annotations.snp_pi) == (geno.nMarkers, 4)
        @test all(isfinite, geno.annotations.snp_pi)
        @test all(abs.(sum(geno.annotations.snp_pi, dims=2) .- 1.0) .< 1e-8)
        @test all((0.0 .< geno.annotations.snp_pi) .& (geno.annotations.snp_pi .< 1.0))
    end

    @testset "multi-trait annotated BayesR class probabilities" begin
        design = [1.0 0.0; 1.0 1.0]
        ann = JWAS.MarkerAnnotations(
            design;
            nsteps=7,
            nclasses=16,
            coefficients=zeros(Float64, 2, 7),
            snp_pi=zeros(Float64, 2, 16),
        )
        ann.mu .= ann.design_matrix * ann.coefficients

        JWAS.rebuild_bayesr_mt_probabilities!(ann)

        @test all(abs.(sum(ann.snp_pi, dims=2) .- 1.0) .< 1e-10)
        @test ann.snp_pi[1, JWAS.annotated_bayesr_mt_state_index([1, 1])] ≈ 0.5

        ann.coefficients[:, 5] .= [0.0, 3.0]
        ann.mu .= ann.design_matrix * ann.coefficients
        JWAS.rebuild_bayesr_mt_probabilities!(ann)

        idx_41 = JWAS.annotated_bayesr_mt_state_index([4, 1])
        idx_14 = JWAS.annotated_bayesr_mt_state_index([1, 4])
        @test ann.snp_pi[2, idx_41] > ann.snp_pi[1, idx_41]
        @test ann.snp_pi[2, idx_14] ≈ ann.snp_pi[1, idx_14]
    end

    @testset "multi-trait BayesR annotation responses" begin
        delta = [Int[1, 2, 3, 4, 1, 4], Int[1, 1, 1, 1, 3, 2]]
        responses, active_sets = JWAS.bayesr_mt_step_indicators(delta)

        @test responses[1] == Int[0, 1, 1, 1, 1, 1]
        @test responses[2] == Int[0, 0, 0, 0, 0, 1]
        @test responses[3] == Int[0, 1, 1, 1, 0, 0]
        @test responses[4] == Int[0, 0, 1, 1, 0, 1]
        @test responses[5] == Int[0, 0, 0, 1, 0, 1]
        @test responses[6] == Int[0, 0, 0, 0, 1, 0]
        @test responses[7] == Int[0, 0, 0, 0, 0, 0]

        @test active_sets[1] == collect(1:6)
        @test active_sets[2] == [2, 3, 4, 5, 6]
        @test active_sets[3] == [2, 3, 4, 5]
        @test active_sets[4] == [2, 3, 4, 6]
        @test active_sets[5] == [3, 4, 6]
        @test active_sets[6] == [5, 6]
        @test active_sets[7] == [5]
    end

    @testset "multi-trait BayesR G sufficient statistics" begin
        beta = [Float64[0.2, 0.0, 0.4, 0.7], Float64[0.3, 0.5, 0.0, -0.2]]
        delta = [Int[4, 1, 4, 1], Int[2, 4, 1, 1]]
        ssq, nmarkers = JWAS.bayesr_mt_sigma_sufficient_statistics(beta, delta)

        expected = zeros(Float64, 2, 2)
        for marker in eachindex(beta[1])
            beta_j = [beta[1][marker], beta[2][marker]]
            expected .+= beta_j * beta_j'
        end

        @test nmarkers == 4
        @test size(ssq) == (2, 2)
        @test isapprox(ssq, expected; atol=1e-12)
    end

    @testset "dense BayesR sweep accepts per-SNP class priors" begin
        x1 = Float64[0.0, 1.0, 2.0, 1.0]
        x2 = Float64[2.0, 1.0, 0.0, 1.0]
        xArray = [x1, x2]
        xRinvArray = copy(xArray)
        xpRinvx = Float64[sum(abs2, x1), sum(abs2, x2)]
        yCorr = Float64[0.8, -0.1, 0.3, 0.5]
        α = zeros(Float64, 2)
        δ = ones(Int, 2)
        gamma = Float64[0.0, 0.01, 0.1, 1.0]
        snp_pi = Float64[
            0.0 1.0 0.0 0.0
            1.0 0.0 0.0 0.0
        ]

        Random.seed!(20260327)
        JWAS.BayesR!(xArray, xRinvArray, xpRinvx, yCorr, α, δ, 1.0, 0.2, snp_pi, gamma)

        @test δ == Int[2, 1]
    end

    @testset "Annotated BayesR dense run" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]

        mktempdir() do tmpdir
            cd(tmpdir) do
                global annotated_bayesr_dense = get_genotypes(
                    genofile, 1.0;
                    separator=',',
                    method="BayesR",
                    quality_control=false,
                    annotations=annotations,
                )
                local model = build_model("y1 = intercept + annotated_bayesr_dense", 1.0)
                local output = runMCMC(
                    model,
                    phenotypes,
                    chain_length=30,
                    burnin=10,
                    output_samples_frequency=10,
                    printout_frequency=31,
                    seed=2026,
                    outputEBV=false,
                    output_heritability=false,
                )

                @test haskey(output, "marker effects annotated_bayesr_dense")
                @test "Model_Frequency" in names(output["marker effects annotated_bayesr_dense"])
                @test haskey(output, "annotation coefficients annotated_bayesr_dense")
                @test names(output["annotation coefficients annotated_bayesr_dense"]) == ["Annotation", "Step", "Estimate", "SD"]
                @test Set(output["annotation coefficients annotated_bayesr_dense"][!, :Step]) ==
                      Set(["step1_zero_vs_nonzero", "step2_small_vs_larger", "step3_medium_vs_large"])
                @test size(model.M[1].annotations.snp_pi, 2) == 4
                @test all(abs.(sum(model.M[1].annotations.snp_pi, dims=2) .- 1.0) .< 1e-8)
            end
        end
    end

    @testset "Annotated BayesR fast_blocks run" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]

        mktempdir() do tmpdir
            cd(tmpdir) do
                global annotated_bayesr_fast = get_genotypes(
                    genofile, 1.0;
                    separator=',',
                    method="BayesR",
                    quality_control=false,
                    annotations=annotations,
                )
                local model = build_model("y1 = intercept + annotated_bayesr_fast", 1.0)
                local output = runMCMC(
                    model,
                    phenotypes,
                    chain_length=30,
                    burnin=10,
                    output_samples_frequency=5,
                    printout_frequency=31,
                    seed=2026,
                    fast_blocks=true,
                    outputEBV=false,
                    output_heritability=false,
                )

                @test haskey(output, "marker effects annotated_bayesr_fast")
                @test "Model_Frequency" in names(output["marker effects annotated_bayesr_fast"])
                @test haskey(output, "annotation coefficients annotated_bayesr_fast")
                @test names(output["annotation coefficients annotated_bayesr_fast"]) == ["Annotation", "Step", "Estimate", "SD"]
                @test size(model.M[1].annotations.snp_pi, 2) == 4
                @test all(abs.(sum(model.M[1].annotations.snp_pi, dims=2) .- 1.0) .< 1e-8)
                @test model.MCMCinfo.fast_blocks != false
            end
        end
    end

    @testset "Annotated BayesR independent fast_blocks run" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]

        mktempdir() do tmpdir
            cd(tmpdir) do
                global annotated_bayesr_fast_independent = get_genotypes(
                    genofile, 1.0;
                    separator=',',
                    method="BayesR",
                    quality_control=false,
                    annotations=annotations,
                )
                local model = build_model("y1 = intercept + annotated_bayesr_fast_independent", 1.0)
                local output = runMCMC(
                    model,
                    phenotypes,
                    chain_length=12,
                    burnin=2,
                    output_samples_frequency=10,
                    printout_frequency=13,
                    seed=2026,
                    fast_blocks=[1, 3, 5],
                    independent_blocks=true,
                    outputEBV=false,
                    output_heritability=false,
                )

                @test haskey(output, "marker effects annotated_bayesr_fast_independent")
                @test "Model_Frequency" in names(output["marker effects annotated_bayesr_fast_independent"])
                @test haskey(output, "annotation coefficients annotated_bayesr_fast_independent")
                @test names(output["annotation coefficients annotated_bayesr_fast_independent"]) == ["Annotation", "Step", "Estimate", "SD"]
                @test size(model.M[1].annotations.snp_pi, 2) == 4
                @test all(abs.(sum(model.M[1].annotations.snp_pi, dims=2) .- 1.0) .< 1e-8)
                @test model.MCMCinfo.independent_blocks == true
                @test model.MCMCinfo.fast_blocks == [1, 3, 5]
            end
        end
    end
end
