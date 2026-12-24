using Test
using JWAS
using CSV
using DataFrames
using Distributions
using JWAS.Datasets
using Random

function multitrait_bayesc_annotation_error(model, phenotypes; kwargs...)
    outdir = tempname()
    err = try
        runMCMC(
            model,
            phenotypes;
            chain_length=10,
            burnin=0,
            output_samples_frequency=5,
            output_folder=outdir,
            seed=2026,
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

@testset "Annotated BayesC API and validation" begin
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals"), DataFrame, delim=',', missingstring=["NA"])

    @testset "rejects unsupported methods" begin
        annotations = rand(Float64, 5, 2)
        err = nothing
        try
            get_genotypes(
                genofile, 1.0;
                method="RR-BLUP",
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
        catch e
            err = e
        end
        @test err isa ErrorException
        @test occursin("annotations", sprint(showerror, err))
    end

    @testset "rejects invalid multi_trait_sampler values" begin
        annotations = rand(Float64, 5, 2)
        err = nothing
        try
            get_genotypes(
                genofile, 1.0;
                method="BayesC",
                annotations=annotations,
                separator=',',
                quality_control=false,
                multi_trait_sampler=:bogus,
            )
        catch e
            err = e
        end
        @test err isa ErrorException
        @test occursin("multi_trait_sampler", sprint(showerror, err))
    end

    @testset "rejects annotation row mismatches" begin
        annotations = rand(Float64, 4, 2)
        err = nothing
        try
            get_genotypes(
                genofile, 1.0;
                method="BayesC",
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
        catch e
            err = e
        end
        @test err isa ErrorException
        @test occursin("rows", sprint(showerror, err))
    end

    @testset "filters annotations with QC and prepends intercept" begin
        geno_df = DataFrame(
            ID=["a1", "a2", "a3", "a4"],
            m1=[0.0, 1.0, 2.0, 1.0],
            m2=[1.0, 1.0, 1.0, 1.0],
            m3=[2.0, 1.0, 0.0, 1.0],
        )
        annotations = reshape([10.0, 20.0, 30.0], 3, 1)

        geno = get_genotypes(
            geno_df, 1.0;
            method="BayesC",
            annotations=annotations,
            quality_control=true,
            MAF=0.01,
        )

        @test geno.nMarkers == 2
        @test geno.annotations !== false
        @test size(geno.annotations.design_matrix) == (2, 2)
        @test all(geno.annotations.design_matrix[:, 1] .== 1.0)
        @test Matrix(geno.annotations.design_matrix[:, 2:2]) == annotations[[1, 3], :]
    end

    @testset "forces estimatePi for annotations" begin
        annotations = rand(Float64, 5, 2)
        geno = @test_logs (:warn, r"estimatePi=false is ignored when annotations are provided") get_genotypes(
            genofile, 1.0;
            method="BayesC",
            annotations=annotations,
            estimatePi=false,
            separator=',',
            quality_control=false,
        )

        @test geno.estimatePi == true
        @test hasproperty(geno.annotations, :variance)
        @test !hasproperty(geno.annotations, :sd)
    end

    @testset "rejects constant annotation columns" begin
        annotations = [
            1.0 0.0
            1.0 1.0
            1.0 0.0
            1.0 1.0
            1.0 0.5
        ]
        err = nothing
        try
            get_genotypes(
                genofile, 1.0;
                method="BayesC",
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
        catch e
            err = e
        end
        @test err isa ErrorException
        @test occursin("constant", sprint(showerror, err))
    end

    @testset "rejects collinear annotation columns" begin
        annotations = [
            0.0 0.0
            1.0 1.0
            0.0 0.0
            1.0 1.0
            0.5 0.5
        ]
        err = nothing
        try
            get_genotypes(
                genofile, 1.0;
                method="BayesC",
                annotations=annotations,
                separator=',',
                quality_control=false,
            )
        catch e
            err = e
        end
        @test err isa ErrorException
        @test occursin("collinear", sprint(showerror, err))
    end

    @testset "streaming filters raw-marker annotations with backend QC" begin
        mktempdir() do tmpdir
            cd(tmpdir) do
                open("annotated_stream_qc.csv", "w") do io
                    println(io, "ID,m1,m2,m3")
                    println(io, "a1,0,1,2")
                    println(io, "a2,1,1,1")
                    println(io, "a3,2,1,0")
                    println(io, "a4,1,1,2")
                end
                annotations = reshape([10.0, 20.0, 30.0], 3, 1)
                prefix = JWAS.prepare_streaming_genotypes(
                    "annotated_stream_qc.csv";
                    separator=',',
                    header=true,
                    quality_control=true,
                    MAF=0.01,
                    center=true,
                )

                geno = get_genotypes(
                    prefix, 1.0;
                    method="BayesC",
                    storage=:stream,
                    annotations=annotations,
                )

                @test geno.nMarkers == 2
                @test geno.annotations !== false
                @test size(geno.annotations.design_matrix) == (2, 2)
                @test all(geno.annotations.design_matrix[:, 1] .== 1.0)
                @test Matrix(geno.annotations.design_matrix[:, 2:2]) == annotations[[1, 3], :]
            end
        end
    end

    @testset "annotated streaming rejects legacy backends without raw marker mapping" begin
        mktempdir() do tmpdir
            cd(tmpdir) do
                open("annotated_stream_legacy.csv", "w") do io
                    println(io, "ID,m1,m2,m3")
                    println(io, "a1,0,1,2")
                    println(io, "a2,1,1,1")
                    println(io, "a3,2,1,0")
                    println(io, "a4,1,1,2")
                end
                prefix = JWAS.prepare_streaming_genotypes(
                    "annotated_stream_legacy.csv";
                    separator=',',
                    header=true,
                    quality_control=true,
                    MAF=0.01,
                    center=true,
                )
                meta_path = prefix * ".meta"
                legacy = JWAS._read_streaming_manifest(meta_path)
                legacy["version"] = "1"
                fields = ("version", "data_path", "obs_path", "marker_path", "mean_path", "xp_path",
                          "afreq_path", "nObs", "nMarkers", "stride_bytes", "centered", "sum2pq")
                JWAS._write_streaming_manifest(meta_path, [k => legacy[k] for k in fields])

                err = nothing
                try
                    get_genotypes(
                        prefix, 1.0;
                        method="BayesC",
                        storage=:stream,
                        annotations=reshape([10.0, 20.0, 30.0], 3, 1),
                    )
                catch e
                    err = e
                end

                @test err isa ErrorException
                @test occursin(r"rebuild.*prepare_packed_genotypes"i, sprint(showerror, err))
            end
        end
    end

    @testset "annotated BayesC startup initializes probit intercept from starting Pi" begin
        marker_names = Symbol.("m" .* string.(1:20))
        geno_df = DataFrame(ID=["a1", "a2"])
        for (j, marker) in enumerate(marker_names)
            geno_df[!, marker] = Float64[mod(j, 3), mod(j + 1, 3)]
        end
        annotations = reshape(collect(1.0:20.0), 20, 1)

        Random.seed!(2026)
        geno_sparse = get_genotypes(
            geno_df, 1.0;
            method="BayesC",
            Pi=0.99,
            annotations=annotations,
            quality_control=false,
        )
        Random.seed!(2027)
        geno_sparse_repeat = get_genotypes(
            geno_df, 1.0;
            method="BayesC",
            Pi=0.99,
            annotations=annotations,
            quality_control=false,
        )
        geno_dense = get_genotypes(
            geno_df, 1.0;
            method="BayesC",
            Pi=0.3,
            annotations=annotations,
            quality_control=false,
        )
        start_pi = range(0.1, 0.9; length=20)
        geno_mid = get_genotypes(
            geno_df, 1.0;
            method="BayesC",
            Pi=collect(start_pi),
            annotations=annotations,
            quality_control=false,
        )
        for geno in (geno_sparse, geno_sparse_repeat, geno_dense, geno_mid)
            geno.ntraits = 1
            JWAS.finalize_marker_annotation_setup!(geno)
        end

        sparse_intercept = quantile(Normal(), 0.01)
        dense_intercept = quantile(Normal(), 0.7)
        vector_intercept = quantile(Normal(), mean(1 .- collect(start_pi)))

        @test geno_sparse.π isa AbstractVector
        @test length(geno_sparse.π) == geno_sparse.nMarkers
        @test all(geno_sparse.π .== 0.99)
        @test geno_sparse.annotations.coefficients[1] ≈ sparse_intercept
        @test all(geno_sparse.annotations.coefficients[2:end] .== 0.0)
        @test geno_sparse.annotations.mu ≈ geno_sparse.annotations.design_matrix * geno_sparse.annotations.coefficients
        @test all(geno_sparse.annotations.mu .≈ sparse_intercept)
        @test geno_sparse_repeat.π == geno_sparse.π
        @test geno_sparse_repeat.annotations.coefficients == geno_sparse.annotations.coefficients
        @test geno_sparse_repeat.annotations.mu == geno_sparse.annotations.mu

        @test geno_dense.π isa AbstractVector
        @test length(geno_dense.π) == geno_dense.nMarkers
        @test all(geno_dense.π .== 0.3)
        @test geno_dense.annotations.coefficients[1] ≈ dense_intercept
        @test all(geno_dense.annotations.coefficients[2:end] .== 0.0)
        @test geno_dense.annotations.mu ≈ geno_dense.annotations.design_matrix * geno_dense.annotations.coefficients
        @test all(geno_dense.annotations.mu .≈ dense_intercept)

        @test geno_mid.π isa AbstractVector
        @test length(geno_mid.π) == geno_mid.nMarkers
        @test geno_mid.π == collect(start_pi)
        @test geno_mid.annotations.coefficients[1] ≈ vector_intercept
        @test all(geno_mid.annotations.coefficients[2:end] .== 0.0)
        @test geno_mid.annotations.mu ≈ geno_mid.annotations.design_matrix * geno_mid.annotations.coefficients
        @test all(geno_mid.annotations.mu .≈ vector_intercept)
    end

    @testset "annotation sampler uses standard probit latent variance" begin
        geno = get_genotypes(
            DataFrame(ID=["a1", "a2"], m1=[0.0, 1.0]),
            1.0;
            method="BayesC",
            quality_control=false,
        )
        geno.δ = [Float64[1.0]]
        geno.π = 0.5
        geno.annotations = JWAS.MarkerAnnotations(reshape([1.0], 1, 1); variance=4.0)
        geno.annotations.mu[1] = 0.3

        Random.seed!(20260309)
        JWAS.update_marker_annotation_model!(geno)
        actual_liability = copy(geno.annotations.liability)
        actual_coefficients = copy(geno.annotations.coefficients)
        actual_mu = copy(geno.annotations.mu)
        actual_pi = copy(geno.π)

        expected = JWAS.MarkerAnnotations(reshape([1.0], 1, 1); variance=4.0)
        expected.mu[1] = 0.3
        Random.seed!(20260309)
        expected.liability[1] = rand(truncated(Normal(expected.mu[1], 1.0), 0.0, Inf))
        latent_residual = expected.liability .- expected.mu
        JWAS.gibbs_update_binary_probit_annotation_coefficients!(
            expected.coefficients,
            expected.design_matrix,
            latent_residual,
            expected.variance,
        )
        expected.mu .= expected.design_matrix * expected.coefficients
        expected_pi = clamp.(1 .- cdf.(Normal(), expected.mu), eps(Float64), 1 - eps(Float64))

        @test actual_liability == expected.liability
        @test actual_coefficients == expected.coefficients
        @test actual_mu == expected.mu
        @test actual_pi isa AbstractVector
        @test actual_pi == expected_pi
    end

    @testset "single-trait annotated BayesC uses coordinate probit update with shrunken slopes" begin
        geno = get_genotypes(
            DataFrame(ID=["a1", "a2", "a3"], m1=[0.0, 1.0, 2.0]),
            1.0;
            method="BayesC",
            quality_control=false,
        )
        design_matrix = [
            1.0 0.0
            1.0 1.0
            1.0 2.0
        ]
        initial_coefficients = [-0.4, 0.8]
        geno.δ = [Float64[0.0, 1.0, 0.0]]
        geno.π = fill(0.5, 3)
        geno.annotations = JWAS.MarkerAnnotations(design_matrix; variance=0.25)
        geno.annotations.coefficients .= initial_coefficients
        geno.annotations.mu .= geno.annotations.design_matrix * geno.annotations.coefficients

        Random.seed!(20260610)
        JWAS.update_marker_annotation_model!(geno)
        actual_liability = copy(geno.annotations.liability)
        actual_coefficients = copy(geno.annotations.coefficients)
        actual_variance = geno.annotations.variance
        actual_mu = copy(geno.annotations.mu)
        actual_pi = copy(geno.π)

        expected = JWAS.MarkerAnnotations(design_matrix; variance=0.25)
        expected.coefficients .= initial_coefficients
        expected.mu .= expected.design_matrix * expected.coefficients
        Random.seed!(20260610)
        JWAS.annotation_binary_bounds!(expected.lower_bound, expected.upper_bound, geno.δ[1])
        JWAS.sample_binary_annotation_liabilities!(
            expected.liability,
            expected.mu,
            expected.lower_bound,
            expected.upper_bound,
            geno.δ[1];
            latent_sd=1.0,
        )
        latent_residual = expected.liability .- expected.mu
        JWAS.gibbs_update_binary_probit_annotation_coefficients!(
            expected.coefficients,
            expected.design_matrix,
            latent_residual,
            expected.variance,
        )
        expected_variance = (sum(abs2, view(expected.coefficients, 2:length(expected.coefficients))) + 2.0) /
                            rand(Chisq(length(expected.coefficients) + 1.0))
        expected.mu .= expected.design_matrix * expected.coefficients
        expected_pi = clamp.(1 .- cdf.(Normal(), expected.mu), eps(Float64), 1 - eps(Float64))

        @test actual_liability == expected.liability
        @test actual_coefficients == expected.coefficients
        @test actual_variance == expected_variance
        @test actual_mu == expected.mu
        @test actual_pi == expected_pi
    end

    @testset "single-trait annotated BayesC leaves intercept-only annotation variance unchanged" begin
        geno = get_genotypes(
            DataFrame(ID=["a1", "a2"], m1=[0.0, 1.0]),
            1.0;
            method="BayesC",
            quality_control=false,
        )
        geno.δ = [Float64[0.0]]
        geno.π = fill(0.5, 1)
        geno.annotations = JWAS.MarkerAnnotations(reshape([1.0], 1, 1); variance=0.25)

        Random.seed!(20260611)
        JWAS.update_marker_annotation_model!(geno)

        @test geno.annotations.variance == 0.25
    end

    @testset "genetic-to-marker variance setup accepts marker-level BayesC priors" begin
        geno = get_genotypes(
            DataFrame(
                ID=["a1", "a2", "a3"],
                m1=[0.0, 1.0, 2.0],
                m2=[1.0, 1.0, 0.0],
                m3=[2.0, 1.0, 1.0],
            ),
            2.5;
            method="BayesC",
            Pi=0.3,
            annotations=reshape([0.0, 1.0, 0.5], 3, 1),
            quality_control=false,
        )

        JWAS.genetic2marker(geno, geno.π)

        expected = geno.genetic_variance.val / ((1 - 0.3) * geno.sum2pq)
        @test geno.G.val ≈ expected atol=1e-6 rtol=1e-6
    end

    @testset "BayesABC rejects mismatched pi vector length" begin
        xArray = [Float64[1.0, 0.0], Float64[0.0, 1.0]]
        xRinvArray = copy(xArray)
        xpRinvx = Float64[1.0, 1.0]
        yCorr = Float64[0.2, -0.1]
        α = zeros(Float64, 2)
        β = zeros(Float64, 2)
        δ = ones(Float64, 2)
        err = nothing
        try
            JWAS.BayesABC!(xArray, xRinvArray, xpRinvx, yCorr, α, β, δ, 1.0, ones(Float64, 2), Float64[0.5])
        catch e
            err = e
        end
        @test err isa ErrorException
        @test occursin("length", sprint(showerror, err))
        @test occursin("pi", sprint(showerror, err))
    end

    @testset "initializes dense 2-trait annotated BayesC state from a joint Pi prior" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.20,
            [0.0, 1.0] => 0.15,
            [1.0, 1.0] => 0.20,
        )

        global annotated_mt_setup = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
        )
        model = build_model(
            "y1 = intercept + annotated_mt_setup\ny2 = intercept + annotated_mt_setup",
            [1.0 0.2; 0.2 1.0],
        )
        ann = model.M[1].annotations

        @test model.M[1].π isa AbstractDict
        @test ann !== false
        @test ann.nsteps == 3
        @test ann.nclasses == 4
        @test size(ann.coefficients) == (size(annotations, 2) + 1, 3)
        @test size(ann.snp_pi) == (model.M[1].nMarkers, 4)
        @test ann.coefficients[1, :] ≈ quantile.(Normal(), [0.55, 0.20 / 0.55, 0.20 / 0.35])
        @test all(iszero, ann.coefficients[2:end, :])
        @test ann.mu ≈ ann.design_matrix * ann.coefficients
        @test ann.snp_pi == repeat(ann.snp_pi[1:1, :], model.M[1].nMarkers, 1)
        @test ann.snp_pi[1, :] ≈ [0.45, 0.20, 0.15, 0.20] atol=1e-12 rtol=1e-12
    end

    @testset "two-trait BayesC starts from one coherent probit state" begin
        target = [0.94, 0.03, 0.02, 0.01]
        annotations = reshape([0., 1., 1., 0., 0.5], 5, 1)
        phenotypes_mt = DataFrame(ID=copy(phenotypes.ID), y1=copy(phenotypes.y1),
                                  y2=Float32.(coalesce.(phenotypes.y1, 0.0)))
        for pi in (JWAS.annotated_bayesc_mt_pi_dict(target), 0.0), blocks in (false, [1, 3])
            global annotated_mt_probit = get_genotypes(
                genofile, [1.0 0.0; 0.0 1.0]; separator=',', method="BayesC",
                quality_control=false, annotations, Pi=pi, estimate_variance=false)
            model = build_model("y1 = intercept + annotated_mt_probit; y2 = intercept + annotated_mt_probit",
                                [1.0 0.0; 0.0 1.0]; estimate_variance=false)
            term = only(model.M)
            ann = term.annotations
            expected = pi isa AbstractDict ? target : [0., 0., 0., 1.]
            @test all(isfinite, ann.coefficients)
            @test all(iszero, ann.coefficients[2:end, :])
            @test ann.mu == ann.design_matrix * ann.coefficients
            if pi isa AbstractDict
                @test cdf.(Normal(), ann.coefficients[1, :]) ≈ [0.06, 1/6, 0.6]
            else
                @test iszero(ann.coefficients[1, 3])
            end
            @test all(>(0), ann.snp_pi)
            @test all(row -> isapprox(row, expected; atol=1e-14), eachrow(ann.snp_pi))
            @test JWAS.annotated_bayesc_mt_row_from_dict(term.π) == ann.snp_pi[1, :]
            initial = copy(ann.snp_pi)
            JWAS.rebuild_bayesc_mt_tree_probabilities!(ann)
            @test initial == ann.snp_pi
            @test isnothing(multitrait_bayesc_annotation_error(model, phenotypes_mt; fast_blocks=blocks))
            @test all(isfinite, ann.coefficients)
            @test all(isfinite, ann.snp_pi)
        end
    end

    @testset "validates the original annotated two-trait BayesC Pi at model setup" begin
        function build_joint_prior(pi)
            global annotated_mt_prior = get_genotypes(
                genofile, [1.0 0.3; 0.3 1.0]; separator=',', method="BayesC",
                quality_control=false, annotations=reshape([0., 1., 1., 0., 0.5], 5, 1), Pi=pi)
            model = build_model("y1 = intercept + annotated_mt_prior\ny2 = intercept + annotated_mt_prior",
                                [1.0 0.2; 0.2 1.0])
            return only(model.M).annotations.snp_pi[1, :]
        end

        @test build_joint_prior(Dict([1, 1] => 1)) ≈ [0, 0, 0, 1] atol=1e-14
        @test build_joint_prior(Dict([1, 1] => 0.125f0, [0, 1] => 0.25f0,
                                     [1, 0] => 0.0f0, [0, 0] => 0.625f0)) ≈ [0.625, 0, 0.25, 0.125] atol=1e-14

        @test_throws r"Pi state" build_joint_prior(Dict([0.6, 0.0] => 0.25, [1.0, 1.0] => 0.75))
        for state in ([0.4, 0.0], [1], [0, 0, 1], [-0.0, 1.0], [NaN, 1.0], [1.0, Inf],
                      [0, 2], [prevfloat(big(1.0)), 0], ["0", "1"], (0, 1))
            @test_throws ArgumentError JWAS.annotated_bayesc_mt_state_index(state)
        end
        # IdDict can carry two distinct vectors representing the same state.
        duplicate = IdDict([0, 0] => 0.0, [0, 0] => 0.0, [1, 1] => 1.0)
        @test_throws r"Duplicate.*Pi state" build_joint_prior(duplicate)

        @test_throws r"Pi probab" build_joint_prior(Dict(
            [0, 0] => 0.8, [1, 0] => -0.1, [0, 1] => 0.1, [1, 1] => 0.2))
        for prob in (Inf, -Inf, NaN, nextfloat(big(1.0)), "1", missing)
            @test_throws ArgumentError JWAS.annotated_bayesc_mt_row_from_dict(Dict([1, 1] => prob))
        end
        @test_throws ArgumentError JWAS.validate_bayesc_mt_start_row([-0.1, 0.01, 0.05, 1.04])
        @test_throws ArgumentError JWAS.validate_bayesc_mt_start_row([0.1, 0.2, 0.3, 0.5])
        @test_throws r"sum to one" build_joint_prior(Dict([0, 0] => 0.4, [1, 1] => 0.5))
        for (state, missing_trait) in (([0, 1], 1), ([1, 0], 2))
            pi = Dict([0, 0] => 0.5, state => 0.5)
            @test_throws "trait $missing_trait = 0.0" build_joint_prior(pi)
            @test pi == Dict([0, 0] => 0.5, state => 0.5)
        end
    end

    @testset "stores explicit multi-trait sampler selection on annotated BayesC genotypes" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.20,
            [0.0, 1.0] => 0.15,
            [1.0, 1.0] => 0.20,
        )

        geno = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
            multi_trait_sampler=:II,
        )

        @test geno.multi_trait_sampler == :II
    end

    @testset "defaults annotated multi-trait BayesC sampler to I and preserves explicit auto" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.20,
            [0.0, 1.0] => 0.15,
            [1.0, 1.0] => 0.20,
        )

        geno_default = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
        )
        geno_auto = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
            multi_trait_sampler=:auto,
        )

        @test geno_default.multi_trait_sampler == :I
        @test geno_auto.multi_trait_sampler == :auto
    end

    @testset "rejects explicit multi-trait sampler overrides in single-trait BayesC builds" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]

        global annotated_singletrait_sampler_override = get_genotypes(
            genofile,
            1.0;
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            multi_trait_sampler=:II,
        )

        err = try
            build_model("y1 = intercept + annotated_singletrait_sampler_override", 1.0)
            nothing
        catch exc
            exc
        end

        @test err isa ErrorException
        @test occursin("multi-trait BayesC", sprint(showerror, err))
    end

    @testset "accepts explicit auto on single-trait BayesC builds and runs" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]

        global annotated_singletrait_sampler_auto = get_genotypes(
            genofile,
            1.0;
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            multi_trait_sampler=:auto,
        )

        model = build_model("y1 = intercept + annotated_singletrait_sampler_auto", 1.0)
        err = multitrait_bayesc_annotation_error(model, phenotypes)

        @test err === nothing
    end

    @testset "rejects annotated multi-trait BayesC models with trait counts other than 2" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.20,
            [0.0, 1.0] => 0.15,
            [1.0, 1.0] => 0.20,
        )

        global annotated_mt_three_trait = get_genotypes(
            genofile,
            [1.0 0.3 0.1; 0.3 1.0 0.2; 0.1 0.2 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
        )

        err = try
            build_model(
                "y1 = intercept + annotated_mt_three_trait\n" *
                "y2 = intercept + annotated_mt_three_trait\n" *
                "y3 = intercept + annotated_mt_three_trait",
                [1.0 0.1 0.0; 0.1 1.0 0.2; 0.0 0.2 1.0],
            )
            nothing
        catch exc
            exc
        end

        @test err isa ErrorException
        @test occursin("supports exactly 2 traits", sprint(showerror, err))
    end

    @testset "rejects annotated 2-trait BayesC startup priors without shared-state mass" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.35,
            [0.0, 1.0] => 0.20,
            [1.0, 1.0] => 0.00,
        )

        global annotated_mt_zero_shared = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
        )

        err = try
            build_model(
                "y1 = intercept + annotated_mt_zero_shared\ny2 = intercept + annotated_mt_zero_shared",
                [1.0 0.2; 0.2 1.0],
            )
            nothing
        catch exc
            exc
        end

        @test err isa ErrorException
        message = sprint(showerror, err)
        @test occursin("shared state 11 = 0.0", message)
        @test occursin("trait 1 = 0.35", message)
        @test occursin("trait 2 = 0.2", message)
        @test occursin("Omit Pi", message)
        @test occursin("sum to one", message)
    end

    @testset "rebuilds annotated BayesC state when the same genotype object is reused across trait counts" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]

        global annotated_mt_reuse = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
        )

        model_mt = build_model(
            "y1 = intercept + annotated_mt_reuse\ny2 = intercept + annotated_mt_reuse",
            [1.0 0.2; 0.2 1.0],
        )
        ann_mt = model_mt.M[1].annotations
        @test ann_mt.nsteps == 3
        @test ann_mt.nclasses == 4
        @test size(ann_mt.snp_pi) == (model_mt.M[1].nMarkers, 4)
        @test model_mt.M[1].π isa AbstractDict

        model_st = build_model("y1 = intercept + annotated_mt_reuse", 1.0)
        ann_st = model_st.M[1].annotations
        @test ann_st.nsteps == 1
        @test ann_st.nclasses == 2
        @test size(ann_st.coefficients) == (size(annotations, 2) + 1,)
        @test ann_st.snp_pi === false
        @test model_st.M[1].π isa AbstractVector
        @test length(model_st.M[1].π) == model_st.M[1].nMarkers
        @test all(model_st.M[1].π .≈ 0.95)
    end

    @testset "rejects reusing a joint-Pi annotated BayesC genotype in a single-trait build" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.20,
            [0.0, 1.0] => 0.15,
            [1.0, 1.0] => 0.20,
        )

        global annotated_mt_joint_reuse = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
        )

        model_mt = build_model(
            "y1 = intercept + annotated_mt_joint_reuse\ny2 = intercept + annotated_mt_joint_reuse",
            [1.0 0.2; 0.2 1.0],
        )
        @test model_mt.M[1].annotations.nsteps == 3

        err = try
            build_model("y1 = intercept + annotated_mt_joint_reuse", 1.0)
            nothing
        catch exc
            exc
        end

        @test err isa ErrorException
        @test occursin("joint Pi", sprint(showerror, err))
        @test occursin("single-trait", sprint(showerror, err))
    end

    @testset "rejects unsupported 2-trait annotated BayesC runtime modes explicitly" begin
        annotations = [
            0.0 1.0
            1.0 0.0
            1.0 1.0
            0.0 0.0
            0.5 0.5
        ]
        start_pi = Dict(
            [0.0, 0.0] => 0.45,
            [1.0, 0.0] => 0.20,
            [0.0, 1.0] => 0.15,
            [1.0, 1.0] => 0.20,
        )
        phenotypes_mt = DataFrame(
            ID=copy(phenotypes.ID),
            y1=copy(phenotypes.y1),
            y2=Float32.(coalesce.(phenotypes.y1, 0.0)),
        )

        global annotated_mt_constraint = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
            constraint=true,
        )
        model_constraint = build_model(
            "y1 = intercept + annotated_mt_constraint\ny2 = intercept + annotated_mt_constraint",
            [1.0 0.2; 0.2 1.0],
        )
        err_constraint = multitrait_bayesc_annotation_error(model_constraint, phenotypes_mt)
        @test err_constraint isa Exception
        @test occursin("constraint=false", sprint(showerror, err_constraint))

        global annotated_mt_fastblocks = get_genotypes(
            genofile,
            [1.0 0.3; 0.3 1.0];
            separator=',',
            method="BayesC",
            quality_control=false,
            annotations=annotations,
            Pi=start_pi,
        )
        model_fastblocks = build_model(
            "y1 = intercept + annotated_mt_fastblocks\ny2 = intercept + annotated_mt_fastblocks",
            [1.0 0.2; 0.2 1.0],
        )
        output_fastblocks = runMCMC(
            model_fastblocks,
            phenotypes_mt;
            chain_length=10,
            burnin=0,
            output_samples_frequency=5,
            output_folder="test_mt_annotated_bayesc_fastblocks",
            seed=2026,
            outputEBV=false,
            output_heritability=false,
            printout_model_info=false,
            fast_blocks=true,
        )
        @test haskey(output_fastblocks, "annotation coefficients annotated_mt_fastblocks")
        @test haskey(output_fastblocks, "pi_annotated_mt_fastblocks")
        isdir("test_mt_annotated_bayesc_fastblocks") && rm("test_mt_annotated_bayesc_fastblocks", recursive=true, force=true)

        mktempdir() do tmpdir
            cd(tmpdir) do
                open("annotated_mt_stream.csv", "w") do io
                    println(io, "ID,m1,m2,m3,m4,m5")
                    println(io, "a1,0,1,2,0,1")
                    println(io, "a2,1,0,1,2,0")
                    println(io, "a3,2,1,0,1,2")
                    println(io, "a4,0,2,1,0,1")
                end
                prefix = JWAS.prepare_streaming_genotypes(
                    "annotated_mt_stream.csv";
                    separator=',',
                    header=true,
                    quality_control=false,
                    center=true,
                )
                global annotated_mt_stream = get_genotypes(
                    prefix,
                    [1.0 0.3; 0.3 1.0];
                    method="BayesC",
                    storage=:stream,
                    annotations=annotations,
                    Pi=start_pi,
                )
                phenotypes_stream = DataFrame(
                    ID=["a1", "a2", "a3", "a4"],
                    y1=Float32[1.0, -0.2, 0.5, -0.8],
                    y2=Float32[0.6, -0.1, 0.1, -0.4],
                )
                model_stream = build_model(
                    "y1 = intercept + annotated_mt_stream\ny2 = intercept + annotated_mt_stream",
                    [1.0 0.2; 0.2 1.0],
                )
                err_stream = try
                    multitrait_bayesc_annotation_error(model_stream, reverse(phenotypes_stream))
                finally
                    JWAS.close_streaming_backend!(annotated_mt_stream.stream_backend)
                end
                @test err_stream isa Exception
                @test occursin("exact genotype/phenotype ID match and order", sprint(showerror, err_stream))
            end
        end
    end
end

@testset "Standard BayesC preserves scalar pi output" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])

    mktempdir() do tmpdir
        cd(tmpdir) do
            global plain_geno = get_genotypes(
                genofile, 1.0;
                separator=',',
                method="BayesC",
                quality_control=false,
            )
            local model = build_model("y1 = intercept + plain_geno", 1.0)
            local output = runMCMC(
                model,
                phenotypes,
                chain_length=12,
                burnin=2,
                output_samples_frequency=1,
                printout_frequency=99,
                outputEBV=false,
                output_heritability=false,
                seed=2026,
            )

            @test model.M[1].π isa AbstractVector
            @test nrow(output["pi_plain_geno"]) == 1
            @test output["pi_plain_geno"][1, :π] == "π"

            pi_sample_lines = filter(!isempty, readlines(joinpath("results", "MCMC_samples_pi_plain_geno.txt")))
            @test length(pi_sample_lines) == 10
        end
    end
end

@testset "Annotated BayesC dense run" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])
    annotations = [
        0.0 1.0
        1.0 0.0
        1.0 1.0
        0.0 0.0
        0.5 0.5
    ]

    mktempdir() do tmpdir
        cd(tmpdir) do
            global annotated_geno = get_genotypes(
                genofile, 1.0;
                separator=',',
                method="BayesC",
                quality_control=false,
                annotations=annotations,
            )
            local model = build_model("y1 = intercept + annotated_geno", 1.0)
            local output = runMCMC(
                model,
                phenotypes,
                chain_length=30,
                burnin=10,
                output_samples_frequency=10,
                printout_frequency=31,
                seed=2026,
            )

            @test model.M[1].π isa AbstractVector
            @test length(model.M[1].π) == model.M[1].nMarkers
            @test haskey(output, "annotation coefficients annotated_geno")
            @test nrow(output["annotation coefficients annotated_geno"]) == size(annotations, 2) + 1

            summary_text = mktemp() do path, io
                redirect_stdout(io) do
                    describe(model)
                end
                flush(io)
                seekstart(io)
                read(io, String)
            end
            @test occursin("π_j (min/mean/max)", summary_text)
            @test !occursin(r"π\s+\[", summary_text)
        end
    end
end

@testset "Annotated BayesC fast_blocks run" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])
    annotations = [
        0.0 1.0
        1.0 0.0
        1.0 1.0
        0.0 0.0
        0.5 0.5
    ]

    mktempdir() do tmpdir
        cd(tmpdir) do
            global annotated_blocks = get_genotypes(
                genofile, 1.0;
                separator=',',
                method="BayesC",
                quality_control=false,
                annotations=annotations,
            )
            local model = build_model("y1 = intercept + annotated_blocks", 1.0)
            local output = runMCMC(
                model,
                phenotypes,
                chain_length=30,
                burnin=10,
                output_samples_frequency=5,
                printout_frequency=31,
                seed=2026,
                fast_blocks=true,
            )

            @test model.M[1].π isa AbstractVector
            @test length(model.M[1].π) == model.M[1].nMarkers
            @test haskey(output, "annotation coefficients annotated_blocks")
            @test nrow(output["annotation coefficients annotated_blocks"]) == size(annotations, 2) + 1
        end
    end
end

@testset "Annotated BayesC independent fast_blocks run" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])
    annotations = [
        0.0 1.0
        1.0 0.0
        1.0 1.0
        0.0 0.0
        0.5 0.5
    ]

    mktempdir() do tmpdir
        cd(tmpdir) do
            global annotated_blocks_independent = get_genotypes(
                genofile, 1.0;
                separator=',',
                method="BayesC",
                quality_control=false,
                annotations=annotations,
            )
            local model = build_model("y1 = intercept + annotated_blocks_independent", 1.0)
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

            @test model.MCMCinfo.independent_blocks == true
            @test model.MCMCinfo.fast_blocks == [1, 3, 5]
            @test model.M[1].π isa AbstractVector
            @test length(model.M[1].π) == model.M[1].nMarkers
            @test haskey(output, "annotation coefficients annotated_blocks_independent")
            @test nrow(output["annotation coefficients annotated_blocks_independent"]) == size(annotations, 2) + 1
        end
    end
end

if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
    Metal.functional() || error("RUN_METAL_TESTS requires a functional Metal device.")
end

function normalize_annotation_test_marker(id)
    key = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
    return occursin(r"^[+-]?\d+(?:\.0+)?$", key) ? string(parse(Int, first(split(key, '.')))) : key
end

function join_annotated_backend_markers(left, right, expected)
    left, right = copy(left), copy(right)
    for markers in (left, right)
        markers.Marker_ID = normalize_annotation_test_marker.(markers.Marker_ID)
        @test nrow(markers) == length(expected)
        @test allunique(markers.Marker_ID)
        @test Set(markers.Marker_ID) == Set(expected)
    end
    joined = innerjoin(left, right; on=:Marker_ID, makeunique=true, validate=(true, true))
    @test nrow(joined) == length(expected)
    @test Set(joined.Marker_ID) == Set(expected)
    for marker in expected[[1, cld(length(expected), 2), end]]
        row = only(eachrow(filter(:Marker_ID => ==(marker), joined)))
        @test row.Estimate == only(left.Estimate[left.Marker_ID .== marker])
        @test row.Estimate_1 == only(right.Estimate[right.Marker_ID .== marker])
    end
    return joined
end

@testset "Annotated BayesC across dense and packed backends" begin
    mktempdir() do tmpdir
        rng = MersenneTwister(20261209)
        n, p = 17, 11
        balanced = [fill(0, 8); 1; fill(2, 8)]
        calls = hcat([shuffle(rng, balanced) for _ in 1:p]...)
        calls[:, 2] = calls[:, 1]
        calls[:, 4] .= 1 # QC must retain annotation and marker alignment after a drop.
        calls[findfirst(==(1), calls[:, end]), end] = 9
        ids = ["animal$i" for i in 1:n]
        marker_ids = ["snp8", "200", "snp2", "fixed", "-7", "snp6", "2", "snp5", "snp10", "snp1", "snp7"]
        selected = [1:3; 5:p]
        expected = marker_ids[selected]
        genotype_file = joinpath(tmpdir, "genotypes.csv")
        open(genotype_file, "w") do io
            println(io, join(["ID"; marker_ids], ','))
            for i in 1:n
                println(io, ids[i], ',', join(view(calls, i, :), ','))
            end
        end
        prefix = prepare_streaming_genotypes(genotype_file; output_prefix=joinpath(tmpdir, "packed"), MAF=0.0)
        y = 0.4f0 .* calls[:, 1] .- 0.3f0 .* calls[:, 5] .+ 0.2f0 .* randn(rng, Float32, n)
        phenotypes = DataFrame(ID=ids, y=y)
        annotations = hcat(isodd.(1:p), cos.(1:p))
        start_pi = collect(range(0.3, 0.65; length=length(expected)))
        compute_backends = get(ENV, "RUN_METAL_TESTS", "false") == "true" ? (:cpu, :metal) : (:cpu,)
        chain_length, burnin, frequency = 24, 4, 2

        function fit(storage, compute, fast_blocks, seed, folder)
            source = storage == :stream ? prefix : genotype_file
            global annotated_backend_genotypes = get_genotypes(
                source, 0.04; method="BayesC", storage, annotations, Pi=start_pi,
                G_is_marker_variance=true, estimate_variance=false, MAF=0.0)
            try
                model = build_model("y = intercept + annotated_backend_genotypes", 0.8; estimate_variance=false)
                geno = only(model.M)
                output = runMCMC(
                    model, copy(phenotypes); seed, fast_blocks, packed_compute=compute, packed_block_size=4,
                    chain_length, burnin, output_samples_frequency=frequency, output_folder=folder,
                    outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                    printout_model_info=false)
                @test countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) - 1 ==
                    (chain_length - burnin) ÷ frequency
                @test geno.markerID == expected
                @test geno.annotations.design_matrix[:, 2:end] == annotations[selected, :]
                @test length(geno.π) == length(expected)
                @test all(pi -> 0 < pi < 1, geno.π)
                @test geno.π != start_pi
                @test maximum(geno.π) - minimum(geno.π) > 1e-5
                @test all(isfinite, geno.annotations.coefficients)
                @test isfinite(geno.annotations.variance) && geno.annotations.variance > 0
                coefficients = output["annotation coefficients annotated_backend_genotypes"]
                @test coefficients.Annotation == ["Intercept", "Annotation_1", "Annotation_2"]
                @test all(isfinite, coefficients.Estimate) && all(isfinite, coefficients.SD)
                @test any(!iszero, coefficients.Estimate[2:end])
                markers = output["marker effects annotated_backend_genotypes"]
                pi_by_marker = Dict(zip(normalize_annotation_test_marker.(geno.markerID), geno.π))
                markers.Final_Pi = [pi_by_marker[normalize_annotation_test_marker(id)] for id in markers.Marker_ID]
                return (; markers, coefficients)
            finally
                if storage == :stream
                    JWAS.close_streaming_backend!(annotated_backend_genotypes.stream_backend)
                end
                global annotated_backend_genotypes = nothing
            end
        end

        for (schedule, blocks) in (("ordinary", false), ("fast", [1, 4, 8])), seed in (73, 314)
            @testset "$schedule, seed=$seed" begin
                dense = fit(:dense, :cpu, blocks, seed, joinpath(tmpdir, "dense-$schedule-$seed"))
                for compute in compute_backends
                    @testset "packed $compute" begin
                        packed = fit(:stream, compute, blocks, seed, joinpath(tmpdir, "$compute-$schedule-$seed"))
                        joined = join_annotated_backend_markers(dense.markers, packed.markers, expected)
                        @test all(isfinite, joined.Estimate)
                        @test all(isfinite, joined.SD)
                        @test joined.Estimate ≈ joined.Estimate_1 atol=5e-5 rtol=1e-4
                        @test joined.SD ≈ joined.SD_1 atol=5e-5 rtol=1e-4
                        @test joined.Model_Frequency ≈ joined.Model_Frequency_1 atol=1e-6
                        @test dense.coefficients.Estimate ≈ packed.coefficients.Estimate atol=5e-5 rtol=1e-4
                        @test joined.Final_Pi ≈ joined.Final_Pi_1 atol=5e-5 rtol=1e-4
                    end
                end
            end
        end
    end
end
