# Unit tests for multi-trait MCMC with different Bayesian methods
using Test, JWAS, DataFrames, CSV, JWAS.Datasets
using LinearAlgebra
using Random

@testset "Multi-trait missing phenotypes with fixed residual covariance" begin
    # Both Gaussian posterior calculations condition on the marker being active on both traits.
    @testset "One-marker posterior with an intercept" begin
        mktempdir() do tmpdir
            calls = reshape(Float32[0, 2, 2, 2], :, 1)
            covariance = [1.0 0.0; 0.0 1.0]
            global fixed_residual_geno = get_genotypes(
                calls, covariance; method="BayesC", center=false, quality_control=false,
                G_is_marker_variance=true, estimate_variance=false, Pi=0.0, estimatePi=false,
            )
            data = DataFrame(ID=string.(1:4), y1=zeros(4), y2=[0.0, 0.0, missing, missing])
            model = build_model("y1 = intercept + fixed_residual_geno; y2 = intercept + fixed_residual_geno",
                                covariance; estimate_variance=false)
            output = runMCMC(model, data; chain_length=70_000, burnin=10_000,
                             output_samples_frequency=10, seed=7,
                             output_folder=joinpath(tmpdir, "results"), outputEBV=false,
                             output_heritability=false, output_marker_effect_samples=false)
            markers = output["marker effects fixed_residual_geno"]
            @test nrow(markers) == 2
            marker = only(eachrow(filter(row -> row.Trait == "y2" && string(row.Marker_ID) == "1", markers)))
            # Removing the flat intercept leaves observed dosages of -1 and 1.
            @test marker.Estimate ≈ 0 atol=0.05
            @test marker.SD^2 ≈ 1/3 atol=0.05
        end
    end

    @testset "Posterior with a fixed covariate and random effect" begin
        mktempdir() do tmpdir
            calls = [0, 0, 2, 1, 2, 1, 1, 2]
            data = DataFrame(ID=string.(eachindex(calls)),
                             age=[-1, 0, 1, 2, 5, 6, 7, 8],
                             litter=repeat(["A", "B"], 4),
                             y1=[-1.1, missing, 0.5, 2.4, 0.0, 1.2, 1.3, 2.8],
                             y2=[1.0, 0.2, 2.1, 1.6, missing, missing, missing, missing])
            residual_cov = [0.9 0.25; 0.25 1.2]
            group_cov = [0.5 0.12; 0.12 0.7]
            marker_cov = [0.8 0.1; 0.1 1.1]

            # Derive the Gaussian posterior directly from observed responses.
            n = nrow(data)
            trait_design = hcat(ones(n), data.age, data.litter .== "A", data.litter .== "B", calls)
            design = kron(Matrix{Float64}(I, 2, 2), trait_design)
            response = vcat(data.y1, data.y2)
            observed = .!ismissing.(response)
            observed_design = design[observed, :]
            observed_cov = kron(residual_cov, Matrix{Float64}(I, n, n))[observed, observed]
            prior_precision = zeros(10, 10)
            for indices in ([3, 8], [4, 9])
                prior_precision[indices, indices] = inv(group_cov)
            end
            marker_indices = [5, 10]
            prior_precision[marker_indices, marker_indices] = inv(marker_cov)
            posterior_precision = Symmetric(observed_design' * (observed_cov \ observed_design) + prior_precision)
            posterior_mean = posterior_precision \ (observed_design' * (observed_cov \ Float64.(response[observed])))
            posterior_variance = diag(inv(posterior_precision))

            csv_path = joinpath(tmpdir, "genotypes.csv")
            CSV.write(csv_path, DataFrame(ID=data.ID, snp1=calls))
            packed_path = JWAS.prepare_streaming_genotypes(csv_path;
                output_prefix=joinpath(tmpdir, "packed"), center=false, quality_control=false)
            for (source, storage) in ((csv_path, :dense), (packed_path, :stream))
                @testset "$storage storage" begin
                    global fixed_mixed_geno = get_genotypes(
                        source, marker_cov; method="BayesC", storage, center=false, quality_control=false,
                        G_is_marker_variance=true, estimate_variance=false, Pi=0.0, estimatePi=false,
                    )
                    try
                        model = build_model("y1 = intercept + age + litter + fixed_mixed_geno; " *
                                            "y2 = intercept + age + litter + fixed_mixed_geno",
                                            residual_cov; estimate_variance=false)
                        set_covariate(model, "age")
                        set_random(model, "litter", group_cov; estimate_variance=false)
                        output = runMCMC(model, data; chain_length=60_000, burnin=10_000,
                                         output_samples_frequency=5, seed=13,
                                         output_folder=joinpath(tmpdir, string(storage)), outputEBV=false,
                                         output_heritability=false, output_marker_effect_samples=false)
                        markers = output["marker effects fixed_mixed_geno"]
                        @test nrow(markers) == 2
                        for (trait, index) in zip(("y1", "y2"), marker_indices)
                            marker = only(eachrow(filter(row -> row.Trait == trait &&
                                                         row.Marker_ID == "snp1", markers)))
                            @test marker.Estimate ≈ posterior_mean[index] atol=0.08
                            @test marker.SD^2 ≈ posterior_variance[index] atol=0.08
                        end
                        locations = output["location parameters"]
                        for (trait, offset) in (("y1", 0), ("y2", 5))
                            for (effect, level, column) in (("age", "age", 2), ("litter", "A", 3), ("litter", "B", 4))
                                location = only(eachrow(filter(row -> row.Trait == trait &&
                                    row.Effect == effect && row.Level == level, locations)))
                                @test location.Estimate ≈ posterior_mean[offset+column] atol=0.08
                                @test location.SD^2 ≈ posterior_variance[offset+column] atol=0.08
                            end
                        end
                    finally
                        if storage === :stream
                            JWAS.close_streaming_backend!(fixed_mixed_geno.stream_backend)
                        end
                    end
                end
            end
        end
    end
end

function exact_mt_bayesc_state_probs(x::AbstractVector,
                                     y_by_trait::AbstractVector,
                                     vare::AbstractMatrix,
                                     var_effect::AbstractMatrix,
                                     prior,
                                     state_labels::AbstractVector)
    xp = dot(x, x)
    Rinv = inv(vare)
    Ginv = inv(var_effect)
    w = [dot(x, y_trait) for y_trait in y_by_trait]
    log_delta = zeros(Float64, length(state_labels))

    for (idx, state) in enumerate(state_labels)
        D = diagm(state)
        lhs = D * Rinv * D * xp + Ginv
        rhs = (Rinv * D)' * w
        ghat = lhs \ rhs
        log_delta[idx] = -0.5 * (log(det(lhs)) - dot(rhs, ghat)) + JWAS.log_prior(prior, 1, state)
    end

    log_delta .-= maximum(log_delta)
    probs = exp.(log_delta)
    probs ./= sum(probs)
    return probs
end

function empirical_mt_bayesc_state_probs(mode::Symbol,
                                         x::AbstractVector,
                                         y_by_trait::AbstractVector,
                                         vare::AbstractMatrix,
                                         var_effect::AbstractMatrix,
                                         prior,
                                         state_labels::AbstractVector;
                                         niter::Int=20_000,
                                         burnin::Int=3_000)
    xArray = [collect(x)]
    xRinvArray = [collect(x)]
    xpRinvx = [dot(x, x)]
    beta = [zeros(1), zeros(1)]
    delta = [zeros(1), zeros(1)]
    alpha = [zeros(1), zeros(1)]
    # With one marker and alpha initialized at zero, ycorr starts at y - x * alpha = y.
    wArray = [collect(y_trait) for y_trait in y_by_trait]
    counts = zeros(Float64, length(state_labels))

    for iter in 1:niter
        if mode == :I
            JWAS._MTBayesABC_samplerI!(xArray, xRinvArray, xpRinvx, wArray, beta, delta, alpha, vare, [var_effect], prior)
        elseif mode == :II
            JWAS._MTBayesABC_samplerII!(xArray, xRinvArray, xpRinvx, wArray, beta, delta, alpha, vare, [var_effect], state_labels, prior)
        else
            error("mode must be :I or :II")
        end

        if iter > burnin
            state = [delta[1][1], delta[2][1]]
            counts[JWAS.annotated_bayesc_mt_state_index(state)] += 1
        end
    end

    counts ./= sum(counts)
    return counts
end

function empirical_mt_bayesc_block_state_probs(x::AbstractVector,
                                               y_by_trait::AbstractVector,
                                               vare::AbstractMatrix,
                                               var_effect::AbstractMatrix,
                                               prior,
                                               state_labels::AbstractVector;
                                               niter::Int=20_000,
                                               burnin::Int=3_000)
    X = reshape(collect(x), :, 1)
    XArray = [X]
    xpRinvx = [dot(x, x)]
    XpRinvX = [X' * X]
    beta = [zeros(1), zeros(1)]
    delta = [zeros(1), zeros(1)]
    alpha = [zeros(1), zeros(1)]
    wArray = [collect(y_trait) for y_trait in y_by_trait]
    counts = zeros(Float64, length(state_labels))
    Rinvw = ones(Float64, length(x))

    for iter in 1:niter
        JWAS._MTBayesABC_block_samplerII!(XArray, xpRinvx, X, XpRinvX,
                                          wArray, beta, delta, alpha,
                                          vare, [var_effect], state_labels,
                                          prior, Rinvw)
        if iter > burnin
            state = [delta[1][1], delta[2][1]]
            counts[JWAS.annotated_bayesc_mt_state_index(state)] += 1
        end
    end

    counts ./= sum(counts)
    return counts
end

phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
pedfile = Datasets.dataset("pedigree.txt", dataset_name="demo_7animals")
phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])

R = [1.0 0.5; 0.5 1.0]

@testset "multi-trait BayesR trait class conditionals" begin
    vare = [1.0 0.2; 0.2 1.2]
    G = [0.8 0.25; 0.25 0.9]
    Rinv = inv(vare)
    Ginv = inv(G)
    w = [0.4, -0.2]
    beta = [0.3, -0.1]
    delta = [2, 1]
    prior_row = fill(1 / 16, 16)

    logw, means, vars = JWAS.mt_bayesr_trait_class_conditionals(
        1, 1, w, beta, delta, 1.7, Rinv, Ginv, prior_row, JWAS.BAYESR_GAMMA,
    )

    @test length(logw) == 4
    @test vars[1] ≈ 1 / Ginv[1, 1]
    @test means[1] ≈ -Ginv[1, 2] * beta[2] / Ginv[1, 1]
    @test all(isfinite, logw)
end

@testset "Multi-trait BayesC" begin
    G = [1.0 0.5; 0.5 1.0]
    global geno = get_genotypes(genofile, G, separator=',', method="BayesC")
    model = build_model("y1 = intercept + geno\ny2 = intercept + geno", R)

    output = runMCMC(model, phenotypes,
                    chain_length=100,
                    burnin=20,
                    output_samples_frequency=10,
                    output_folder="test_mt_bayesc",
                    seed=123)

    @test haskey(output, "location parameters")
    @test haskey(output, "residual variance")
    @test haskey(output, "marker effects geno")
    @test size(output["residual variance"], 1) == 4  # 2x2 covariance flattened
    isdir("test_mt_bayesc") && rm("test_mt_bayesc", recursive=true, force=true)
end

@testset "Multi-trait BayesC sampler default and auto selection" begin
    G = [1.0 0.5; 0.5 1.0]
    Pi = Dict([a, b] => 0.25 for a in (0.0, 1.0) for b in (0.0, 1.0))

    geno_default = get_genotypes(genofile, G, separator=',', method="BayesC")
    geno_auto = get_genotypes(genofile, G; separator=',', method="BayesC", Pi, multi_trait_sampler=:auto)

    @test geno_default.multi_trait_sampler == :I
    @test geno_auto.multi_trait_sampler == :auto
    @test JWAS.mt_bayesc_sampler_mode(geno_auto, 2) == :I
end

@testset "Multi-trait BayesC restricted joint Pi support" begin
    mktempdir() do tmpdir
        data = DataFrame(ID=string.(1:6), y1=[0.1, 0.3, 0.5, 0.2, 0.0, 0.1],
                         y2=[0.2, 0.1, 0.2, 0.4, 0.3, 0.0])
        markers = DataFrame(ID=data.ID, snp1=[0, 1, 2, 2, 1, 0], snp2=[1, 2, 0, 1, 0, 2])
        genotype_path = joinpath(tmpdir, "genotypes.csv")
        CSV.write(genotype_path, markers)
        packed_path = JWAS.prepare_streaming_genotypes(genotype_path;
            output_prefix=joinpath(tmpdir, "packed"), center=false, quality_control=false)
        G, R = [0.15 0.05; 0.05 0.2], [1.0 0.2; 0.2 1.0]
        expected_keys = Set((trait, marker) for trait in ("y1", "y2") for marker in ("snp1", "snp2"))

        function fit_restricted_pi(source, storage, fast_blocks, Pi, sampler;
                                   starting_value=false, estimatePi=false)
            global restricted_pi_geno = get_genotypes(
                source, G; method="BayesC", storage, center=false, quality_control=false,
                G_is_marker_variance=true, estimate_variance=false, Pi, estimatePi,
                multi_trait_sampler=sampler, starting_value,
            )
            try
                model = build_model("y1 = intercept + restricted_pi_geno; y2 = intercept + restricted_pi_geno",
                                    R; estimate_variance=false)
                output = runMCMC(model, data; chain_length=300, burnin=25,
                                 output_samples_frequency=1, seed=727, fast_blocks,
                                 output_folder=tempname(tmpdir), outputEBV=false,
                                 output_heritability=false, output_marker_effect_samples=false)
                effects = output["marker effects restricted_pi_geno"]
                keys = [(string(row.Trait), strip(c -> isspace(c) || c == '"' || c == '\'',
                         string(row.Marker_ID))) for row in eachrow(effects)]
                @test nrow(effects) == length(expected_keys)
                @test allunique(keys)
                @test Set(keys) == expected_keys
                return Dict(key => (estimate=row.Estimate, frequency=row.Model_Frequency)
                            for (key, row) in zip(keys, eachrow(effects)))
            finally
                if storage === :stream
                    JWAS.close_streaming_backend!(restricted_pi_geno.stream_backend)
                end
                global restricted_pi_geno = nothing
            end
        end

        disconnected = Dict([0.0, 0.0] => 0.5, [1.0, 1.0] => 0.5)
        padded = merge(disconnected, Dict([0.0, 1.0] => 0.0, [1.0, 0.0] => 0.0))
        connected = Dict([0.0, 0.0] => 0.25, [1.0, 0.0] => 0.5, [0.0, 1.0] => 0.25)
        for (source, storage, blocks) in ((genotype_path, :dense, false), (packed_path, :stream, [1, 2]))
            @testset "$storage storage" begin
                for prior in (disconnected, padded)
                    fit_auto = fit_restricted_pi(source, storage, blocks, prior, :auto)
                    fit_joint = fit_restricted_pi(source, storage, blocks, prior, :II)
                    @test fit_auto == fit_joint
                    @test all(summary -> 0 < summary.frequency < 1, values(fit_auto))
                    @test all(marker -> fit_auto[("y1", marker)].frequency ==
                                       fit_auto[("y2", marker)].frequency, ("snp1", "snp2"))
                    @test_throws r"disconnected.*:II" fit_restricted_pi(source, storage, blocks, prior, :I)
                end

                # The all-active state is absent, but a start active only in trait 1 is valid.
                start = Float32[0.1, 0, 0, 0]
                fit_auto = fit_restricted_pi(source, storage, blocks, connected, :auto; starting_value=start)
                fit_coordinate = fit_restricted_pi(source, storage, blocks, connected, :I; starting_value=start)
                @test fit_auto == fit_coordinate
                @test all(summary -> 0 < summary.frequency < 1, values(fit_auto))
                @test all(marker -> fit_auto[("y1", marker)].frequency +
                                   fit_auto[("y2", marker)].frequency < 1, ("snp1", "snp2"))
                @test_throws r"Starting marker effects.*Pi" fit_restricted_pi(
                    source, storage, blocks, connected, :I; starting_value=Float32[0.1, 0, 0.1, 0])
            end
        end

        # Estimation can activate a supplied key that started at zero.
        estimated = Dict([0.0, 0.0] => 1.0, [1.0, 1.0] => 0.0)
        fit_auto = fit_restricted_pi(genotype_path, :dense, false, estimated, :auto; estimatePi=true)
        @test all(summary -> 0 < summary.frequency < 1, values(fit_auto))
        @test all(marker -> fit_auto[("y1", marker)].frequency ==
                           fit_auto[("y2", marker)].frequency, ("snp1", "snp2"))
        @test_throws r"disconnected.*:II" fit_restricted_pi(
            genotype_path, :dense, false, estimated, :I; estimatePi=true)

        signed_zero = Dict([-0.0, 0.0] => 0.5, [1.0, 1.0] => 0.5)
        @test_throws r"Pi state labels" fit_restricted_pi(
            genotype_path, :dense, false, signed_zero, :auto)
        @test_throws r"compares binary state labels by value" fit_restricted_pi(
            genotype_path, :dense, false, IdDict(disconnected), :auto)
    end
end

@testset "Multi-trait annotated BayesC" begin
    G = [1.0 0.5; 0.5 1.0]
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
    global annotated_mt_geno = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        annotations=annotations,
        Pi=start_pi,
    )
    model = build_model("y1 = intercept + annotated_mt_geno\ny2 = intercept + annotated_mt_geno", R)

    output = runMCMC(
        model,
        phenotypes_mt,
        chain_length=40,
        burnin=10,
        output_samples_frequency=10,
        output_folder="test_mt_annotated_bayesc",
        seed=123,
    )

    @test model.M[1].annotations !== false
    @test model.M[1].annotations.nsteps == 3
    @test size(model.M[1].annotations.snp_pi, 2) == 4
    @test haskey(output, "annotation coefficients annotated_mt_geno")
    @test haskey(output, "pi_annotated_mt_geno")
    @test nrow(output["pi_annotated_mt_geno"]) == 4
    isdir("test_mt_annotated_bayesc") && rm("test_mt_annotated_bayesc", recursive=true, force=true)
end

@testset "Multi-trait annotated BayesR dense run" begin
    annotations = rand(Float64, 5, 2)
    phenotypes_mt = DataFrame(
        ID=copy(phenotypes.ID),
        y1=copy(phenotypes.y1),
        y2=Float32.(coalesce.(phenotypes.y1, 0.0)),
    )
    global annotated_mt_bayesr = get_genotypes(
        genofile,
        [1.0 0.3; 0.3 1.0];
        separator=',',
        method="BayesR",
        quality_control=false,
        annotations=annotations,
    )
    model = build_model("y1 = intercept + annotated_mt_bayesr\ny2 = intercept + annotated_mt_bayesr", R)
    outdir = "test_mt_annotated_bayesr"
    output = runMCMC(
        model,
        phenotypes_mt;
        chain_length=20,
        burnin=5,
        output_samples_frequency=5,
        output_folder=outdir,
        seed=123,
        printout_model_info=false,
        outputEBV=false,
        output_heritability=false,
    )

    @test haskey(output, "annotation coefficients annotated_mt_bayesr")
    @test Set(output["annotation coefficients annotated_mt_bayesr"][!, :Step]) == Set([
        "zero_vs_active",
        "11_vs_singleton",
        "10_vs_01",
        "trait1_medium_or_large_vs_small",
        "trait1_large_vs_medium",
        "trait2_medium_or_large_vs_small",
        "trait2_large_vs_medium",
    ])
    @test haskey(output, "pi_annotated_mt_bayesr")
    @test nrow(output["pi_annotated_mt_bayesr"]) == 16
    @test all(abs.(sum(model.M[1].annotations.snp_pi, dims=2) .- 1.0) .< 1e-8)

    isdir(outdir) && rm(outdir, recursive=true, force=true)
end

@testset "Multi-trait annotated BayesC sampler II override" begin
    G = [1.0 0.5; 0.5 1.0]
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
    global annotated_mt_geno_sampler2 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        annotations=annotations,
        Pi=start_pi,
        multi_trait_sampler=:II,
    )
    model = build_model("y1 = intercept + annotated_mt_geno_sampler2\ny2 = intercept + annotated_mt_geno_sampler2", R)

    @test JWAS.mt_bayesc_sampler_mode(model.M[1], 2) == :II

    output = runMCMC(
        model,
        phenotypes_mt,
        chain_length=40,
        burnin=10,
        output_samples_frequency=10,
        output_folder="test_mt_annotated_bayesc_sampler2",
        seed=123,
    )

    @test haskey(output, "annotation coefficients annotated_mt_geno_sampler2")
    @test haskey(output, "pi_annotated_mt_geno_sampler2")
    isdir("test_mt_annotated_bayesc_sampler2") && rm("test_mt_annotated_bayesc_sampler2", recursive=true, force=true)
end

@testset "Multi-trait BayesC dense sampler II run" begin
    G = [1.0 0.5; 0.5 1.0]

    global plain_mt_dense_sampler2 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        multi_trait_sampler=:II,
    )
    model = build_model("y1 = intercept + plain_mt_dense_sampler2\ny2 = intercept + plain_mt_dense_sampler2", R)

    output = runMCMC(
        model,
        phenotypes,
        chain_length=40,
        burnin=10,
        output_samples_frequency=10,
        output_folder="test_mt_bayesc_dense_sampler2",
        seed=123,
    )

    @test haskey(output, "marker effects plain_mt_dense_sampler2")
    @test haskey(output, "location parameters")
    isdir("test_mt_bayesc_dense_sampler2") && rm("test_mt_bayesc_dense_sampler2", recursive=true, force=true)
end

@testset "Multi-trait BayesC fast_blocks run" begin
    G = [1.0 0.5; 0.5 1.0]

    global plain_mt_fastblocks = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
    )
    model = build_model("y1 = intercept + plain_mt_fastblocks\ny2 = intercept + plain_mt_fastblocks", R)

    output = runMCMC(
        model,
        phenotypes,
        chain_length=40,
        burnin=10,
        output_samples_frequency=10,
        output_folder="test_mt_bayesc_fastblocks",
        seed=123,
        fast_blocks=true,
    )

    @test haskey(output, "marker effects plain_mt_fastblocks")
    @test haskey(output, "location parameters")
    isdir("test_mt_bayesc_fastblocks") && rm("test_mt_bayesc_fastblocks", recursive=true, force=true)
end

@testset "Multi-trait BayesC fast_blocks sampler II run" begin
    G = [1.0 0.5; 0.5 1.0]

    global plain_mt_fastblocks_sampler2 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        multi_trait_sampler=:II,
    )
    model = build_model("y1 = intercept + plain_mt_fastblocks_sampler2\ny2 = intercept + plain_mt_fastblocks_sampler2", R)

    output = runMCMC(
        model,
        phenotypes,
        chain_length=40,
        burnin=10,
        output_samples_frequency=10,
        output_folder="test_mt_bayesc_fastblocks_sampler2",
        seed=123,
        fast_blocks=true,
    )

    @test haskey(output, "marker effects plain_mt_fastblocks_sampler2")
    @test haskey(output, "location parameters")
    isdir("test_mt_bayesc_fastblocks_sampler2") && rm("test_mt_bayesc_fastblocks_sampler2", recursive=true, force=true)
end

@testset "Multi-trait annotated BayesC fast_blocks sampler II run" begin
    G = [1.0 0.5; 0.5 1.0]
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

    global annotated_mt_fastblocks_sampler2 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        annotations=annotations,
        Pi=start_pi,
        multi_trait_sampler=:II,
    )
    model = build_model("y1 = intercept + annotated_mt_fastblocks_sampler2\ny2 = intercept + annotated_mt_fastblocks_sampler2", R)

    output = runMCMC(
        model,
        phenotypes_mt,
        chain_length=40,
        burnin=10,
        output_samples_frequency=10,
        output_folder="test_mt_annotated_bayesc_fastblocks_sampler2",
        seed=123,
        fast_blocks=true,
    )

    @test haskey(output, "annotation coefficients annotated_mt_fastblocks_sampler2")
    @test haskey(output, "pi_annotated_mt_fastblocks_sampler2")
    isdir("test_mt_annotated_bayesc_fastblocks_sampler2") && rm("test_mt_annotated_bayesc_fastblocks_sampler2", recursive=true, force=true)
end

@testset "Multi-trait BayesC independent fast_blocks sampler I run" begin
    G = [1.0 0.5; 0.5 1.0]

    global plain_mt_independent_sampler1 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        multi_trait_sampler=:I,
    )
    model = build_model("y1 = intercept + plain_mt_independent_sampler1\ny2 = intercept + plain_mt_independent_sampler1", R)
    @test JWAS.mt_bayesc_sampler_mode(model.M[1], 2) == :I

    output = runMCMC(
        model,
        phenotypes,
        chain_length=12,
        burnin=2,
        output_samples_frequency=10,
        output_folder="test_mt_bayesc_independent_sampler1",
        printout_frequency=13,
        seed=123,
        fast_blocks=[1, 3, 5],
        independent_blocks=true,
        outputEBV=false,
        output_heritability=false,
    )

    @test haskey(output, "marker effects plain_mt_independent_sampler1")
    @test haskey(output, "location parameters")
    @test model.MCMCinfo.independent_blocks == true
    @test model.MCMCinfo.fast_blocks == [1, 3, 5]
    isdir("test_mt_bayesc_independent_sampler1") && rm("test_mt_bayesc_independent_sampler1", recursive=true, force=true)
end

@testset "Multi-trait BayesC independent fast_blocks sampler II run" begin
    G = [1.0 0.5; 0.5 1.0]

    global plain_mt_independent_sampler2 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        multi_trait_sampler=:II,
    )
    model = build_model("y1 = intercept + plain_mt_independent_sampler2\ny2 = intercept + plain_mt_independent_sampler2", R)
    @test JWAS.mt_bayesc_sampler_mode(model.M[1], 2) == :II

    output = runMCMC(
        model,
        phenotypes,
        chain_length=12,
        burnin=2,
        output_samples_frequency=10,
        output_folder="test_mt_bayesc_independent_sampler2",
        printout_frequency=13,
        seed=123,
        fast_blocks=[1, 3, 5],
        independent_blocks=true,
        outputEBV=false,
        output_heritability=false,
    )

    @test haskey(output, "marker effects plain_mt_independent_sampler2")
    @test haskey(output, "location parameters")
    @test model.MCMCinfo.independent_blocks == true
    @test model.MCMCinfo.fast_blocks == [1, 3, 5]
    isdir("test_mt_bayesc_independent_sampler2") && rm("test_mt_bayesc_independent_sampler2", recursive=true, force=true)
end

@testset "Multi-trait annotated BayesC independent fast_blocks sampler I run" begin
    G = [1.0 0.5; 0.5 1.0]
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

    global annotated_mt_independent_sampler1 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        annotations=annotations,
        Pi=start_pi,
        multi_trait_sampler=:I,
    )
    model = build_model("y1 = intercept + annotated_mt_independent_sampler1\ny2 = intercept + annotated_mt_independent_sampler1", R)
    @test JWAS.mt_bayesc_sampler_mode(model.M[1], 2) == :I

    output = runMCMC(
        model,
        phenotypes_mt,
        chain_length=12,
        burnin=2,
        output_samples_frequency=10,
        output_folder="test_mt_annotated_bayesc_independent_sampler1",
        printout_frequency=13,
        seed=123,
        fast_blocks=[1, 3, 5],
        independent_blocks=true,
        outputEBV=false,
        output_heritability=false,
    )

    @test haskey(output, "annotation coefficients annotated_mt_independent_sampler1")
    @test haskey(output, "pi_annotated_mt_independent_sampler1")
    @test model.MCMCinfo.independent_blocks == true
    @test model.MCMCinfo.fast_blocks == [1, 3, 5]
    isdir("test_mt_annotated_bayesc_independent_sampler1") && rm("test_mt_annotated_bayesc_independent_sampler1", recursive=true, force=true)
end

@testset "Multi-trait annotated BayesC independent fast_blocks sampler II run" begin
    G = [1.0 0.5; 0.5 1.0]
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

    global annotated_mt_independent_sampler2 = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        annotations=annotations,
        Pi=start_pi,
        multi_trait_sampler=:II,
    )
    model = build_model("y1 = intercept + annotated_mt_independent_sampler2\ny2 = intercept + annotated_mt_independent_sampler2", R)
    @test JWAS.mt_bayesc_sampler_mode(model.M[1], 2) == :II

    output = runMCMC(
        model,
        phenotypes_mt,
        chain_length=12,
        burnin=2,
        output_samples_frequency=10,
        output_folder="test_mt_annotated_bayesc_independent_sampler2",
        printout_frequency=13,
        seed=123,
        fast_blocks=[1, 3, 5],
        independent_blocks=true,
        outputEBV=false,
        output_heritability=false,
    )

    @test haskey(output, "annotation coefficients annotated_mt_independent_sampler2")
    @test haskey(output, "pi_annotated_mt_independent_sampler2")
    @test model.MCMCinfo.independent_blocks == true
    @test model.MCMCinfo.fast_blocks == [1, 3, 5]
    isdir("test_mt_annotated_bayesc_independent_sampler2") && rm("test_mt_annotated_bayesc_independent_sampler2", recursive=true, force=true)
end

@testset "Multi-trait annotated BayesC samplers share the same target posterior" begin
    x = [1.0, -0.5, 0.75]
    y_by_trait = [
        [0.8, -0.1, 0.3],
        [0.2, 0.6, -0.4],
    ]
    vare = [1.0 0.25; 0.25 0.9]
    var_effect = [0.7 0.15; 0.15 0.8]
    state_labels = JWAS.annotated_bayesc_mt_state_keys()
    prior = JWAS.MarkerSpecificPiPrior(reshape([0.35, 0.20, 0.15, 0.30], 1, 4))

    exact = exact_mt_bayesc_state_probs(x, y_by_trait, vare, var_effect, prior, state_labels)

    Random.seed!(20260410)
    sampler_i = empirical_mt_bayesc_state_probs(:I, x, y_by_trait, vare, var_effect, prior, state_labels)
    Random.seed!(20260410)
    sampler_ii = empirical_mt_bayesc_state_probs(:II, x, y_by_trait, vare, var_effect, prior, state_labels)

    @test maximum(abs.(sampler_i .- exact)) < 0.02
    @test maximum(abs.(sampler_ii .- exact)) < 0.02
    @test maximum(abs.(sampler_i .- sampler_ii)) < 0.02
end

@testset "Multi-trait BayesC samplers share the same target posterior" begin
    x = [1.0, -0.5, 0.75]
    y_by_trait = [
        [0.8, -0.1, 0.3],
        [0.2, 0.6, -0.4],
    ]
    vare = [1.0 0.25; 0.25 0.9]
    var_effect = [0.7 0.15; 0.15 0.8]
    state_labels = JWAS.annotated_bayesc_mt_state_keys()
    prior = JWAS.GlobalPiPrior(Dict(
        [0.0, 0.0] => 0.35,
        [1.0, 0.0] => 0.20,
        [0.0, 1.0] => 0.15,
        [1.0, 1.0] => 0.30,
    ))

    exact = exact_mt_bayesc_state_probs(x, y_by_trait, vare, var_effect, prior, state_labels)

    Random.seed!(20260411)
    sampler_i = empirical_mt_bayesc_state_probs(:I, x, y_by_trait, vare, var_effect, prior, state_labels)
    Random.seed!(20260411)
    sampler_ii = empirical_mt_bayesc_state_probs(:II, x, y_by_trait, vare, var_effect, prior, state_labels)

    @test maximum(abs.(sampler_i .- exact)) < 0.02
    @test maximum(abs.(sampler_ii .- exact)) < 0.02
    @test maximum(abs.(sampler_i .- sampler_ii)) < 0.02
end

@testset "Multi-trait BayesC block sampler II matches dense sampler II on a one-marker case" begin
    x = [1.0, -0.5, 0.75]
    y_by_trait = [
        [0.8, -0.1, 0.3],
        [0.2, 0.6, -0.4],
    ]
    vare = [1.0 0.25; 0.25 0.9]
    var_effect = [0.7 0.15; 0.15 0.8]
    state_labels = JWAS.annotated_bayesc_mt_state_keys()
    plain_prior = JWAS.GlobalPiPrior(Dict(
        [0.0, 0.0] => 0.35,
        [1.0, 0.0] => 0.20,
        [0.0, 1.0] => 0.15,
        [1.0, 1.0] => 0.30,
    ))
    annotated_prior = JWAS.MarkerSpecificPiPrior(reshape([0.35, 0.20, 0.15, 0.30], 1, 4))

    exact_plain = exact_mt_bayesc_state_probs(x, y_by_trait, vare, var_effect, plain_prior, state_labels)
    exact_annotated = exact_mt_bayesc_state_probs(x, y_by_trait, vare, var_effect, annotated_prior, state_labels)

    Random.seed!(20260412)
    dense_plain = empirical_mt_bayesc_state_probs(:II, x, y_by_trait, vare, var_effect, plain_prior, state_labels)
    Random.seed!(20260412)
    block_plain = empirical_mt_bayesc_block_state_probs(x, y_by_trait, vare, var_effect, plain_prior, state_labels)

    Random.seed!(20260413)
    dense_annotated = empirical_mt_bayesc_state_probs(:II, x, y_by_trait, vare, var_effect, annotated_prior, state_labels)
    Random.seed!(20260413)
    block_annotated = empirical_mt_bayesc_block_state_probs(x, y_by_trait, vare, var_effect, annotated_prior, state_labels)

    @test maximum(abs.(block_plain .- exact_plain)) < 0.02
    @test maximum(abs.(block_plain .- dense_plain)) < 0.02
    @test maximum(abs.(block_annotated .- exact_annotated)) < 0.02
    @test maximum(abs.(block_annotated .- dense_annotated)) < 0.02
end

@testset "Multi-trait BayesC block wrapper dispatch" begin
    G = [1.0 0.5; 0.5 1.0]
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

    plain_geno = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        storage=:dense,
    )
    plain_auto_geno = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        storage=:dense,
        multi_trait_sampler=:auto,
    )
    annotated_geno = get_genotypes(
        genofile,
        G;
        separator=',',
        method="BayesC",
        quality_control=false,
        storage=:dense,
        annotations=annotations,
        Pi=start_pi,
        multi_trait_sampler=:II,
    )

    plain_prior, plain_mode = JWAS.mt_bayesc_block_context(plain_geno, 2)
    plain_auto_prior, plain_auto_mode = JWAS.mt_bayesc_block_context(plain_auto_geno, 2)
    annotated_prior, annotated_mode = JWAS.mt_bayesc_block_context(annotated_geno, 2)

    @test plain_prior isa JWAS.GlobalPiPrior
    @test plain_mode == :I
    @test plain_auto_prior isa JWAS.GlobalPiPrior
    @test plain_auto_mode == :II
    @test annotated_prior isa JWAS.MarkerSpecificPiPrior
    @test annotated_mode == :II
end

@testset "Multi-trait RR-BLUP" begin
    G = [1.0 0.5; 0.5 1.0]
    global geno = get_genotypes(genofile, G, separator=',', method="RR-BLUP")
    model = build_model("y1 = intercept + geno\ny2 = intercept + geno", R)

    output = runMCMC(model, phenotypes,
                    chain_length=100,
                    burnin=20,
                    output_samples_frequency=10,
                    output_folder="test_mt_rrblup",
                    seed=123)

    @test haskey(output, "location parameters")
    @test haskey(output, "residual variance")
    isdir("test_mt_rrblup") && rm("test_mt_rrblup", recursive=true, force=true)
end

@testset "Multi-trait with pedigree" begin
    G = [1.0 0.5; 0.5 1.0]
    ped = get_pedigree(pedfile, separator=",", header=true)
    model = build_model("y1 = intercept + ID\ny2 = intercept + ID", R)
    set_random(model, "ID", ped, G)

    output = runMCMC(model, phenotypes,
                    chain_length=100,
                    burnin=20,
                    output_samples_frequency=10,
                    output_folder="test_mt_ped",
                    seed=123)

    @test haskey(output, "polygenic effects covariance matrix")
    @test haskey(output, "location parameters")
    @test haskey(output, "residual variance")
    isdir("test_mt_ped") && rm("test_mt_ped", recursive=true, force=true)
end

@testset "Multi-trait with i.i.d. random effect" begin
    G_geno = [1.0 0.5; 0.5 1.0]
    global geno = get_genotypes(genofile, G_geno, separator=',', method="RR-BLUP")
    model = build_model("y1 = intercept + x2 + geno\ny2 = intercept + x2 + geno", R)
    G = [0.5 0.1; 0.1 0.5]
    set_random(model, "x2", G)

    output = runMCMC(model, phenotypes,
                    chain_length=100,
                    burnin=20,
                    output_samples_frequency=10,
                    output_folder="test_mt_iid",
                    seed=123)

    @test haskey(output, "location parameters")
    @test haskey(output, "residual variance")
    isdir("test_mt_iid") && rm("test_mt_iid", recursive=true, force=true)
end
