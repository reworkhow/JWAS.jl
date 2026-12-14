using Test
using JWAS
using DataFrames
using CSV
using DelimitedFiles
using JWAS.Datasets

@testset "Memory guardrails: estimator and policy" begin
    @testset "estimate_marker_memory non-block unit weights" begin
        est = JWAS.estimate_marker_memory(10, 20;
                                          element_bytes=4,
                                          has_nonunit_weights=false,
                                          block_starts=false)
        @test est.bytes_X == 10 * 20 * 4
        @test est.bytes_xRinvArray == 0
        @test est.bytes_XRinvArray == 0
        @test est.bytes_XpRinvX == 0
        @test est.bytes_xpRinvx == 20 * 4
        @test est.bytes_marker_moments == 20 * 2 * sizeof(Float64)
        @test est.bytes_total == est.bytes_X + est.bytes_xpRinvx + est.bytes_marker_moments
        for storage_mode in (:dense, :stream)
            two = JWAS.estimate_marker_memory(50_000, 1_000_000; element_bytes=4, ntraits=2, storage_mode)
            @test two.bytes_marker_moments == 32_000_000
        end
    end

    @testset "estimate_marker_memory non-block non-unit weights" begin
        est = JWAS.estimate_marker_memory(10, 20;
                                          element_bytes=8,
                                          has_nonunit_weights=true,
                                          block_starts=false)
        @test est.bytes_X == 10 * 20 * 8
        @test est.bytes_xRinvArray == 10 * 20 * 8
        @test est.bytes_XRinvArray == 0
        @test est.bytes_XpRinvX == 0
        @test est.bytes_xpRinvx == 20 * 8
    end

    @testset "estimate_marker_memory block mode extras" begin
        est = JWAS.estimate_marker_memory(10, 20;
                                          element_bytes=4,
                                          has_nonunit_weights=false,
                                          block_starts=[1, 6, 11, 16])
        @test est.bytes_XRinvArray == 0
        # block sizes are 5,5,5,5 => sum(s_i^2) = 100
        @test est.bytes_XpRinvX == 100 * 4
    end

    @testset "estimate_marker_memory streaming mode is O(N+P)" begin
        est_dense = JWAS.estimate_marker_memory(100, 200;
                                                element_bytes=4,
                                                has_nonunit_weights=false,
                                                block_starts=false,
                                                storage_mode=:dense)
        est_stream = JWAS.estimate_marker_memory(100, 200;
                                                 element_bytes=4,
                                                 has_nonunit_weights=false,
                                                 block_starts=false,
                                                 storage_mode=:stream)
        @test est_stream.bytes_X == 0
        @test est_stream.bytes_decode_buffer == 100 * 4
        @test est_stream.bytes_marker_means == 200 * 4
        @test est_stream.bytes_xpRinvx == 200 * 4
        @test est_stream.bytes_total < est_dense.bytes_total
    end

    @testset "GibbsMats block setup does not persist XRinvArray" begin
        X = Float32[
            1 2 3 4;
            2 3 4 5;
            3 4 5 6;
            4 5 6 7;
            5 6 7 8;
            6 7 8 9
        ]
        Rinv = Float32[1, 2, 3, 4, 5, 6]
        g = JWAS.GibbsMats(X, Rinv; fast_blocks=[1, 3])
        @test g.XRinvArray == false
        @test length(g.XpRinvX) == 2
    end

    @testset "check_marker_memory_guard! modes" begin
        @test_throws ErrorException JWAS.check_marker_memory_guard!(;
            mode=:error,
            ratio=0.5,
            estimated_bytes=600,
            total_memory_bytes=1000,
            context_string="test")

        @test JWAS.check_marker_memory_guard!(;
            mode=:warn,
            ratio=0.5,
            estimated_bytes=600,
            total_memory_bytes=1000,
            context_string="test") == :warned

        @test JWAS.check_marker_memory_guard!(;
            mode=:off,
            ratio=0.5,
            estimated_bytes=600,
            total_memory_bytes=1000,
            context_string="test") == :skipped
    end

    @testset "check_marker_memory_guard! invalid arguments" begin
        @test_throws ErrorException JWAS.check_marker_memory_guard!(;
            mode=:unknown,
            ratio=0.5,
            estimated_bytes=1,
            total_memory_bytes=1000,
            context_string="test")

        @test_throws ErrorException JWAS.check_marker_memory_guard!(;
            mode=:error,
            ratio=0.0,
            estimated_bytes=1,
            total_memory_bytes=1000,
            context_string="test")
    end
end

@testset "Memory guardrails: runMCMC integration" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile  = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])
    mktempdir() do tmpdir
        cd(tmpdir) do
            @testset "runMCMC throws early in :error mode when guard threshold is tiny" begin
                global geno = get_genotypes(genofile, 1.0, separator=',', method="BayesC")
                model = build_model("y1 = intercept + geno", 1.0)
                @test_throws ErrorException runMCMC(model, phenotypes,
                                                    chain_length=10,
                                                    burnin=0,
                                                    output_samples_frequency=10,
                                                    output_folder="guardrail_error_mode",
                                                    seed=123,
                                                    memory_guard=:error,
                                                    memory_guard_ratio=1e-12)
            end

            @testset "runMCMC proceeds in :off mode with same threshold" begin
                global geno = get_genotypes(genofile, 1.0, separator=',', method="BayesC")
                original_genotype_ids = copy(geno.obsID)
                model = build_model("y1 = intercept + geno", 1.0)
                output = runMCMC(model, phenotypes,
                                 chain_length=10,
                                 burnin=0,
                                 output_samples_frequency=10,
                                 output_folder="guardrail_off_mode",
                                 seed=123,
                                 memory_guard=:off,
                                 memory_guard_ratio=1e-12)
                @test haskey(output, "location parameters")
                ids_from_file = vec(string.(readdlm(joinpath("guardrail_off_mode", "IDs_for_individuals_with_genotypes.txt"))))
                @test ids_from_file == original_genotype_ids
            end

            @testset "dense fast-block guard includes copied genotype blocks" begin
                X = Float32[mod(i + j * div(i - 1, 3), 3) for i in 1:12, j in 1:7]
                pheno = DataFrame(ID=string.(1:size(X, 1)), y=Float32.(1:size(X, 1)))
                starts = [1, 4, 7]
                est = JWAS.estimate_marker_memory(size(X)...;
                    element_bytes=sizeof(eltype(X)), block_starts=starts)
                ratio = (est.bytes_total + est.bytes_X ÷ 2) / Sys.total_memory()

                function guard_fit(method, blocks, folder)
                    global geno = get_genotypes(X, 1.0; method, quality_control=false, center=false)
                    model = build_model("y = intercept + geno", 1.0)
                    return runMCMC(model, copy(pheno); chain_length=6, burnin=1,
                        output_samples_frequency=5, fast_blocks=blocks, output_folder=folder,
                        outputEBV=false, output_heritability=false, seed=123,
                        memory_guard=:error, memory_guard_ratio=ratio)
                end

                for method in ("BayesB", "BayesR")
                    err = try
                        guard_fit(method, starts, "guardrail_copied_blocks_$method")
                        nothing
                    catch error
                        error
                    end
                    @test err isa ErrorException
                    message = err isa ErrorException ? sprint(showerror, err) : ""
                    @test occursin("XArray=$(JWAS.format_bytes_human(est.bytes_X))", message)
                    @test occursin("estimated: $(JWAS.format_bytes_human(est.bytes_total + est.bytes_X))", message)
                end
                @test haskey(guard_fit("BayesC", starts, "guardrail_view_blocks"), "marker effects geno")
                @test haskey(guard_fit("BayesB", false, "guardrail_no_blocks"), "marker effects geno")
            end

            @test isfile(joinpath("guardrail_off_mode", "IDs_for_individuals_with_genotypes.txt"))
            @test isfile(joinpath("guardrail_off_mode", "IDs_for_individuals_with_phenotypes.txt"))
            @test !isfile("IDs_for_individuals_with_genotypes.txt")
            @test !isfile("IDs_for_individuals_with_phenotypes.txt")
        end
    end
end
