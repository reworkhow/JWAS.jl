# Unit tests for input data validation
using Test, JWAS, DataFrames, CSV, JWAS.Datasets

@testset "Input Validation" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])

    @testset "Invalid Bayesian method" begin
        global geno = get_genotypes(genofile, 1.0, separator=',', method="BayesC")
        # Manually set invalid method to trigger validation
        geno.method = "InvalidMethod"
        model = build_model("y1 = intercept + geno", 1.0)
        @test_throws ErrorException runMCMC(model, phenotypes,
                                           chain_length=10,
                                           output_folder="test_invalid_method",
                                           seed=123)
        isdir("test_invalid_method") && rm("test_invalid_method", recursive=true)
    end

    @testset "Single-step requires genotypes" begin
        model = build_model("y1 = intercept", 1.0)
        @test_throws ErrorException runMCMC(model, phenotypes,
                                           chain_length=10,
                                           single_step_analysis=true,
                                           output_folder="test_ss_no_geno",
                                           seed=123)
        isdir("test_ss_no_geno") && rm("test_ss_no_geno", recursive=true)
    end

    @testset "output_samples_frequency validation" begin
        global geno = get_genotypes(genofile, 1.0, separator=',', method="BayesC")
        model = build_model("y1 = intercept + geno", 1.0)
        @test_throws ErrorException runMCMC(model, phenotypes,
                                           chain_length=10,
                                           output_samples_frequency=0,
                                           output_folder="test_freq_zero",
                                           seed=123)
        isdir("test_freq_zero") && rm("test_freq_zero", recursive=true)
    end

    @testset "Describe model" begin
        model = build_model("y1 = intercept + x1", 1.0)
        # describe() should run without error
        @test describe(model) === nothing
    end

    @testset "Genotype terms must appear in every trait equation" begin
        calls = Float32[0 1; 2 0; 1 2; 0 1]
        covariance = [1.0 0.2; 0.2 1.0]
        global validation_geno_one = get_genotypes(
            copy(calls), covariance; quality_control=false, annotations=reshape([0.0, 1.0], :, 1))
        global validation_geno_two = get_genotypes(copy(calls), covariance; quality_control=false)
        original_annotations = validation_geno_one.annotations
        try
            for (formula, term, missing_trait) in (
                ("y1 = intercept + validation_geno_one; y2 = intercept", "validation_geno_one", "y2"),
                ("y1 = intercept; y2 = intercept + validation_geno_one", "validation_geno_one", "y1"),
                ("y1 = intercept + validation_geno_one + validation_geno_two; y2 = intercept + validation_geno_one",
                 "validation_geno_two", "y2"),
            )
                err = try
                    build_model(formula, covariance)
                    nothing
                catch error
                    error
                end
                @test err isa ArgumentError
                if err isa ArgumentError
                    @test occursin("Genotype term '$term' is missing from the equations for $missing_trait", err.msg)
                end
            end
            for genotype in (validation_geno_one, validation_geno_two)
                @test genotype.name === false
                @test genotype.ntraits === false
                @test genotype.G.df == 4.0
            end
            @test validation_geno_one.annotations === original_annotations

            model = build_model(
                "y1 = intercept + age + validation_geno_one + validation_geno_two; " *
                "y2 = intercept + litter + validation_geno_two + validation_geno_one",
                covariance)
            @test [g.name for g in model.M] == ["validation_geno_one", "validation_geno_two"]
            for (term, source) in zip(model.M, (validation_geno_one, validation_geno_two))
                @test term !== source
                @test term.genotypes === source.genotypes
            end
            @test all(genotype -> genotype.trait_names == ["y1", "y2"], model.M)
            @test getproperty.(model.modelTerms, :trmStr) ==
                ["y1:intercept", "y1:age", "y2:intercept", "y2:litter"]
            @test build_model("y1 = intercept + age; y2 = intercept + litter", covariance).M == 0
        finally
            global validation_geno_one = nothing
            global validation_geno_two = nothing
        end
    end

    @testset "Multiple Bayesian methods load correctly" begin
        for method in ["BayesA", "BayesB", "BayesC", "BayesL", "RR-BLUP", "GBLUP"]
            global geno = get_genotypes(genofile, 1.0, separator=',', method=method)
            model = build_model("y1 = intercept + geno", 1.0)
            @test model.nModels == 1
        end
    end
end
