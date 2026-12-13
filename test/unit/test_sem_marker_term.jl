using Test, JWAS, DataFrames, CSV, JWAS.Datasets

# #203: SEM postprocessing read a direct marker trace named for a hard-coded
# `genotypes` term. A fit whose marker term is called something else wrote a
# different file name and failed after the sampling had finished.
@testset "SEM postprocessing uses the marker term name (#203)" begin
    phenofile = Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals")
    genofile = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
    phenotypes = CSV.read(phenofile, DataFrame, delim=',', missingstring=["NA"])
    phenotypes = dropmissing(phenotypes, [:y1, :y2])

    R = [1.0 0.2; 0.2 1.0]
    G = [1.0 0.2; 0.2 1.0]
    global geno = get_genotypes(genofile, G, separator=',', method="BayesC")
    model = build_model("y1 = intercept + geno\ny2 = intercept + geno", R)

    causal_structure = [0.0 0.0; 1.0 0.0]
    # The postprocessing writes some of its files beside the working directory,
    # so the whole fit runs inside a fresh one.
    outdir = mktempdir()
    output = cd(outdir) do
        runMCMC(model, phenotypes;
                     causal_structure=causal_structure,
                     chain_length=20,
                     burnin=5,
                     output_samples_frequency=5,
                     printout_model_info=false,
                     outputEBV=false,
                     output_heritability=false,
                     output_folder=outdir,
                     seed=123)
    end

    # With the hard-coded term name this threw: the postprocessing looked for
    # MCMC_samples_marker_effects_genotypes_y1.txt and the fit wrote _geno_ ones.
    @test haskey(output, "location parameters")
    @test haskey(output, "residual variance")
end
