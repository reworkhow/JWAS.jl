using Test, JWAS, DataFrames, LinearAlgebra

@testset "Genomic covariance with zero joint inclusion" begin
    mktempdir() do tmp
        function fit_joint(G, Pi; explicit=false, estimatePi=false, estimate_G=false)
            ntraits = size(G, 1)
            global coinclusion_geno = get_genotypes(
                Float32[0 2; 1 2; 2 1; 2 0; 0 0; 1 1], G; method="BayesC", Pi,
                G_is_marker_variance=explicit, estimatePi, estimate_variance=estimate_G,
                multi_trait_sampler=:II, quality_control=false)
            formula = join(("y$i = intercept + coinclusion_geno" for i in 1:ntraits), "; ")
            model = build_model(formula, Matrix{Float64}(I, ntraits, ntraits); estimate_variance=false)
            data = DataFrame(ID=coinclusion_geno.obsID, y1=[-1., 1., 2., -1., 0., 2.],
                             y2=[1., 0., -1., 1., 0., 1.], y3=[1., -1., 0., 2., 1., 0.])
            runMCMC(model, data; chain_length=5, seed=123, output_samples_frequency=1,
                    output_folder=tempname(tmp), outputEBV=false, output_heritability=false,
                    output_marker_effect_samples=false, printout_model_info=false)
            return only(model.M)
        end

        # Both markers have allele frequency 0.5, so sum(2pq) = 1.
        exclusive = Dict([1, 0] => 0.5, [0, 1] => 0.5)
        padded = merge(exclusive, Dict([0, 0] => 0.0, [1, 1] => 0.0))
        diagonal = [1.0 0.0; 0.0 2.0]
        correlated = [1.0 0.25; 0.25 2.0]
        for Pi in (exclusive, padded)
            @test fit_joint(diagonal, Pi).G.val == 2 .* diagonal
            @test_throws r"traits 1 and 2.*zero joint inclusion" fit_joint(correlated, Pi)
            @test fit_joint(correlated, Pi; explicit=true).G.val == correlated
        end
        @test_throws r"positive marginal inclusion.*trait 2" fit_joint(diagonal, Dict([1, 0] => 1.0))

        # A zero probability at startup does not constrain later Pi or covariance draws.
        estimated = fit_joint(diagonal, padded; estimatePi=true, estimate_G=true)
        @test estimated.G.scale == 6 .* diagonal
        @test estimated.π[[1, 1]] > 0
        @test !iszero(estimated.G.val[1, 2])

        # Only traits 1 and 3 are mutually exclusive. Other pairs retain the usual scaling.
        mixed = Dict([1, 1, 0] => 0.25, [0, 1, 1] => 0.25, [0, 0, 0] => 0.5)
        G = [1.0 0.125 0.0; 0.125 1.0 -0.25; 0.0 -0.25 1.0]
        @test fit_joint(G, mixed).G.val == [4.0 0.5 0.0; 0.5 2.0 -1.0; 0.0 -1.0 4.0]
        # A valid genomic covariance can imply an indefinite marker covariance.
        G[1, 2] = G[2, 1] = 0.75
        @test isposdef(G)
        @test_throws r"Marker G.*positive definite" fit_joint(G, mixed)
    end
end
