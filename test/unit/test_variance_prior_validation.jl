using JWAS, DataFrames, LinearAlgebra, Test

@testset "Variance and covariance priors" begin
    mktempdir() do tmp
        function fit_prior(; traits=2, method="BayesC", G=traits == 1 ? 1.0 : [1.0 0.0; 0.0 1.0],
                           R=traits == 1 ? 1.0 : [1.0 0.0; 0.0 1.0],
                           marker=true, Pi=0.0, estimate_G=true, estimate_R=true,
                           df_G=4.0, df_R=4.0, constraint=false, double_precision=false)
            global prior_geno = get_genotypes(
                [0 2; 1 2; 2 1; 2 0; 0 0; 1 1], G; method, G_is_marker_variance=marker,
                Pi, estimatePi=false, estimate_variance=estimate_G, df=df_G, constraint,
                quality_control=false, copy_genotypes=true, double_precision)
            formula = "y1 = intercept + prior_geno"
            traits == 2 && (formula *= "; y2 = intercept + prior_geno")
            model = build_model(formula, R; df=df_R, estimate_variance=estimate_R, constraint)
            data = DataFrame(ID=prior_geno.obsID, y1=[-1., 1., 2., -1., 0., 2.], y2=[1., 0., -1., 1., 0., 1.])
            runMCMC(model, data; chain_length=2, burnin=0, seed=189, output_samples_frequency=1,
                    output_folder=tempname(tmp), outputEBV=false, output_heritability=false,
                    output_marker_effect_samples=false, double_precision, printout_model_info=false)
            return only(model.M).G, model.R
        end

        @testset "Explicit and derived covariance" begin
            for invalid in ([1.0 2.0; 2.0 1.0], [1.0 0.5; 0.0 1.0], [Inf 0.0; 0.0 1.0], ones(2, 3))
                @test_throws ArgumentError fit_prior(G=invalid)
                @test_throws ArgumentError fit_prior(R=invalid)
            end
            @test_throws ArgumentError fit_prior(G=[1.0 2.0; 2.0 1.0], estimate_G=false)
            @test_throws ArgumentError fit_prior(traits=1, G=0.0)
            @test_throws ArgumentError fit_prior(traits=1, R=0.0, estimate_R=false)

            # The genomic covariance is valid, but the implied marker covariance is indefinite.
            pi = Dict([0, 0] => 0.1, [0, 1] => 0.4, [1, 0] => 0.4, [1, 1] => 0.1)
            @test_throws ArgumentError fit_prior(G=[1.0 0.5; 0.5 1.0], marker=false, Pi=pi)
            G, R = fit_prior(G=false, R=false, marker=false)
            @test isposdef(G.scale) && isposdef(R.scale)
        end

        @testset "Precision of fixed covariance" begin
            # Float32 rounding turns this positive definite matrix into a singular one.
            near = [1.0 0.999999999; 0.999999999 1.0]
            @test_throws ArgumentError fit_prior(R=near, estimate_R=false)
            @test_throws ArgumentError fit_prior(G=near, estimate_G=false)
            @test_throws r"Residual R.*Float32" fit_prior(R=[1e100 0.0; 0.0 1.0])
            @test_throws r"BayesL global G" fit_prior(traits=1, method="BayesL", G=nextfloat(0f0),
                                                      estimate_G=false)
            _, R = fit_prior(R=near, estimate_R=false, double_precision=true)
            @test R.val == near
        end

        @testset "Finite prior means only for estimated components" begin
            for (traits, constraint, boundary) in ((1, false, 2.0), (2, false, 1.0), (2, true, 2.0))
                @test_throws ArgumentError fit_prior(; traits, constraint, df_G=boundary)
                @test_throws ArgumentError fit_prior(; traits, constraint, df_R=boundary)
            end
            @test_throws ArgumentError fit_prior(df_G=Inf)
            @test_throws ArgumentError fit_prior(df_R=NaN)
            G, R = fit_prior(df_G=2.0, df_R=2.0)
            @test G.scale == R.scale == [1.0 0.0; 0.0 1.0]
            G, R = fit_prior(constraint=true, df_G=4, df_R=4)
            @test G.df == R.df == 4.0
            @test G.scale == R.scale == Diagonal([0.5, 0.5])
            G, R = fit_prior(constraint=true, df_G=1, df_R=1, estimate_G=false, estimate_R=false)
            @test G.val == R.val == [1.0 0.0; 0.0 1.0]
            G, R = fit_prior(traits=1, df_G=2.0, df_R=2.0, estimate_G=false, estimate_R=false)
            @test G.val == R.val == 1.0
        end

        @testset "Defaults and repeated model construction" begin
            global reused_prior_geno = get_genotypes([0 1; 1 2; 2 0], [1.0 0.0; 0.0 1.0];
                df=1.5, quality_control=false, copy_genotypes=true)
            for _ in 1:2
                model = build_model("y1 = intercept + reused_prior_geno; y2 = intercept + reused_prior_geno")
                @test only(model.M).G.df == 3.5
            end
            # A constant response cannot supply a positive default variance.
            data = DataFrame(ID=string.(1:3), y=ones(3))
            @test_throws r"Residual R" runMCMC(build_model("y = intercept"), data;
                chain_length=2, output_samples_frequency=1, output_folder=tempname(tmp))
            model = build_model("y = intercept"; df=-1.0, categorical_trait=String[])
            data.y = [0., 1., 2.]
            @test_throws r"Residual R.*df" runMCMC(model, data;
                chain_length=2, output_samples_frequency=1, output_folder=tempname(tmp))
        end

        @testset "Each random effect honors its own variance setting" begin
            @test_throws ArgumentError set_random(build_model("y = intercept + herd", 1.0),
                                                  "herd", 1.0; df=1.0)
            for terms in (("herd", "season"), ("season", "herd"))
                model = build_model("y = intercept + herd + season", 1.0)
                for term in terms
                    estimate = term == "season"
                    set_random(model, term, 1.0; estimate_variance=estimate, df=estimate ? 4.0 : 1.0)
                end
                data = DataFrame(ID=string.(1:6), y=[-1., 1., 2., -1., 0., 2.],
                                 herd=["a", "a", "b", "b", "c", "c"], season=repeat(["dry", "wet"], 3))
                runMCMC(model, data; chain_length=3, burnin=0, seed=189, output_samples_frequency=1,
                        output_folder=tempname(tmp), outputEBV=false, output_heritability=false,
                        printout_model_info=false)
                variances = Dict(only(t.term_array) => inv(only(t.Gi.val)) for t in model.rndTrmVec)
                @test variances["y:herd"] == 1.0
                @test 0 < variances["y:season"] < Inf && variances["y:season"] != 1.0
            end
        end

        @testset "Random regression uses the coefficient covariance dimension" begin
            for estimate in (false, true)
                covariance = [1.0 0.0; 0.0 1.0]
                global prior_rrm = get_genotypes([0 1; 1 2; 2 0; 2 1; 1 0; 0 2], covariance;
                    method="BayesC", G_is_marker_variance=true, estimate_variance=estimate,
                    df=estimate ? 1.5 : 1.0, estimatePi=false, quality_control=false,
                    copy_genotypes=true, double_precision=true)
                data = DataFrame(ID=repeat(prior_rrm.obsID, 2), time=repeat(1:2; inner=6),
                    y=[-1., 1., 2., -1., 0., 2., 1., 0., -1., 1., 0., 1.])
                model = build_model("y = intercept + prior_rrm", 1.0;
                                    df=estimate ? 4.0 : 1.0, estimate_variance=estimate)
                runMCMC(model, data; RRM=[1.0 -1.0; 1.0 1.0], chain_length=3, burnin=0,
                        seed=189, output_samples_frequency=1, output_folder=tempname(tmp),
                        outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                        double_precision=true, printout_model_info=false)
                if estimate
                    @test only(model.M).G.df == 3.5
                    @test only(model.M).G.scale == 0.5 * covariance
                else
                    @test model.R.val == 1.0
                    @test only(model.M).G.val == covariance
                end
            end
        end
    end
end
