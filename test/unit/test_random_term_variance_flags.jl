using JWAS, Test, DataFrames, DelimitedFiles, LinearAlgebra, Random

@testset "Independent random-term variance flags and equation precision" begin
    mktempdir() do dir
        for traits in (1, 2), estimate_residual in (false, true), seed in (196, 842)
            n = 24
            rng = MersenneTwister(seed)
            data = DataFrame(ID=string.(1:n), herd=repeat(["A","B","C","D"], 6),
                             season=repeat(["hot","cold","mild"], 8),
                             y=randn(rng, n), z=randn(rng, n))
            equations = traits == 1 ? "y = intercept + herd + season" :
                "y = intercept + herd + season\nz = intercept + herd + season"
            residual = traits == 1 ? 1.25 : [1.25 0.2; 0.2 1.5]
            herd = traits == 1 ? 0.75 : [0.75 0.125; 0.125 1.0]
            season = traits == 1 ? 1.5 : [1.5 -0.15; -0.15 1.1]
            for order in (("herd", "season"), ("season", "herd"))
                model = build_model(equations, deepcopy(residual); estimate_variance=estimate_residual)
                for name in order
                    set_random(model, name, deepcopy(name == "herd" ? herd : season);
                               estimate_variance=name == "season")
                end
                folder = tempname(dir)
                runMCMC(model, copy(data); chain_length=60, burnin=10, output_samples_frequency=1,
                        output_folder=folder, outputEBV=false, output_heritability=false, seed,
                        double_precision=true, printout_model_info=false)
                read_draws(name) = readdlm(joinpath(folder, "MCMC_samples_" * name * ".txt"),
                                            ',', Float64; header=true)[1]
                draws = read_draws("residual_variance")
                # At the last location update the previous pass's covariance draws are in force.
                R = reshape(draws[end-1,:], traits, traits)
                X = Matrix(model.X)
                lhs = traits == 1 ? X' * X : X' * kron(inv(R), Matrix{Float64}(I, n, n)) * X
                @test Tuple(last(split(first(t.term_array), ':')) for t in model.rndTrmVec) == order
                for term in model.rndTrmVec
                    name = last(split(first(term.term_array), ':'))
                    file = replace(join(term.term_array, "_"), ":" => ".") * "_variances"
                    values = read_draws(file)
                    @test size(values) == (50, traits^2)
                    @test all(row -> isposdef(Symmetric(reshape(row, traits, traits))), eachrow(values))
                    if name == "herd"
                        fixed = traits == 1 ? [herd] : vec(herd)
                        @test all(row -> isapprox(row, fixed; atol=1e-10), eachrow(values))
                        @test term.Gi.val ≈ inv(reshape(fixed, traits, traits))
                    else
                        @test name == "season"
                        @test all(col -> length(unique(col)) > 1, eachcol(values))
                        @test inv(term.Gi.val) ≈ reshape(values[end,:], traits, traits)
                    end
                    Ginv = inv(reshape(values[end-1,:], traits, traits))
                    terms = [model.modelTermDict[t] for t in term.term_array]
                    for i in 1:traits, j in 1:traits, k in 0:(terms[i].nLevels-1)
                        lhs[terms[i].startPos+k, terms[j].startPos+k] +=
                            (traits == 1 ? R[1,1] : 1.0) * Ginv[i,j]
                    end
                end
                @test isapprox(Matrix(model.mmeLhs), lhs; atol=1e-8, rtol=1e-8)
            end
        end
    end
end
