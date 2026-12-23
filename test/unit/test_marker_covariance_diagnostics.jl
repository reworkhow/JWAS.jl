using Test, JWAS, DataFrames

@testset "Marker covariance diagnostics for starting Pi" begin
    # Allele frequencies of 1/2 and 1/4 give weights 1/2 and 3/8.
    calls = Float32[0 0; 1 0; 2 1; 1 1]
    A = reshape([0.0, 1.0], 2, 1)
    data = DataFrame(ID=string.(1:4), height=[1., 0., 2., -1.],
                     weight=[0., 1., -1., 2.], depth=[0., -1., 1., 2.])
    function model_for(G; kwargs...)
        global diagnostic_geno = get_genotypes(calls, G; copy_genotypes=true, quality_control=false,
            estimate_variance=false, kwargs...)
        formula = "height = intercept + diagnostic_geno; weight = intercept + diagnostic_geno"
        size(G, 1) == 3 && (formula *= "; depth = intercept + diagnostic_geno")
        return build_model(formula)
    end

    function failure_message(f)
        err = try
            f()
            nothing
        catch exc
            exc
        end
        @test err isa ArgumentError
        return err isa ArgumentError ? join(split(sprint(showerror, err)), " ") : ""
    end

    mktempdir() do dir
        function fit(G; kwargs...)
            model = model_for(G; kwargs...)
            runMCMC(model, copy(data); seed=173, chain_length=3, burnin=0,
                output_samples_frequency=1, output_folder=tempname(dir), outputEBV=false,
                output_heritability=false, output_marker_effect_samples=false, printout_model_info=false)
            return only(model.M).G.val
        end

        for annotations in (false, A)
            # The default BayesC boundary is singular for both signs.
            for r in (-0.75, 0.75)
                @test_throws r"-0\.75 < r < 0\.75" fit([1.0 r; r 1.0]; method="BayesC", annotations)
            end
            for (method, cov, r, bound, implied) in (
                ("BayesC", -5.4, "-0.9000", "0.7500", "-1.2000"),
                ("BayesR",  3.0,  "0.5000", "0.3582",  "1.3958"),
            )
                G = [4.0 cov; cov 9.0]
                msg = failure_message(() -> fit(G; method, annotations))
                @test occursin("multi-trait $method", msg)
                @test occursin("height and weight", msg)
                @test occursin("Provided genetic correlation $r", msg)
                @test occursin("-$bound < r < $bound", msg)
                @test occursin("Implied marker correlation $implied", msg)
                @test occursin("Omit G", msg) && occursin("starting mixture probabilities (Pi)", msg)
                @test occursin("G_is_marker_variance=true", msg)
                @test occursin("prior initialization", msg)
                @test fit(G; method, annotations, G_is_marker_variance=true) ≈ G
            end

            # Both methods have P(10)=3/8, P(01)=1/8 and P(11)=1/8.
            # The correlation limit is (1/8)/sqrt((1/2)*(1/4)).
            cpi = Dict([0,0]=>3/8, [1,0]=>3/8, [0,1]=>1/8, [1,1]=>1/8)
            rpi = zeros(16)
            rpi[[1,4,7,16]] .= (3/8, 3/8, 1/8, 1/8)
            for (method, Pi) in (("BayesC", cpi), ("BayesR", rpi))
                @test_throws r"-0.3536 < r < 0.3536" fit([1.0 0.5; 0.5 1.0]; method, annotations, Pi)
            end
        end

        # Equality makes the implied matrix singular, for either sign.
        Pi = fill(0.0, 16)
        Pi[[1,4,7,16]] .= 0.25
        for r in (-0.5, 0.5)
            @test_throws r"fixed mixture probabilities" fit([1.0 r; r 1.0]; method="BayesR", Pi, estimatePi=false)
        end
        @test fit([1.0 0.49; 0.49 1.0]; method="BayesR", Pi, estimatePi=false) ≈
              [2.0 1.96; 1.96 2.0] ./ 0.875 rtol=1e-6
        Pi[[1,4,7,16]] .= (0.5, 0.25, 0.25, 0.0)
        @test_throws r"active in both traits" fit([1.0 0.0; 0.0 1.0]; method="BayesR", Pi)

        G = [1.0 0.0 0.0; 0.0 1.0 0.8; 0.0 0.8 1.0]
        @test_throws r"weight and depth" fit(G; method="BayesC")
        # This genomic G passes each pairwise test but gives an indefinite marker G.
        G = [i == j ? 1.0 : -0.45 for i in 1:3, j in 1:3]
        @test_throws r"Marker G.*must be finite and positive definite" fit(G; method="BayesC")
    end

    # Summing weighted probabilities can shift the limit a few ulps in either direction.
    term = only(model_for([1.0 0.75; 0.75 1.0]; method="BayesC", annotations=A).M)
    for limit in (prevfloat(0.75, 3), nextfloat(0.75, 3))
        @test_throws r"-0\.75 < r < 0\.75" JWAS.check_marker_correlation(term, [1.0 limit; limit 1.0], 1, 2)
    end
    @test isnothing(JWAS.check_marker_correlation(term, [1.0 0.75000001; 0.75000001 1.0], 1, 2))

    # SNP-specific scale factors (1, 0.1) and (0, 1) give D = [0.5 0.05; 0.05 0.38].
    term = only(model_for([1.0 0.2; 0.2 1.0]; method="BayesR", annotations=A).M)
    rows = zeros(2, 16)
    rows[1, JWAS.annotated_bayesr_mt_state_index((4, 2))] = 1.0
    rows[2, JWAS.annotated_bayesr_mt_state_index((1, 4))] = 1.0
    @test_throws r"-0.1147 < r < 0.1147" JWAS.genetic2marker(term, rows)
    term.genetic_variance.val = [1.0 0.1; 0.1 1.0]
    JWAS.genetic2marker(term, rows)
    @test term.G.val ≈ term.genetic_variance.val ./ [0.5 0.05; 0.05 0.38]
end
