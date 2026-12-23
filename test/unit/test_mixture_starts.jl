using Test, JWAS, Distributions, DataFrames

@testset "BayesC and BayesR starting probabilities" begin
    calls = [0 1 2 0 1; 2 0 1 1 0; 1 2 0 2 2; 0 0 1 0 2]
    A = [0.0 0.3; 1 0.5; 0 -0.1; 1 0.2; 0 0.4]
    load_starts(method; kwargs...) = get_genotypes(calls; method, copy_genotypes=true,
                                                   quality_control=false, kwargs...)
    function start_term(traits)
        equations = join(["y$t = intercept + mixture_start_input" for t in 1:traits], "; ")
        term = only(build_model(equations).M)
        close(term) # Only inspect the starting state, so release any packed reader now.
        return term
    end

    function check_probits(ann, probabilities)
        coefficients = reshape(ann.coefficients, :, ann.nsteps)
        @test cdf.(Normal(), coefficients[1, :]) ≈ probabilities
        @test all(iszero, coefficients[2:end, :])
        @test ann.mu ≈ ann.design_matrix * ann.coefficients
    end

    # Rows and columns indicate inclusion on traits 1 and 2, respectively.
    patterns = [0.9375 0.0125; 0.0125 0.0375]
    classes = [0.95, 0.03, 0.015, 0.005]
    @testset "BayesC $mode" for mode in (:unannotated, :dense, :auto)
        options = mode == :unannotated ? (;) : (; annotations=A, annotation_storage=mode)
        global mixture_start_input = load_starts("BayesC"; options...)
        joint = start_term(2)
        single = start_term(1)
        @test all(isapprox.(single.π, 0.95))
        @test [joint.π[[a, b]] for a in 0:1, b in 0:1] ≈ patterns
        if mode != :unannotated
            check_probits(single.annotations, [0.05])
            check_probits(joint.annotations, [0.0625, 0.60, 0.50])
            row = [joint.π[key] for key in JWAS.annotated_bayesc_mt_state_keys()]
            @test all(p -> p ≈ row, eachrow(joint.annotations.snp_pi))
        end
    end

    @testset "Pairwise sharing across three traits" begin
        global mixture_start_input = load_starts("BayesC")
        pi = start_term(3).π
        @test length(pi) == 8 && all(>(0), values(pi))
        @test sum(values(pi)) ≈ 1
        for i in 1:3
            marginal = sum(p for (state, p) in pi if state[i] == 1)
            @test marginal ≈ 0.05
            for j in (i+1):3
                shared = sum(p for (state, p) in pi if state[i] == state[j] == 1)
                @test shared / marginal ≈ 0.75
            end
        end
    end

    @testset "BayesR $mode" for mode in (:unannotated, :dense, :auto)
        options = mode == :unannotated ? (;) : (; annotations=A, annotation_storage=mode)
        global mixture_start_input = load_starts("BayesR"; options...)
        @test mixture_start_input.π ≈ classes
        single = start_term(1)
        joint = start_term(2)
        @test single.π ≈ classes
        if mode == :unannotated
            @test joint.annotations === false
        else
            check_probits(single.annotations, [0.05, 0.40, 0.25])
            @test all(p -> p ≈ classes, eachrow(single.annotations.snp_pi))
            check_probits(joint.annotations, [0.0625, 0.60, 0.50, 0.40, 0.25, 0.40, 0.25])
            @test all(p -> p ≈ joint.π, eachrow(joint.annotations.snp_pi))
        end
        # Place each probability by class label, independently of storage order.
        @test length(joint.π) == 16
        mass = [joint.π[JWAS.annotated_bayesr_mt_state_index((a, b))] for a in 1:4, b in 1:4]
        @test vec(sum(mass; dims=1)) ≈ classes
        @test vec(sum(mass; dims=2)) ≈ classes
        magnitudes = [0.60, 0.30, 0.10]
        @test mass[1, 1] ≈ patterns[1, 1]
        @test mass[2:4, 1] ≈ patterns[2, 1] .* magnitudes
        @test mass[1, 2:4] ≈ patterns[1, 2] .* magnitudes
        @test mass[2:4, 2:4] ≈ patterns[2, 2] .* (magnitudes * magnitudes')
    end

    @testset "Fixed defaults with omitted genomic covariance" begin
        data = DataFrame(ID=string.(1:4), y1=[1., 0., 2., -1.], y2=[0., 1., -1., 2.])
        mktempdir() do dir
            for (method, constraint) in (("BayesC", true), ("BayesC", false), ("BayesR", false))
                global mixture_start_input = load_starts(method; constraint, estimatePi=false)
                model = build_model("y1 = intercept + mixture_start_input; y2 = intercept + mixture_start_input")
                prior = deepcopy(only(model.M).π)
                runMCMC(model, copy(data); seed=168, chain_length=5, output_samples_frequency=1,
                    output_folder=tempname(dir), outputEBV=false, output_heritability=false,
                    printout_model_info=false)
                term = only(model.M)
                @test iszero(term.genetic_variance.val[1, 2])
                if constraint
                    @test term.π ≈ [0.95, 0.95]
                else
                    @test term.π == prior
                end
            end
        end
    end

    @testset "Packed genotype inputs" begin
        mktempdir() do tmp
            file = joinpath(tmp, "calls.csv")
            open(file, "w") do io
                println(io, "ID,m1,m2,m3,m4,m5")
                for (i, row) in enumerate(eachrow(calls))
                    println(io, i, ',', join(row, ','))
                end
            end
            prefix = prepare_streaming_genotypes(file; quality_control=false)
            for method in ("BayesC", "BayesR"), annotations in (false, A)
                global mixture_start_input = get_genotypes(prefix; method, storage=:stream, annotations)
                try
                    single = start_term(1)
                    if method == "BayesC"
                        @test all(isapprox.(single.π, 0.95))
                        joint = start_term(2)
                        @test [joint.π[[a, b]] for a in 0:1, b in 0:1] ≈ patterns
                    else
                        @test single.π ≈ classes
                    end
                    if annotations !== false
                        check_probits(single.annotations, method == "BayesC" ? [0.05] : [0.05, 0.40, 0.25])
                    end
                finally
                    close(mixture_start_input)
                end
            end
        end
    end

    @testset "Explicit probabilities take precedence" begin
        for annotations in (false, A)
            global mixture_start_input = load_starts("BayesC"; Pi=0.0, annotations)
            @test all(iszero, start_term(1).π)
            supplied = Dict([0, 0] => 0.4, [1, 0] => 0.3, [0, 1] => 0.1, [1, 1] => 0.2)
            global mixture_start_input = load_starts("BayesC"; Pi=supplied, annotations)
            joint = start_term(2)
            @test all(joint.π[key] ≈ p for (key, p) in supplied)
            if annotations !== false
                check_probits(joint.annotations, [0.6, 1/3, 0.75])
            end
        end
        supplied = [0.8, 0.1, 0.08, 0.02]
        global mixture_start_input = load_starts("BayesR"; Pi=supplied, annotations=A)
        single = start_term(1)
        @test single.π ≈ supplied
        check_probits(single.annotations, [0.2, 0.5, 0.2])
        @test all(p -> p ≈ supplied, eachrow(single.annotations.snp_pi))

        joint_pi = collect(1.0:16.0)
        joint_pi ./= sum(joint_pi)
        global mixture_start_input = load_starts("BayesR"; Pi=joint_pi, estimatePi=false)
        joint = start_term(2)
        @test joint.π ≈ joint_pi
        @test joint.π !== joint_pi
        @test !joint.estimatePi
    end
end
