using Test, JWAS, DataFrames, Distributions, Random

@testset "Annotated two-trait BayesR starting Pi" begin
    rng = MersenneTwister(168)
    n, p = 30, 12
    calls = rand(rng, 0:2, n, p)
    annotations = hcat(repeat([0, 1], p ÷ 2), randn(rng, p))
    data = DataFrame(ID=string.(1:n), y1=randn(rng, n), y2=randn(rng, n))
    eq = "y1 = intercept + annotated_r_start; y2 = intercept + annotated_r_start"
    load_start(Pi; kwargs...) = get_genotypes(calls; method="BayesR", annotations,
        Pi, quality_control=false, kwargs...)

    # The joint table is asymmetric and is not a product of the marginal
    # magnitude probabilities. All 16 entries must survive model construction.
    row = [44, 7, 5, 2, 3, 1, 2, 4, 3, 9, 2, 1, 3, 6, 8, 0] ./ 100
    for mode in (:auto, :dense)
        supplied = copy(row)
        global annotated_r_start = load_start(supplied; annotation_storage=mode,
                                              shuffle_annotations=true)
        @test annotated_r_start.annotations.snp_pi === false
        supplied .= 0
        term = only(build_model(eq).M)
        ann = term.annotations
        @test term.π == row
        @test ann.snp_pi == repeat(permutedims(row), p, 1)
        @test ann.shuffle_annotations
        @test cdf.(Normal(), ann.coefficients[1, :]) ≈
              [0.56, 36/56, 14/20, 27/50, 16/27, 27/42, 14/27]
        @test all(iszero, ann.coefficients[2:end, :])
        @test ann.mu ≈ ann.design_matrix * ann.coefficients
        ann.snp_pi .= 0
        term.π .= 0
        rebuilt = only(build_model(eq).M)
        @test rebuilt.π == annotated_r_start.π == row
        @test rebuilt.annotations.snp_pi == repeat(permutedims(row), p, 1)
        @test_throws r"Single-trait annotated BayesR" build_model("y1 = intercept + annotated_r_start")
    end

    @testset "Conditional splits on the boundary" begin
        # Undefined splits use defaults, defined zero and one splits use
        # finite bounds. In both cases the original joint probabilities stand.
        for (idx, expected) in ((1, [0, 0.6, 0.5, 0.4, 0.25, 0.4, 0.25]),
                                (2, [1, 0, 1, 0, 0.25, 0.4, 0.25]),
                                (16, [1, 1, 0.5, 1, 1, 1, 1]))
            point = zeros(16)
            point[idx] = 1
            global annotated_r_start = load_start(point)
            ann = only(build_model(eq).M).annotations
            @test all(isfinite, ann.mu)
            @test cdf.(Normal(), ann.coefficients[1, :]) ≈ expected atol=1e-14
            @test all(==(point), eachrow(ann.snp_pi))
        end
    end

    @testset "Validation and legacy starts" begin
        @test_throws r"length 4.*16" load_start(fill(1/15, 15))
        @test_throws r"sum to one" load_start(row ./ 2)
        for invalid in (-0.01, NaN, Inf, missing)
            @test_throws r"finite" load_start([row[1:15]; invalid])
        end
        for pi in (nothing, 0.0, [0.7, 0.1, 0.1, 0.1])
            global annotated_r_start = load_start(pi)
            model = if pi isa AbstractVector
                @test_logs (:warn, r"four-element.*16-element") build_model(eq)
            else
                @test_logs min_level=Base.CoreLogging.Warn build_model(eq)
            end
            @test only(model.M).π == JWAS.annotated_bayesr_mt_default_row()
        end
    end

    @testset "First sweep and transition to the annotation model" begin
        # Only (2,3) and (4,2) have mass. The probit approximation would
        # also allow (2,2) and (4,3) and change the covariance denominator.
        pi = zeros(16)
        pi[[9, 14]] .= 0.5
        G = [0.25 0.02; 0.02 0.3]
        global annotated_r_start = get_genotypes(calls, G; method="BayesR", annotations,
            Pi=pi, estimate_variance=false, quality_control=false)
        cross = (sqrt(0.01 * 0.1) + sqrt(1.0 * 0.01)) / 2
        moments = [0.505 cross; cross 0.055]
        mktempdir() do tmp
            for (blocks, independent) in ((false, false), ([1, 5, 9], false), ([1, 5, 9], true))
                model = build_model(eq)
                runMCMC(model, copy(data); chain_length=1, output_samples_frequency=1,
                    fast_blocks=blocks, independent_blocks=independent, seed=168,
                    output_folder=tempname(tmp), outputEBV=false, output_heritability=false,
                    output_marker_effect_samples=false, printout_model_info=false)
                term = only(model.M)
                @test term.G.val ≈ G ./ (term.sum2pq .* moments) rtol=1e-6
                @test all(pair -> pair in ((2, 3), (4, 2)), zip(term.δ...))
                @test all(>(0), term.annotations.snp_pi)
                @test vec(sum(term.annotations.snp_pi; dims=2)) ≈ ones(p)
                @test term.π ≈ vec(sum(term.annotations.snp_pi; dims=1)) ./ p
                @test annotated_r_start.π == pi
            end
        end
    end
end
