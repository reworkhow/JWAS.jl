using Test, JWAS, Random, LinearAlgebra, SparseArrays, DataFrames

@testset "Hybrid marker annotations" begin
    # Interleave dense, binary and sparse columns. After QC, the numeric
    # columns have three and two nonzeros respectively out of eight rows.
    A = [ 0.25 0  0.0  1
          0.00 1 -1.5  0
          0.50 0  0.0  1
          0.00 0  0.0  1
          0.00 0  0.0  0
          0.00 0  0.0  1
         -0.25 1  0.75 0
          0.00 0  0.0  1]
    X = hcat(ones(8), A)
    raw = [A[1:2, :]; 0.75 0.5 -2.0 0.5; A[3:end, :]]
    rng = MersenneTwister(171)
    calls = hcat([shuffle(rng, repeat(0:2, 5)) for _ in axes(raw, 1)]...)
    calls[:, 3] .= 1
    data = DataFrame(ID=string.(1:15), y1=randn(rng, 15), y2=randn(rng, 15))

    function load_annotations(method="BayesC", traits=1; annotations=raw, kwargs...)
        G = traits == 1 ? 0.2 : [0.2 0.03; 0.03 0.25]
        Pi = method == "BayesR" ? (traits == 1 ? fill(0.25, 4) : nothing) : traits == 1 ? 0.5 :
             Dict([a, b] => 0.25 for a in (0, 1) for b in (0, 1))
        return get_genotypes(calls, G; method, annotations, Pi, copy_genotypes=true,
            double_precision=true, G_is_marker_variance=true, estimate_variance=false, kwargs...)
    end

    @testset "Classify retained markers and preserve input column order" begin
        for input in (raw, sparse(raw))
            geno = load_annotations(; annotations=input)
            @test geno.markerID == string.([1, 2, 4, 5, 6, 7, 8, 9])
            ann = geno.annotations
            design = ann.design_matrix
            @test design isa JWAS.HybridAnnotationDesign
            @test design isa AbstractMatrix{Float64}
            @test size(design.binary, 2) == 2
            @test size(design.sparse_numeric, 2) == 1
            @test size(design.dense_numeric, 2) == 1
            @test Matrix(design) == X
            @test design[[7, 1, 3], [4, 1, 2]] == X[[7, 1, 3], [4, 1, 2]]
            @test design * collect(1.0:5.0) ≈ X * collect(1.0:5.0)
            @test !ann.shuffle_annotations && ann.order == collect(2:5)
            dense = load_annotations(; annotations=input, annotation_storage=:dense)
            @test dense.annotations.design_matrix isa Matrix{Float64}
            @test dense.annotations.design_matrix == X
        end
        @test_throws ArgumentError load_annotations(; annotation_storage=:unknown)
        @test_throws r"constant" load_annotations(; annotations=sparse(reshape(1:9 .== 3, :, 1)))
        @test_throws r"collinear" load_annotations(; annotations=sparse(raw[:, [2, 2]]))
    end

    @testset "Tall sparse designs and validation beyond the initial sample" begin
        # All three columns have the same extrema. Only two interior values
        # separate them, so finding their rank requires the full QR fallback.
        tall = spzeros(4600, 3)
        tall[1500, :] .= 1
        tall[3333, 2] = tall[4000, 3] = 0.5
        @test isnothing(JWAS.validate_annotation_design(tall))
        @test isnothing(JWAS.validate_annotation_design(Matrix(tall)))
        tall[3333, 2] = 0.0
        @test_throws r"collinear" JWAS.validate_annotation_design(tall)
        for value in (NaN, Inf, -Inf)
            tall[3333, 2] = value
            @test_throws r"finite" JWAS.validate_annotation_design(tall)
        end

        # More than 255 features exercise the wider binary row index.
        rare = sparse(1:260, 1:260, ones(260), 10_000, 260)
        design = JWAS.HybridAnnotationDesign(rare)
        @test Base.summarysize(design) < sizeof(Float64) * length(rare) ÷ 100
        @test isempty(design.dense_numeric) && isempty(design.sparse_numeric)
        b = collect(1.0:261.0)
        mu = zeros(size(rare, 1))
        JWAS.annotation_predict!(mu, design, b, JWAS.AnnotationWorkspace())
        @test mu == b[1] .+ rare * b[2:end]
        rare[260, 260] = 0
        @test design[260, 261] == 1.0
    end

    # Independent coordinate calculation on a dense active subset. Include
    # the intercept draw and variance update to check the random stream.
    function reference_step(coeffs, variance, rows, response, order, shuffled)
        D = X[rows, :]
        mu = D * coeffs
        liability = similar(mu)
        JWAS.sample_binary_annotation_liabilities!(liability, mu, similar(mu), similar(mu),
            response[rows]; latent_sd=1.0)
        residual = liability - mu
        for k in eachindex(coeffs)
            k == 2 && shuffled && shuffle!(order)
            j = k == 1 ? 1 : order[k - 1]
            x = D[:, j]
            residual .+= x .* coeffs[j]
            v = inv(dot(x, x) + (j == 1 ? 0.0 : inv(variance)))
            coeffs[j] = v * dot(x, residual) + sqrt(v) * randn()
            residual .-= x .* coeffs[j]
        end
        return JWAS.sample_annotation_effect_variance(coeffs)
    end

    @testset "Intercept first and a fresh slope order for each regression" begin
        response = [1, 0, 1, 0, 0, 1, 0, 1]
        for method in ("BayesC", "BayesR"), shuffled in (false, true), storage in (:auto, :dense)
            geno = load_annotations(method; shuffle_annotations=shuffled, annotation_storage=storage)
            ann = geno.annotations
            order = collect(2:5)
            geno.δ = [response]
            binary = method == "BayesC"
            if !binary
                # Direct calls to the step helper may start with new slopes.
                ann.coefficients[2:5, 2] .= [0.2, -0.15, 0.05, 0.1]
            end
            # Vary the subset to catch stale row maps. The second subset
            # has no nonzeros for either the first binary or sparse slope.
            subsets = ([1, 2, 4, 7, 8], [1, 3, 5], [2, 3, 8])
            for (seed, subset) in zip((171, 549, 910), subsets)
                rows = binary ? collect(1:8) : subset
                coeffs = copy(binary ? ann.coefficients : ann.coefficients[:, 2])
                variance = binary ? ann.variance : ann.variance[2]
                Random.seed!(seed)
                expected = reference_step(coeffs, variance, rows, response, order, shuffled)
                next_draw = rand()
                Random.seed!(seed)
                if binary
                    JWAS.update_marker_annotation_model!(geno)
                else
                    JWAS.sample_nested_annotation_probit_step!(ann, 2, response, rows)
                end
                @test rand() == next_draw
                @test ann.order == order
                @test (binary ? ann.coefficients : ann.coefficients[:, 2]) ≈ coeffs atol=1e-12
                @test (binary ? ann.variance : ann.variance[2]) ≈ expected atol=1e-12
                @test (binary ? ann.mu : ann.mu[:, 2]) ≈ X * coeffs atol=1e-12
            end
            if !binary
                before = copy(ann.coefficients)
                Random.seed!(88)
                expected = rand()
                Random.seed!(88)
                JWAS.sample_nested_annotation_probit_step!(ann, 2, response, Int[])
                @test rand() == expected
                @test ann.order == order && ann.coefficients == before
            end
        end
    end

    @testset "Independent model state and production coefficient summaries" begin
        mktempdir() do tmp
            for method in ("BayesC", "BayesR"), traits in (1, 2)
                equation = join(["y$t = intercept + hybrid_test_geno" for t in 1:traits], "\n")
                R = traits == 1 ? 1.0 : [1.0 0.2; 0.2 1.0]
                function fit(storage, shuffled; blocks=false, independent=false)
                    global hybrid_test_geno = load_annotations(method, traits;
                        annotation_storage=storage, shuffle_annotations=shuffled)
                    model = build_model(equation, R; estimate_variance=false)
                    ann = only(model.M).annotations
                    other = only(build_model(equation, R; estimate_variance=false).M).annotations
                    @test ann.shuffle_annotations == shuffled
                    @test ann.design_matrix === other.design_matrix === hybrid_test_geno.annotations.design_matrix
                    @test ann.order !== other.order && ann.coefficients !== other.coefficients
                    @test ann.work.residual !== other.work.residual && ann.work.positions !== other.work.positions
                    output = runMCMC(model, copy(data); seed=171, chain_length=blocks === false ? 6 : 12,
                        fast_blocks=blocks, independent_blocks=independent, burnin=2,
                        output_samples_frequency=1, output_folder=tempname(tmp),
                        outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                        printout_model_info=false)
                    @test other.order == collect(2:5) && all(iszero, other.liability)
                    table = output["annotation coefficients hybrid_test_geno"]
                    @test unique(table.Annotation) == ["Intercept"; ["Annotation_$i" for i in 1:4]]
                    @test all(isfinite, table.Estimate)
                    return table
                end
                dense, hybrid = fit(:dense, false), fit(:auto, false)
                @test hybrid.Estimate ≈ dense.Estimate atol=1e-10
                @test hybrid.SD ≈ dense.SD atol=1e-10
                fit(:auto, true)
                for independent in (false, true)
                    fit(:auto, true; blocks=[1, 3, 5, 7], independent)
                end
            end
        end
    end
end
