using Test
using JWAS
using DataFrames
using Random

if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
end

@testset "Packed Bayesian marker samplers" begin
    use_metal = get(ENV, "RUN_METAL_TESTS", "false") == "true"
    mktempdir() do tmpdir
        rng = MersenneTwister(20261209)
        n = 17
        marker_ids = ["snp8", "200", "snp2", "-7", "snp6", "2", "snp5", "snp10", "snp1", "snp7"]
        p = length(marker_ids)
        ids = ["animal$i" for i in 1:n]
        balanced = [fill(0, 8); 1; fill(2, 8)]
        calls = hcat([shuffle(rng, balanced) for _ in 1:p]...)
        calls[findfirst(==(1), calls[:, end]), end] = 9
        centered = Float32.(calls .- 1)
        centered[centered .== 8] .= 0
        y = randn(rng, Float32, n) .+ 0.45f0 .* centered[:, 1]
        phenotypes = DataFrame(ID=ids, y=y)
        genotype_file = joinpath(tmpdir, "genotypes.csv")
        open(genotype_file, "w") do io
            println(io, join(["ID"; marker_ids], ','))
            for i in eachindex(ids)
                println(io, ids[i], ',', join(view(calls, i, :), ','))
            end
        end
        prefix = JWAS.prepare_streaming_genotypes(
            genotype_file; output_prefix=joinpath(tmpdir, "packed"), quality_control=false, center=true)
        cache = joinpath(tmpdir, "genotypes.gram")
        starting = zeros(Float32, p)
        starting[[1, 5, p]] = Float32[0.10, -0.05, 0.08]

        always_included(method) = method in ("BayesA", "BayesL", "RR-BLUP")

        function fit(method, storage, compute, fast_blocks, annotations, seed;
                     data=phenotypes, double_precision=false, kwargs...)
            source = storage === :stream ? prefix : genotype_file
            Pi = method == "BayesR" ? [0.50, 0.22, 0.18, 0.10] : 0.6
            global alphabet_test_geno = get_genotypes(
                source, 0.07; method, storage, Pi, estimatePi=true, annotations,
                G_is_marker_variance=true, estimate_variance=true, center=true, double_precision,
                quality_control=(storage === :dense), MAF=0.0, starting_value=copy(starting))
            try
                model = build_model("y = intercept + alphabet_test_geno", 1.0)
                folder = tempname(tmpdir)
                output = runMCMC(
                    model, copy(data); chain_length=24, burnin=4, seed, fast_blocks, double_precision,
                    packed_compute=compute, packed_block_size=3, output_samples_frequency=2,
                    packed_gram_cache=(storage === :stream && fast_blocks !== false ? cache : nothing),
                    output_folder=folder, outputEBV=false, output_heritability=false,
                    output_marker_effect_samples=false, printout_model_info=false, kwargs...)
                @test countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == 11
                @test countlines(joinpath(folder, "MCMC_samples_marker_effects_variances_alphabet_test_geno.txt")) == 10
                if storage === :stream
                    @test size(only(model.M).genotypes) == (n, 0)
                end
                if always_included(method)
                    @test all(iszero, only(model.M).π)
                    @test only(model.M).estimatePi == false
                    @test all(isone, output["marker effects alphabet_test_geno"].Model_Frequency)
                end
                if method in ("BayesL", "RR-BLUP") && storage === :dense && fast_blocks !== false
                    term = only(model.M)
                    @test all(block -> parent(block) === term.genotypes, term.MArray)
                end
                if method == "BayesL"
                    @test all(scale -> isfinite(scale) && scale > 0, only(model.M).gammaArray)
                end
                return output
            finally
                if storage === :stream
                    JWAS.close_streaming_backend!(alphabet_test_geno.stream_backend)
                end
                global alphabet_test_geno = nothing
            end
        end

        function normalize(id)
            name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
            if occursin(r"^[+-]?\d+(?:\.0+)?$", name)
                return string(parse(Int, first(split(name, '.'))))
            end
            return name
        end
        function compare_outputs(reference, result, method, annotations)
            key = "marker effects alphabet_test_geno"
            left, right = copy(reference[key]), copy(result[key])
            for table in (left, right)
                table.Marker_ID = normalize.(table.Marker_ID)
                @test nrow(table) == p
                @test allunique(table.Marker_ID)
                @test Set(table.Marker_ID) == Set(marker_ids)
            end
            joined = innerjoin(left, right; on=:Marker_ID, makeunique=true, validate=(true, true))
            @test nrow(joined) == p
            @test Set(joined.Marker_ID) == Set(marker_ids)
            for marker in marker_ids[[1, 5, end]]
                row = only(eachrow(filter(:Marker_ID => ==(marker), joined)))
                @test row.Estimate == only(left.Estimate[left.Marker_ID .== marker])
                @test row.Estimate_1 == only(right.Estimate[right.Marker_ID .== marker])
            end
            for field in (:Estimate, :SD)
                @test all(isapprox.(joined[!, field], joined[!, Symbol(field, "_1")]; atol=5e-5, rtol=1e-4))
            end
            @test joined.Model_Frequency == joined.Model_Frequency_1
            @test any(!iszero, joined.Estimate)
            if method == "BayesR"
                for field in (:Class1_Frequency, :Class2_Frequency, :Class3_Frequency, :Class4_Frequency)
                    @test joined[!, field] == joined[!, Symbol(field, "_1")]
                end
                @test all(isapprox.(joined.Class1_Frequency .+ joined.Class2_Frequency .+
                                   joined.Class3_Frequency .+ joined.Class4_Frequency, 1.0))
            end

            rvar = "residual variance"
            @test reference[rvar].Estimate ≈ result[rvar].Estimate atol=5e-5
            if !always_included(method)
                pi_key = "pi_alphabet_test_geno"
                @test reference[pi_key].π == result[pi_key].π
                @test reference[pi_key].Estimate ≈ result[pi_key].Estimate atol=5e-5
                @test all(>(0), result[pi_key].SD)
            end
            if annotations !== false
                key = "annotation coefficients alphabet_test_geno"
                coefficients = innerjoin(reference[key], result[key]; on=[:Annotation, :Step],
                                         makeunique=true, validate=(true, true))
                @test nrow(coefficients) == 3 * (size(annotations, 2) + 1)
                @test coefficients.Estimate ≈ coefficients.Estimate_1 atol=5e-5
                @test all(>(0), coefficients.SD_1)
            end
        end

        for (label, method, annotations) in (
            ("BayesA", "BayesA", false),
            ("BayesB", "BayesB", false),
            ("BayesR", "BayesR", false),
            ("Annotated BayesR", "BayesR", randn(rng, p, 2)),
            ("BayesL", "BayesL", false),
            ("RR-BLUP", "RR-BLUP", false),
        ), (schedule, fast_blocks) in (("ordinary", false), ("fast blocks", [1, 4, 8]))
            @testset "$label $schedule" begin
                seed = 917
                dense = fit(method, :dense, :cpu, fast_blocks, annotations, seed)
                cpu = fit(method, :stream, :cpu, fast_blocks, annotations, seed)
                compare_outputs(dense, cpu, method, annotations)
                if use_metal
                    metal = fit(method, :stream, :metal, fast_blocks, annotations, seed)
                    compare_outputs(dense, metal, method, annotations)
                end
            end
        end

        @testset "Gaussian fast blocks with weighted Float64 genotypes" begin
            weighted = copy(phenotypes)
            weighted.weights = [isodd(i) ? 0.5 : 2.0 for i in 1:n]
            for method in ("BayesL", "RR-BLUP")
                options = (; data=weighted, double_precision=true, heterogeneous_residuals=true)
                dense = fit(method, :dense, :cpu, false, false, 83; options...)
                # Width one gives the same ordered marker visits as an ordinary sweep.
                blocks = fit(method, :dense, :cpu, collect(1:p), false, 83; options...)
                compare_outputs(dense, blocks, method, false)
                @test_throws ArgumentError fit(method, :dense, :cpu, [1, 5], false, 83;
                                                independent_blocks=true)
            end
        end
    end
end
