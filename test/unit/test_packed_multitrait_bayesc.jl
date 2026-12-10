using Test
using JWAS
using DataFrames
using Random

if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
end

@testset "Packed multi-trait BayesC" begin
    use_metal = get(ENV, "RUN_METAL_TESTS", "false") == "true"
    mktempdir() do tmpdir
        rng = MersenneTwister(619)
        n = 19
        marker_ids = ["snp8", "200", "snp2", "-7", "snp6", "2", "snp5", "snp10", "snp1", "snp7"]
        p = length(marker_ids)
        ids = ["animal$i" for i in 1:n]

        # Each polymorphic marker starts with mean one. Leave an odd final packed byte,
        # an imputed genotype, and a marker removed by QC between retained markers.
        balanced = [fill(0, 9); 1; fill(2, 9)]
        calls = hcat([shuffle(rng, balanced) for _ in marker_ids]...)
        calls[findfirst(==(1), calls[:, end]), end] = 9
        raw_calls = hcat(calls[:, 1:3], fill(1, n), calls[:, 4:end])
        raw_markers = [marker_ids[1:3]; "constant_marker"; marker_ids[4:end]]
        genotype_file = joinpath(tmpdir, "genotypes.csv")
        open(genotype_file, "w") do io
            println(io, join(["ID"; raw_markers], ','))
            for i in eachindex(ids)
                println(io, ids[i], ',', join(view(raw_calls, i, :), ','))
            end
        end
        prefix = JWAS.prepare_streaming_genotypes(genotype_file;
            output_prefix=joinpath(tmpdir, "packed"), quality_control=true, center=true)

        phenotypes = DataFrame(ID=ids)
        trait_names = ["y1", "y2", "y3"]
        for (trait, name) in enumerate(trait_names)
            y = Union{Missing,Float32}[
                0.45f0 * (calls[i, trait] - 1) + randn(rng, Float32) for i in 1:n
            ]
            y[[trait + 1, 3 * trait + 6]] .= missing
            phenotypes[!, name] = y
        end
        annotations = hcat(Float64.(isodd.(eachindex(raw_markers))), randn(rng, length(raw_markers)))
        cpu_cache = joinpath(tmpdir, "packed-cpu.gram")
        metal_cache = joinpath(tmpdir, "packed-metal.gram")
        block_starts = [1, 4, 8]

        function fit(ntraits, annotation_matrix, sampler, fast_blocks, storage;
                     packed_compute=:cpu, packed_gram_cache=nothing,
                     constraint=false, independent_blocks=false, memory_guard_ratio=0.8)
            source = storage === :stream ? prefix : genotype_file
            G = [i == j ? 0.11 : 0.025 for i in 1:ntraits, j in 1:ntraits]
            R = [i == j ? 0.95 : 0.25 for i in 1:ntraits, j in 1:ntraits]
            states = collect(Iterators.product(fill((0.0, 1.0), ntraits)...))
            Pi = Dict(collect(state) => 1.0 / length(states) for state in states)
            starting_value = zeros(Float32, p, ntraits)
            for trait in 1:ntraits
                starting_value[[1, p], trait] = Float32[0.08, -0.025] * trait
            end
            global packed_mt_test_geno = get_genotypes(
                source, G; method="BayesC", storage, Pi, estimatePi=true,
                quality_control=true, G_is_marker_variance=true, constraint,
                annotations=annotation_matrix, multi_trait_sampler=sampler,
                starting_value=vec(starting_value),
            )
            try
                formulas = ["$name = intercept + packed_mt_test_geno" for name in trait_names[1:ntraits]]
                model = build_model(join(formulas, '\n'), R)
                data = select(phenotypes, "ID", trait_names[1:ntraits]...)
                folder = tempname(tmpdir)
                output = runMCMC(
                    model, data; chain_length=13, burnin=3, output_samples_frequency=2,
                    seed=781, fast_blocks, independent_blocks, packed_compute, packed_block_size=3,
                    packed_gram_cache, output_folder=folder, outputEBV=false,
                    output_heritability=false, output_marker_effect_samples=false,
                    printout_model_info=false, memory_guard_ratio,
                )
                @test countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) == 6
                if storage === :stream
                    @test size(only(model.M).genotypes) == (n, 0)
                end
                return output
            finally
                if storage === :stream
                    JWAS.close_streaming_backend!(packed_mt_test_geno.stream_backend)
                end
                global packed_mt_test_geno = nothing
            end
        end

        function normalize_marker(id)
            name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
            return occursin(r"^[+-]?\d+(?:\.0+)?$", name) ? string(parse(Int, first(split(name, '.')))) : name
        end

        function join_outputs(left, right, key_columns, expected_keys)
            for table in (left, right)
                @test nrow(table) == length(expected_keys)
                keys = Tuple.(eachrow(select(table, key_columns)))
                @test allunique(keys)
                @test Set(keys) == expected_keys
            end
            joined = innerjoin(left, right; on=key_columns, makeunique=true, validate=(true, true))
            @test nrow(joined) == length(expected_keys)
            @test Set(Tuple.(eachrow(select(joined, key_columns)))) == expected_keys
            return joined
        end

        function compare_estimates(joined)
            for field in (:Estimate, :SD)
                left = joined[!, field]
                right = joined[!, Symbol(field, "_1")]
                @test all(isfinite, left) && all(isfinite, right)
                @test all(isapprox.(left, right; atol=2e-4, rtol=2e-4))
            end
        end

        function compare_outputs(dense, packed, ntraits, annotated)
            traits = trait_names[1:ntraits]
            marker_key = "marker effects packed_mt_test_geno"
            left, right = copy(dense[marker_key]), copy(packed[marker_key])
            for table in (left, right)
                table.Marker_ID = normalize_marker.(table.Marker_ID)
            end
            expected_markers = Set((trait, marker) for trait in traits for marker in marker_ids)
            markers = join_outputs(left, right, [:Trait, :Marker_ID], expected_markers)
            for (trait, marker) in zip(traits, marker_ids[[1, 5, p]])
                match_key(row) = row.Trait == trait && row.Marker_ID == marker
                row = only(eachrow(filter(match_key, markers)))
                @test row.Estimate == only(filter(match_key, left).Estimate)
                @test row.Estimate_1 == only(filter(match_key, right).Estimate)
            end
            compare_estimates(markers)
            @test markers.Model_Frequency == markers.Model_Frequency_1
            @test any(!iszero, markers.Estimate)

            covariance_key = "residual variance"
            expected_covariances = Set((a * "_" * b,) for a in traits for b in traits)
            covariances = join_outputs(dense[covariance_key], packed[covariance_key],
                [:Covariance], expected_covariances)
            compare_estimates(covariances)

            pi_key = "pi_packed_mt_test_geno"
            left_pi, right_pi = copy(dense[pi_key]), copy(packed[pi_key])
            for table in (left_pi, right_pi)
                table.State = [join(Int.(state), "") for state in table.π]
            end
            states = Iterators.product(fill((0, 1), ntraits)...)
            expected_states = Set((join(state, ""),) for state in states)
            pi = join_outputs(select(left_pi, Not(:π)), select(right_pi, Not(:π)), [:State], expected_states)
            compare_estimates(pi)
            @test sum(pi.Estimate_1) ≈ 1.0

            if annotated
                key = "annotation coefficients packed_mt_test_geno"
                names = ["Intercept", "Annotation_1", "Annotation_2"]
                steps = ["step1_zero_vs_active", "step2_11_vs_singleton", "step3_10_vs_01"]
                expected_coefficients = Set((name, step) for name in names for step in steps)
                coefficients = join_outputs(dense[key], packed[key], [:Annotation, :Step],
                    expected_coefficients)
                compare_estimates(coefficients)
                @test all(>(0), coefficients.SD_1)
            end
        end

        for (ntraits, annotation_matrix) in ((2, annotations), (3, false)), sampler in (:I, :II),
            fast_blocks in (false, block_starts)
            @testset "$ntraits traits, sampler $sampler, fast blocks $(fast_blocks !== false)" begin
                annotated = annotation_matrix !== false
                dense = fit(ntraits, annotation_matrix, sampler, fast_blocks, :dense)
                cpu = fit(ntraits, annotation_matrix, sampler, fast_blocks, :stream;
                    packed_gram_cache=fast_blocks === false ? nothing : cpu_cache)
                compare_outputs(dense, cpu, ntraits, annotated)
                if use_metal
                    cache = fast_blocks === false ? nothing : metal_cache
                    metal = fit(ntraits, annotation_matrix, sampler, fast_blocks, :stream;
                        packed_compute=:metal, packed_gram_cache=cache)
                    compare_outputs(dense, metal, ntraits, annotated)
                end
            end
        end

        @testset "Fast-block cache replay" begin
            cache_backends = use_metal ? ((cpu_cache, :cpu, :metal), (metal_cache, :metal, :cpu)) :
                                        ((cpu_cache, :cpu, :cpu),)
            for (cache, original_compute, replay_compute) in cache_backends
                @test isfile(cache)
                identity = stat(cache)
                cache_bytes = read(cache)
                first = fit(2, annotations, :II, block_starts, :stream;
                    packed_compute=original_compute, packed_gram_cache=cache)
                replay = fit(2, annotations, :II, block_starts, :stream;
                    packed_compute=replay_compute, packed_gram_cache=cache)
                compare_outputs(first, replay, 2, true)
                @test read(cache) == cache_bytes
                @test stat(cache).inode == identity.inode
                @test stat(cache).mtime == identity.mtime
            end
        end

        @testset "Unsupported joint sampler modes leave the cache untouched" begin
            unused_cache = joinpath(tmpdir, "unused.gram")
            for (setting, diagnostic) in (((; constraint=true), "constraint"),
                                          ((; independent_blocks=true), "sequential"))
                message = try
                    fit(3, false, :I, block_starts, :stream;
                        packed_gram_cache=unused_cache, setting...)
                    ""
                catch error
                    sprint(showerror, error)
                end
                @test occursin(diagnostic, lowercase(message))
                @test !ispath(unused_cache)
            end
        end

        @testset "Memory guard runs before allocating or saving fast blocks" begin
            for compute in (use_metal ? (:cpu, :metal) : (:cpu,))
                cache = joinpath(tmpdir, "guard-$compute.gram")
                message = try
                    fit(2, annotations, :I, block_starts, :stream; packed_compute=compute,
                        packed_gram_cache=cache, memory_guard_ratio=eps(Float64))
                    ""
                catch error
                    sprint(showerror, error)
                end
                @test occursin("Estimated marker memory usage exceeds", message)
                @test occursin("annotation_state=", message)
                @test !ispath(cache)
            end
        end
    end
end
