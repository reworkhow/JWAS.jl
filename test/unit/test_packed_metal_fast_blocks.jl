using Test
using JWAS
using DataFrames
using Random

function run_metal_block_test(input, phenotypes, output_folder;
                              storage=:stream, center=true, pi=0.15, starting_value=false,
                              seed=73, chain_length=12, fast_blocks=true, packed_gram_cache=nothing,
                              packed_compute=(storage === :stream ? :metal : :cpu), kwargs...)
    global packed_metal_block_test_genotypes = get_genotypes(
        input, 0.015; method="BayesC", storage, center, Pi=pi, estimatePi=false,
        G_is_marker_variance=true, estimate_variance=false,
        quality_control=(storage === :dense), MAF=0.0, starting_value)
    try
        model = build_model("y = intercept + packed_metal_block_test_genotypes", 1.0;
                            estimate_variance=false)
        return runMCMC(
            model, copy(phenotypes); chain_length, seed, fast_blocks, packed_gram_cache,
            packed_compute, output_folder, outputEBV=false,
            output_heritability=false, output_marker_effect_samples=false,
            printout_model_info=false, kwargs...)
    finally
        if storage === :stream
            JWAS.close_streaming_backend!(packed_metal_block_test_genotypes.stream_backend)
        end
        global packed_metal_block_test_genotypes = nothing
    end
end

function metal_block_test_error(f)
    try
        f()
        return ""
    catch err
        return lowercase(sprint(showerror, err))
    end
end

function normalize_metal_block_marker(id)
    name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
    if occursin(r"^[+-]?\d+(?:\.0+)?$", name)
        return string(parse(Int, first(split(name, '.'))))
    end
    return name
end

function join_metal_block_test_markers(left, right, marker_ids)
    expected = normalize_metal_block_marker.(marker_ids)
    key = "marker effects packed_metal_block_test_genotypes"
    left_markers = select(left[key], :Marker_ID, :Estimate, :SD, :Model_Frequency)
    right_markers = select(right[key], :Marker_ID, :Estimate, :SD, :Model_Frequency)
    for markers in (left_markers, right_markers)
        markers.Marker_ID = normalize_metal_block_marker.(markers.Marker_ID)
        @test nrow(markers) == length(expected)
        @test allunique(markers.Marker_ID)
        @test Set(markers.Marker_ID) == Set(expected)
    end
    joined = innerjoin(left_markers, right_markers; on=:Marker_ID, makeunique=true,
                       validate=(true, true))
    @test nrow(joined) == length(expected)
    @test Set(joined.Marker_ID) == Set(expected)
    for marker in expected[[1, cld(length(expected), 2), end]]
        row = only(eachrow(filter(:Marker_ID => ==(marker), joined)))
        @test row.Estimate == only(left_markers.Estimate[left_markers.Marker_ID .== marker])
        @test row.Estimate_1 == only(right_markers.Estimate[right_markers.Marker_ID .== marker])
    end
    return joined
end

@testset "Packed Gram cache is reserved for Metal fast blocks" begin
    mktempdir() do tmpdir
        calls = Float32[0 1 2; 1 2 1; 2 0 0; 1 1 1]
        phenotypes = DataFrame(ID=string.(1:4), y=Float32[0.5, -0.2, 0.8, -0.4])
        cache = joinpath(tmpdir, "cpu.gram")
        message = metal_block_test_error() do
            run_metal_block_test(calls, phenotypes, joinpath(tmpdir, "cpu");
                                 storage=:dense, packed_gram_cache=cache)
        end
        @test occursin("packed_gram_cache", message)
        @test !ispath(cache)
    end
end

if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
    Metal.functional() || error("RUN_METAL_TESTS requires a functional Metal device.")

    @testset "Contiguous Metal Gram slabs include the final partial rows" begin
        mktempdir() do tmpdir
            extension = Base.get_extension(JWAS, :JWASMetalExt)
            slab_rows = extension.FAST_GRAM_SLAB_ROWS
            n, p = slab_rows + 73, 7
            calls = rand(MersenneTwister(812), 0:2, n, p)
            final_rows = (slab_rows+1):n
            # Leave correlated pairs in each block so the final slab contributes off-diagonal values.
            calls[final_rows, 2] .= calls[final_rows, 1]
            calls[final_rows, 7] .= calls[final_rows, 5]

            genotype_file = joinpath(tmpdir, "genotypes.csv")
            open(genotype_file, "w") do io
                println(io, join(["ID"; ["snp$j" for j in 1:p]], ','))
                for i in 1:n
                    println(io, i, ',', join(view(calls, i, :), ','))
                end
            end
            prefix = JWAS.prepare_streaming_genotypes(
                genotype_file; output_prefix=joinpath(tmpdir, "packed"),
                quality_control=false, center=true)
            centered = Float64.(calls)
            centered .-= sum(centered; dims=1) ./ n
            expected = Float64[]
            for columns in (1:4, 5:7)
                block = view(centered, :, columns)
                append!(expected, vec(transpose(block) * block))
            end

            backend = JWAS.load_streaming_backend(prefix)
            try
                workspace = extension.make_fast_block_workspace(backend, [1, 5], nothing)
                @test length(workspace.grams) == length(expected)
                @test all(isapprox.(workspace.grams, expected; atol=0.01, rtol=1e-5))
            finally
                JWAS.close_streaming_backend!(backend)
            end
        end
    end

    @testset "Packed Metal fast blocks and Gram cache" begin
        mktempdir() do tmpdir
            rng = MersenneTwister(20261207)
            n, p = 13, 8
            # Balanced columns make centering exact while leaving nonzero cross-products.
            genotypes = [fill(0, 6); 1; fill(2, 6)]
            calls = hcat([shuffle(rng, genotypes) for _ in 1:p]...)
            calls[:, 2] = calls[:, 1]
            calls[findfirst(==(1), calls[:, p]), p] = 9
            ids = ["animal$i" for i in 1:n]
            marker_ids = ["snp8", "200", "snp2", "-7", "snp6", "2", "snp5", "snp10"]
            genotype_file = joinpath(tmpdir, "genotypes.csv")
            open(genotype_file, "w") do io
                println(io, join(["ID"; marker_ids], ','))
                for i in 1:n
                    println(io, ids[i], ',', join(view(calls, i, :), ','))
                end
            end
            phenotypes = DataFrame(ID=ids, y=randn(rng, Float32, n))
            starting_value = zeros(Float32, p)
            starting_value[[1, 4, p]] = Float32[0.10, -0.05, 0.08]
            prefix = JWAS.prepare_streaming_genotypes(
                genotype_file; output_prefix=joinpath(tmpdir, "packed"),
                quality_control=false, center=true)
            cache = joinpath(tmpdir, "genotypes.gram")

            @testset "Default interval counts complete Metal passes" begin
                out = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "interval");
                                           chain_length=2010, burnin=658)
                meta = only(eachrow(out["MCMC metadata"]))
                @test (meta.effective_passes, meta.output_samples_frequency, meta.retained_draws) == (670, 1, 12)
                @test countlines(joinpath(tmpdir, "interval", "MCMC_samples_residual_variance.txt")) == 13
            end

            @testset "Default and numeric widths share a reusable cache" begin
                # sqrt(13) gives widths 3, 3, 2. Numeric/default chain length counts Gibbs visits.
                fresh = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "fresh");
                                             fast_blocks=true, packed_gram_cache=cache, starting_value)
                @test isfile(cache)
                original = read(cache)
                @test !isempty(original)
                cache_stat = stat(cache)
                reused = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "reused");
                                              fast_blocks=3, packed_gram_cache=cache, starting_value)
                @test read(cache) == original
                @test stat(cache).inode == cache_stat.inode
                @test stat(cache).mtime == cache_stat.mtime
                joined = join_metal_block_test_markers(fresh, reused, marker_ids)
                @test joined.Estimate == joined.Estimate_1
                @test joined.SD == joined.SD_1
                @test joined.Model_Frequency == joined.Model_Frequency_1
                for run in ("fresh", "reused")
                    @test countlines(joinpath(tmpdir, run, "MCMC_samples_residual_variance.txt")) == 5
                end

                incompatible = metal_block_test_error() do
                    # Widths 3, 2, 3 have the same dimensions and number of Gram values.
                    run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "incompatible");
                                         fast_blocks=[1, 4, 6], packed_gram_cache=cache, starting_value)
                end
                @test occursin("block layout", incompatible)
                @test read(cache) == original

                # Mutate loaded inputs in isolation so the Gram header is tested
                # even when the streaming manifest authenticates its sidecars.
                backend = JWAS.load_streaming_backend(prefix)
                try
                    extension = Base.get_extension(JWAS, :JWASMetalExt)
                    for values in (backend.marker_means, backend.xpRinvx)
                        saved = values[1]
                        values[1] = nextfloat(saved)
                        @test_throws r"genotype input" extension.make_fast_block_workspace(backend, [1, 4, 7], cache)
                        values[1] = saved
                    end
                finally
                    JWAS.close_streaming_backend!(backend)
                end
                @test read(cache) == original

                damaged_cache = joinpath(tmpdir, "damaged.gram")
                damaged = copy(original)
                damaged[end] = xor(damaged[end], 0x01)
                write(damaged_cache, damaged)
                corruption = metal_block_test_error() do
                    run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "corruption");
                                         fast_blocks=3, packed_gram_cache=damaged_cache, starting_value)
                end
                @test occursin("checksum", corruption)
                @test read(damaged_cache) == damaged

                for (label, options, expected) in (
                    ("ordinary", (; fast_blocks=false, packed_gram_cache=cache), "packed_gram_cache"),
                    ("independent", (; independent_blocks=true), "sequential"),
                    ("double", (; double_precision=true), "float32"),
                )
                    invalid = metal_block_test_error() do
                        run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, label);
                                             starting_value, options...)
                    end
                    @test occursin(expected, invalid)
                end
                @test read(cache) == original
            end

            @testset "CPU and Metal can load each other's Gram cache" begin
                metal_stamp = stat(cache)
                cpu_reuse = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "cpu-reuse");
                    packed_compute=:cpu, packed_gram_cache=cache, starting_value)
                @test stat(cache).inode == metal_stamp.inode
                @test stat(cache).mtime == metal_stamp.mtime

                cpu_cache = joinpath(tmpdir, "cpu-built.gram")
                cpu_fresh = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "cpu-fresh");
                    packed_compute=:cpu, packed_gram_cache=cpu_cache, starting_value)
                cpu_stamp = stat(cpu_cache)
                metal_reuse = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "metal-reuse");
                    packed_gram_cache=cpu_cache, starting_value)
                @test stat(cpu_cache).inode == cpu_stamp.inode
                @test stat(cpu_cache).mtime == cpu_stamp.mtime
                for (left, right) in ((cpu_reuse, cpu_fresh), (cpu_fresh, metal_reuse))
                    joined = join_metal_block_test_markers(left, right, marker_ids)
                    @test all(isapprox.(joined.Estimate, joined.Estimate_1; atol=5e-5, rtol=1e-4))
                    @test joined.Model_Frequency == joined.Model_Frequency_1
                end
            end

            @testset "Explicit irregular blocks agree with the dense sampler" begin
                # Starts produce widths 3, 2, 3. Explicit starts count outer passes.
                settings = (; fast_blocks=[1, 4, 6], chain_length=4, seed=314, starting_value,
                            pi=0.90)
                dense = run_metal_block_test(genotype_file, phenotypes, joinpath(tmpdir, "dense");
                                             storage=:dense, settings...)
                packed = run_metal_block_test(prefix, phenotypes, joinpath(tmpdir, "irregular");
                                              settings...)
                joined = join_metal_block_test_markers(dense, packed, marker_ids)
                @test all(isapprox.(joined.Estimate, joined.Estimate_1; atol=5e-5, rtol=1e-4))
                @test all(isapprox.(joined.SD, joined.SD_1; atol=5e-5, rtol=1e-4))
                @test joined.Model_Frequency == joined.Model_Frequency_1
                @test countlines(joinpath(tmpdir, "irregular", "MCMC_samples_residual_variance.txt")) == 5
            end
        end
    end
end
