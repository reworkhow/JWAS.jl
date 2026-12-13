using Test
using JWAS
using DataFrames
using Random

function normalized_cpu_block_marker(id)
    name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
    if occursin(r"^[+-]?\d+(?:\.0+)?$", name)
        return string(parse(Int, first(split(name, '.'))))
    end
    return name
end

function join_cpu_fast_block_markers(left, right, marker_ids)
    expected = normalized_cpu_block_marker.(marker_ids)
    key = "marker effects packed_cpu_block_test_genotypes"
    left = select(left[key], :Marker_ID, :Estimate, :SD, :Model_Frequency)
    right = select(right[key], :Marker_ID, :Estimate, :SD, :Model_Frequency)
    for markers in (left, right)
        markers.Marker_ID = normalized_cpu_block_marker.(markers.Marker_ID)
        @test nrow(markers) == length(expected)
        @test allunique(markers.Marker_ID)
        @test Set(markers.Marker_ID) == Set(expected)
    end
    joined = innerjoin(left, right; on=:Marker_ID, makeunique=true, validate=(true, true))
    @test nrow(joined) == length(expected)
    @test Set(joined.Marker_ID) == Set(expected)
    for marker in expected[[1, cld(length(expected), 2), end]]
        row = only(eachrow(filter(:Marker_ID => ==(marker), joined)))
        @test row.Estimate == only(left.Estimate[left.Marker_ID .== marker])
        @test row.Estimate_1 == only(right.Estimate[right.Marker_ID .== marker])
    end
    return joined
end

function cpu_block_test_error(f)
    try
        f()
        return ""
    catch err
        return lowercase(sprint(showerror, err))
    end
end

@testset "Packed CPU fast blocks" begin
    mktempdir() do tmpdir
        rng = MersenneTwister(20261207)
        n, p = 17, 10
        # Odd N exercises the final packed byte. All marker means are exactly one.
        balanced = [fill(0, 8); 1; fill(2, 8)]
        calls = hcat([shuffle(rng, balanced) for _ in 1:p]...)
        calls[:, 2] = calls[:, 1]
        calls[findfirst(==(1), calls[:, p]), p] = 9
        ids = ["animal$i" for i in 1:n]
        marker_ids = ["snp8", "200", "snp2", "-7", "snp6", "2", "snp5", "snp10", "snp1", "snp7"]
        genotype_file = joinpath(tmpdir, "genotypes.csv")
        open(genotype_file, "w") do io
            println(io, join(["ID"; marker_ids], ','))
            for i in 1:n
                println(io, ids[i], ',', join(view(calls, i, :), ','))
            end
        end
        phenotypes = DataFrame(ID=ids, y=randn(rng, Float32, n))
        starting = zeros(Float32, p)
        starting[[1, 5, p]] = Float32[0.10, -0.05, 0.08]
        prefix = JWAS.prepare_streaming_genotypes(
            genotype_file; output_prefix=joinpath(tmpdir, "packed"),
            quality_control=false, center=true)
        cache_path = joinpath(tmpdir, "genotypes.gram")

        function fit(label; storage=:stream, fast_blocks=true, chain_length=16,
                     seed=73, pi=0.15, data=phenotypes, output_samples_frequency=1, kwargs...)
            source = storage === :stream ? prefix : genotype_file
            global packed_cpu_block_test_genotypes = get_genotypes(
                source, 0.015; method="BayesC", storage, Pi=pi, estimatePi=false,
                G_is_marker_variance=true, estimate_variance=false, center=true,
                quality_control=(storage === :dense), MAF=0.0, starting_value=copy(starting))
            try
                model = build_model("y = intercept + packed_cpu_block_test_genotypes", 1.0;
                                    estimate_variance=false)
                folder = joinpath(tmpdir, label)
                output = runMCMC(
                    model, copy(data); fast_blocks, chain_length, seed, output_folder=folder,
                    output_samples_frequency, output_marker_effect_samples=false,
                    outputEBV=false, output_heritability=false, printout_model_info=false,
                    kwargs...)
                return (; output, shape=size(only(model.M).genotypes),
                        samples=countlines(joinpath(folder, "MCMC_samples_residual_variance.txt")) - 1)
            finally
                if storage === :stream
                    JWAS.close_streaming_backend!(packed_cpu_block_test_genotypes.stream_backend)
                end
                global packed_cpu_block_test_genotypes = nothing
            end
        end

        @testset "Seeded cache replay with a partial block" begin
            # Tiled widths 4, 4, 2 give four outer passes from the default/numeric schedule.
            fresh = fit("fresh"; packed_gram_cache=cache_path)
            cache = read(cache_path)
            @test !isempty(cache)
            identity = stat(cache_path)
            reused = fit("reused"; fast_blocks=4, packed_gram_cache=cache_path)
            @test fresh.shape == reused.shape == (n, 0)
            @test fresh.samples == reused.samples == 4
            @test read(cache_path) == cache
            @test stat(cache_path).inode == identity.inode
            @test stat(cache_path).mtime == identity.mtime
            joined = join_cpu_fast_block_markers(fresh.output, reused.output, marker_ids)
            for field in (:Estimate, :SD, :Model_Frequency)
                @test joined[!, field] == joined[!, Symbol(field, "_1")]
            end

            wrong_layout = cpu_block_test_error() do
                # Widths 2, 4, 4 have the same total Gram size as 4, 4, 2.
                fit("wrong-layout"; fast_blocks=[1, 3, 7], chain_length=4,
                    packed_gram_cache=cache_path)
            end
            @test occursin("block layout", wrong_layout)
            @test read(cache_path) == cache

            damaged = copy(cache)
            damaged[end] = xor(damaged[end], 0x01)
            damaged_path = joinpath(tmpdir, "damaged.gram")
            write(damaged_path, damaged)
            corrupt = cpu_block_test_error() do
                fit("corrupt"; packed_gram_cache=damaged_path)
            end
            @test occursin("checksum", corrupt)
            @test read(damaged_path) == damaged
        end

        @testset "Gram caches bind and check the marker norms" begin
            # A legacy manifest has no sidecar checksum. Give it an isolated norm
            # file to exercise cache validation independently of manifest checks.
            legacy = joinpath(tmpdir, "legacy")
            meta = JWAS._read_streaming_manifest(prefix * ".meta")
            norms = read!(meta["xp_path"], Vector{Float32}(undef, p))
            meta["version"] = "1"
            meta["xp_path"] = legacy * ".xpRinvx.f32"
            fields = ("version", "data_path", "obs_path", "marker_path", "mean_path", "xp_path",
                      "afreq_path", "nObs", "nMarkers", "stride_bytes", "centered", "sum2pq")
            JWAS._write_streaming_manifest(legacy * ".meta", [key => meta[key] for key in fields])
            starts = [1, 5, 9]
            norm_cache = joinpath(tmpdir, "norms.gram")
            write(meta["xp_path"], norms)
            backend = JWAS.load_streaming_backend(legacy)
            try
                JWAS.make_cpu_fast_block_workspace(backend, starts, norm_cache)
            finally
                JWAS.close_streaming_backend!(backend)
            end
            original = read(norm_cache)
            for last_norm in (nextfloat(last(norms)), 1000f0 * last(norms))
                altered = copy(norms)
                altered[end] = last_norm
                write(meta["xp_path"], altered)
                backend = JWAS.load_streaming_backend(legacy)
                try
                    @test backend.xpRinvx == altered
                    @test_throws r"incompatible" JWAS.make_cpu_fast_block_workspace(backend, starts, norm_cache)
                    @test read(norm_cache) == original
                    if last_norm > 2 * last(norms)
                        fresh_path = joinpath(tmpdir, "rejected.gram")
                        @test_throws r"diagonal.*norm" JWAS.make_cpu_fast_block_workspace(backend, starts, fresh_path)
                        @test !ispath(fresh_path)
                    end
                finally
                    JWAS.close_streaming_backend!(backend)
                end
            end

            # Even a checksum-valid cache must agree with the sidecar before
            # its raw diagonals are replaced, including the final partial block.
            backend = JWAS.load_streaming_backend(prefix)
            try
                workspace = JWAS.make_cpu_fast_block_workspace(backend, starts, norm_cache)
                grams = copy(workspace.grams)
                path = joinpath(tmpdir, "wrong-diagonal.gram")
                header = JWAS.fast_gram_header(grams, backend, starts)
                grams[end] = 0f0
                write(path, header, JWAS.SHA.sha256(reinterpret(UInt8, grams)), grams)
                @test_throws r"diagonal.*norm.*marker 10" JWAS.make_cpu_fast_block_workspace(backend, starts, path)
            finally
                JWAS.close_streaming_backend!(backend)
            end
        end

        @testset "Explicit irregular blocks agree with dense BayesC" begin
            settings = (; fast_blocks=[1, 3, 7], chain_length=4, seed=314, pi=0.65)
            dense = fit("dense"; storage=:dense, settings...)
            packed = fit("packed-irregular"; settings...)
            @test packed.shape == (n, 0)
            @test dense.samples == packed.samples == 4
            joined = join_cpu_fast_block_markers(dense.output, packed.output, marker_ids)
            @test any(!iszero, joined.Estimate)
            @test all(isapprox.(joined.Estimate, joined.Estimate_1; atol=5e-5, rtol=1e-4))
            @test all(isapprox.(joined.SD, joined.SD_1; atol=5e-5, rtol=1e-4))
            @test joined.Model_Frequency == joined.Model_Frequency_1
        end

        @testset "Validation precedes Gram cache construction" begin
            unused = joinpath(tmpdir, "unused.gram")
            weighted = copy(phenotypes)
            weighted.weights = ones(Float32, n)
            weighted.weights[1] = 2f0
            for (label, options, expected) in (
                ("ordinary", (; fast_blocks=false), "packed_gram_cache"),
                ("dense-cache", (; storage=:dense), "packed_gram_cache"),
                ("independent", (; independent_blocks=true), "sequential"),
                ("double", (; double_precision=true), "float32"),
                ("weighted", (; heterogeneous_residuals=true, data=weighted), "unit residual"),
                ("burnin", (; burnin=4), "burnin"),
                ("frequency", (; burnin=1, output_samples_frequency=4), "output_samples_frequency"),
            )
                message = cpu_block_test_error() do
                    fit(label; packed_gram_cache=unused, options...)
                end
                @test occursin(expected, message)
                @test !ispath(unused)
            end

            # Permit the ordinary one-marker decode but reject the extra block workspace.
            estimate = JWAS.estimate_marker_memory(n, p; element_bytes=sizeof(Float32),
                                                   storage_mode=:stream)
            ratio = (Float64(estimate.bytes_total) + 1) / Float64(Sys.total_memory())
            message = cpu_block_test_error() do
                fit("memory-guard"; packed_gram_cache=unused, memory_guard=:error,
                    memory_guard_ratio=ratio)
            end
            @test occursin("estimated marker memory usage exceeds", message)
            @test !ispath(unused)
        end

        @testset "Dense fast blocks require a saved draw" begin
            short_chain = cpu_block_test_error() do
                fit("dense-short-chain"; storage=:dense, chain_length=3)
            end
            @test occursin("0 outer passes", short_chain)

            infrequent = cpu_block_test_error() do
                fit("dense-infrequent"; storage=:dense, burnin=1, output_samples_frequency=4)
            end
            @test occursin("output_samples_frequency", infrequent)
        end
    end
end
