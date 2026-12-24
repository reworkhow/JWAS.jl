using Test, JWAS, DataFrames
if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    import Metal
end

@testset "Automatic packed Gram cache" begin
    mktempdir() do dir
        calls = joinpath(dir, "calls.csv")
        write(calls, """ID,m1,m2,m3,m4,m5
              a1,0,1,2,0,0
              a2,1,0,1,2,0
              a3,2,1,0,2,1
              a4,0,2,1,0,2
              a5,1,2,2,1,1
              a6,2,0,1,0,1
              """)
        prefix = prepare_packed_genotypes(calls; output_prefix=joinpath(dir, "panel"))
        pheno = DataFrame(ID=["a$i" for i in 1:6], y=Float32[1, -0.2, 0.5, -0.8, 0.2, 0.4])
        function fit(; fast_blocks=2, kwargs...)
            global auto_cache_geno = get_genotypes(prefix, 0.4; method="BayesC", storage=:packed)
            model = nothing
            try
                model = build_model("y = intercept + auto_cache_geno", 1.0)
                out = runMCMC(model, copy(pheno); chain_length=32, fast_blocks, seed=177,
                    output_samples_frequency=1, output_folder=tempname(dir), outputEBV=false,
                    output_heritability=false, output_marker_effect_samples=false,
                    printout_model_info=false, kwargs...)
                return only(out["location parameters"].Estimate)
            finally
                model === nothing || close(model)
                close(auto_cache_geno)
                global auto_cache_geno = nothing
            end
        end

        backend = JWAS.load_streaming_backend(prefix)
        generation = dirname(backend.data_path)
        cache_dir = joinpath(generation, "gram")
        automatic = JWAS.AutoGramCache(0.8, dir, 0)
        starts = [1, 3, 5]
        work(cache; layout=starts) = JWAS.make_cpu_fast_block_workspace(backend, layout, cache)
        try
            @test_throws ArgumentError fit(; packed_gram_cache=:unknown)
            @test isfinite(fit(; fast_blocks=false))
            reference = fit(; packed_gram_cache=nothing)
            @test !ispath(cache_dir)
            @test fit() == reference
            path = joinpath(cache_dir, only(readdir(cache_dir)))
            bytes = read(path)
            stamp = stat(path)
            @test fit(; packed_gram_cache=:auto) == reference
            @test read(path) == bytes
            @test stat(path).inode == stamp.inode && stat(path).mtime == stamp.mtime
            if get(ENV, "RUN_METAL_TESTS", "false") == "true"
                @test isfinite(fit(; compute=:metal))
                @test readdir(cache_dir) == [basename(path)]
                @test stat(path).inode == stamp.inode && stat(path).mtime == stamp.mtime
            end

            # Equal total Gram sizes do not make the block boundaries interchangeable.
            work(automatic; layout=[1, 2, 4])
            @test length(readdir(cache_dir)) == 2
            @test_throws r"incompatible" work(path; layout=[1, 2, 4])

            # A corrupt cache must never override fresh marker cross-products.
            expected = work(nothing).grams
            damaged = copy(bytes)
            damaged[end] ⊻= 0x01
            write(path, damaged)
            @test_throws r"checksum" work(path)
            fresh = @test_logs (:warn, r"Automatic Gram cache unavailable") work(automatic)
            @test fresh.grams == expected
            @test read(path) == damaged
            # A valid checksum alone is insufficient when the norms disagree.
            wrong = copy(expected)
            wrong[end] = -1f0
            header = JWAS.fast_gram_header(expected, backend, starts)
            write(path, header, JWAS.SHA.sha256(reinterpret(UInt8, wrong)), wrong)
            @test_throws r"diagonal" work(path)
            rebuilt = @test_logs (:warn, r"Automatic Gram cache unavailable") work(automatic)
            @test rebuilt.grams == expected
            write(path, bytes)
            @test work(automatic).grams == expected

            # Reserve capacity for traces on the same device. A cache hit
            # requires no additional space and can still be loaded.
            full = JWAS.AutoGramCache(0.8, dir, typemax(Int64))
            @test work(full).grams == expected
            @test_logs (:warn, r"Automatic Gram cache unavailable") work(full; layout=[1, 4])
            @test length(readdir(cache_dir)) == 2
            @test_throws r"build failure" JWAS.load_or_build_fast_gram!(
                _ -> error("build failure"), zeros(Float32, 13), backend, [1, 4], automatic)

            # Two writers race for one cache. Yield to exercise the miss/miss path.
            layout = [1, 4]
            values = work(nothing; layout).grams
            function writer()
                result = similar(values)
                status = JWAS.load_or_build_fast_gram!(result, backend, layout, automatic) do grams
                    yield()
                    copyto!(grams, values)
                end
                return status, result
            end
            tasks = [Threads.@spawn writer() for _ in 1:2]
            results = fetch.(tasks)
            @test Set(first.(results)) == Set((:built, :loaded))
            @test all(last(pair) == values for pair in results)
            @test length(readdir(cache_dir)) == 3

            # A change to the source of the open reader is always fatal.
            original = backend.data_path
            backend.data_path = calls
            @test_throws r"Packed genotype file changed" work(automatic)
            backend.data_path = original
        finally
            JWAS.close_streaming_backend!(backend)
        end

        # Repacking retires the generation and its automatic caches.
        prepare_packed_genotypes(calls; output_prefix=prefix)
        @test !ispath(generation)
        next_data = JWAS._read_streaming_manifest(prefix * ".meta")["data_path"]
        next_cache = joinpath(dirname(next_data), "gram")
        write(next_cache, "unrelated file")  # Cannot create a cache directory here.
        @test_logs (:warn, r"Automatic Gram cache unavailable") match_mode=:any fit()
        @test read(next_cache, String) == "unrelated file"
        prepare_packed_genotypes(calls; output_prefix=prefix)
        @test read(next_cache, String) == "unrelated file"

        # Foreign files, even ones with cache-like names, are never retired.
        owned_data = JWAS._read_streaming_manifest(prefix * ".meta")["data_path"]
        owned_cache = joinpath(dirname(owned_data), "gram")
        mkpath(owned_cache)
        unrelated = joinpath(owned_cache, "blocks-" * repeat("a", 64) * ".gram")
        write(unrelated, "not a cache")
        if Sys.isunix()
            link = joinpath(owned_cache, "blocks-" * repeat("b", 64) * ".gram")
            symlink(calls, link)
        end
        @test isfinite(fit())
        prepare_packed_genotypes(calls; output_prefix=prefix)
        @test read(unrelated, String) == "not a cache"
        if Sys.isunix()
            @test islink(link)
            @test readlink(link) == calls
        end
        @test length(readdir(owned_cache)) == (Sys.isunix() ? 2 : 1)
    end
end
