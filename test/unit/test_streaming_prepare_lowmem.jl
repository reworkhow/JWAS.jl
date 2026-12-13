using Test
using JWAS
using LinearAlgebra

function write_lowmem_genotype_file(path::AbstractString)
    open(path, "w") do io
        println(io, "ID,m1,m2,m3,m4,m5")
        println(io, "a1,0,1,2,0,1")
        println(io, "a2,1,0,1,2,0")
        println(io, "a3,2,9,0,1,2")
        println(io, "a4,0,2,1,0,1")
        println(io, "a5,1,1,2,2,0")
        println(io, "a6,2,0,0,1,2")
    end
end

@testset "Streaming low-memory prepare behavior" begin
    mktempdir() do tmpdir
        cd(tmpdir) do
            write_lowmem_genotype_file("geno.csv")

            @testset "QC and decode parity vs dense" begin
                prefix = JWAS.prepare_streaming_genotypes("geno.csv";
                                                          separator=',',
                                                          header=true,
                                                          quality_control=true,
                                                          center=true,
                                                          missing_value=9.0)
                dense = get_genotypes("geno.csv", 1.0;
                                      separator=',',
                                      header=true,
                                      method="BayesC",
                                      quality_control=true,
                                      center=true)
                stream = get_genotypes(prefix, 1.0;
                                       method="BayesC",
                                       storage=:stream)

                @test stream.markerID == dense.markerID
                @test stream.nMarkers == dense.nMarkers
                @test stream.nObs == dense.nObs

                marker_buf = zeros(Float32, stream.nObs)
                for j in 1:stream.nMarkers
                    JWAS.decode_marker!(marker_buf, stream.stream_backend, j)
                    @test marker_buf ≈ vec(Float32.(dense.genotypes[:, j])) atol=1e-5
                    @test dot(marker_buf, marker_buf) ≈ stream.stream_backend.xpRinvx[j] atol=1e-5
                end
            end

            @testset "xpRinvx parity when center=false" begin
                prefix = JWAS.prepare_streaming_genotypes("geno.csv";
                                                          output_prefix="geno_uncentered_stream",
                                                          separator=',',
                                                          header=true,
                                                          quality_control=false,
                                                          center=false,
                                                          missing_value=9.0)
                stream = get_genotypes(prefix, 1.0;
                                       method="BayesC",
                                       storage=:stream)
                marker_buf = zeros(Float32, stream.nObs)
                for j in 1:stream.nMarkers
                    JWAS.decode_marker!(marker_buf, stream.stream_backend, j)
                    @test dot(marker_buf, marker_buf) ≈ stream.stream_backend.xpRinvx[j] atol=1e-5
                end
            end

            @testset "cleanup_temp toggles stage artifact removal" begin
                tmproot = joinpath(tmpdir, "stream_stage")
                mkpath(tmproot)

                before = Set(readdir(tmproot))
                _ = JWAS.prepare_streaming_genotypes("geno.csv";
                                                     output_prefix="cleanup_true_stream",
                                                     separator=',',
                                                     header=true,
                                                     quality_control=false,
                                                     center=true,
                                                     tmpdir=tmproot,
                                                     cleanup_temp=true)
                after_cleanup = Set(readdir(tmproot))
                @test after_cleanup == before

                _ = JWAS.prepare_streaming_genotypes("geno.csv";
                                                     output_prefix="cleanup_false_stream",
                                                     separator=',',
                                                     header=true,
                                                     quality_control=false,
                                                     center=true,
                                                     tmpdir=tmproot,
                                                     cleanup_temp=false)
                after_keep = Set(readdir(tmproot))
                @test !isempty(setdiff(after_keep, before))
            end

            @testset "disk guard failure path" begin
                err = nothing
                try
                    JWAS.prepare_streaming_genotypes("geno.csv";
                                                     output_prefix="disk_guard_fail_stream",
                                                     separator=',',
                                                     header=true,
                                                     quality_control=false,
                                                     center=true,
                                                     disk_guard_ratio=1e-12)
                catch e
                    err = e
                end
                @test err !== nothing
                @test occursin("Insufficient disk", sprint(showerror, err))
            end

            @testset "auto mode selects dense vs lowmem by threshold" begin
                tmproot = joinpath(tmpdir, "stream_auto_mode")
                mkpath(tmproot)
                before = Set(readdir(tmproot))

                dense_prefix = JWAS.prepare_streaming_genotypes("geno.csv";
                                                                output_prefix="auto_dense_stream",
                                                                separator=',',
                                                                header=true,
                                                                quality_control=false,
                                                                center=true,
                                                                tmpdir=tmproot,
                                                                cleanup_temp=false,
                                                                conversion_mode=:auto,
                                                                auto_dense_max_bytes=10_000)
                after_dense = Set(readdir(tmproot))
                @test after_dense == before

                lowmem_prefix = JWAS.prepare_streaming_genotypes("geno.csv";
                                                                 output_prefix="auto_lowmem_stream",
                                                                 separator=',',
                                                                 header=true,
                                                                 quality_control=false,
                                                                 center=true,
                                                                 tmpdir=tmproot,
                                                                 cleanup_temp=false,
                                                                 conversion_mode=:auto,
                                                                 auto_dense_max_bytes=1)
                after_lowmem = Set(readdir(tmproot))
                @test !isempty(setdiff(after_lowmem, before))

                dense_stream = get_genotypes(dense_prefix, 1.0;
                                             method="BayesC",
                                             storage=:stream)
                lowmem_stream = get_genotypes(lowmem_prefix, 1.0;
                                              method="BayesC",
                                              storage=:stream)
                @test dense_stream.markerID == lowmem_stream.markerID
                @test dense_stream.nObs == lowmem_stream.nObs
                @test dense_stream.nMarkers == lowmem_stream.nMarkers

                dense_buf = zeros(Float32, dense_stream.nObs)
                lowmem_buf = zeros(Float32, lowmem_stream.nObs)
                for j in 1:dense_stream.nMarkers
                    JWAS.decode_marker!(dense_buf, dense_stream.stream_backend, j)
                    JWAS.decode_marker!(lowmem_buf, lowmem_stream.stream_backend, j)
                    @test dense_buf ≈ lowmem_buf atol=1e-5
                end
            end
        end
    end
end

@testset "Packed publication and generation integrity" begin
    mktempdir() do dir
        first_csv = joinpath(dir, "first.csv")
        second_csv = joinpath(dir, "second.csv")
        write(first_csv, "ID,m1,m2\na1,0,1\na2,1,0\na3,2,1\na4,0,2\n")
        write(second_csv, "ID,n1,n2\nb1,2,1\nb2,2,0\nb3,0,1\nb4,1,2\n")

        function check_panel(path, first)
            backend = JWAS.load_streaming_backend(path)
            try
                @test backend.obsID == (first ? ["a1","a2","a3","a4"] : ["b1","b2","b3","b4"])
                @test backend.markerID == (first ? ["m1","m2"] : ["n1","n2"])
                values = JWAS.decode_marker!(zeros(Float32, 4), backend, 1)
                @test values == (first ? [0,1,2,0] : [2,2,0,1])
                @test backend.marker_means[1] == sum(values) / 4
                @test backend.xpRinvx[1] == dot(values, values)
            finally
                JWAS.close_streaming_backend!(backend)
            end
        end

        for mode in (:dense, :lowmem)
            @testset "Publishing $mode" begin
                prefix = joinpath(dir, string(mode))
                prepare(file; kwargs...) = JWAS.prepare_streaming_genotypes(file;
                    output_prefix=prefix, conversion_mode=mode, center=false, kwargs...)
                @test prepare(first_csv) == prefix
                manifest = prefix * ".meta"
                original = read(manifest)
                old = JWAS._read_streaming_manifest(manifest)
                @test old["version"] == "2"
                for path in (prefix, manifest, prefix * ".jgb2", old["data_path"])
                    check_panel(path, true)
                end

                # A correct byte count alone cannot detect an exchanged file.
                for (key, _) in JWAS._PACKED_FILES
                    path = old[key]
                    bytes = read(path)
                    altered = copy(bytes)
                    altered[1] ⊻= 0x01
                    write(path, altered)
                    @test_throws r"checksum" JWAS.load_streaming_backend(prefix)
                    write(path, bytes)
                end
                changed = copy(old)
                changed["centered"] = "1"
                JWAS._write_streaming_manifest(manifest, collect(changed))
                @test_throws r"checksum" JWAS.load_streaming_backend(prefix)
                write(manifest, original)

                before = readdir(dir)
                @test_throws r"Insufficient disk" prepare(second_csv; disk_guard_ratio=1e-12)
                @test read(manifest) == original
                @test readdir(dir) == before
                check_panel(prefix, true)

                reader = JWAS.load_streaming_backend(prefix)
                try
                    prepare(second_csv)
                    new = JWAS._read_streaming_manifest(manifest)
                    @test new["generation"] != old["generation"]
                    @test !isdir(dirname(old["data_path"]))
                    check_panel(prefix, false)
                    # A reader holding an open handle still sees all of A.
                    @test JWAS.decode_marker!(zeros(Float32, 4), reader, 1) == [0,1,2,0]
                    @test reader.obsID[1] == "a1"
                finally
                    JWAS.close_streaming_backend!(reader)
                end
            end
        end

        prefix = joinpath(dir, "shared")
        manifest = prefix * ".meta"
        JWAS.prepare_streaming_genotypes(first_csv; output_prefix=prefix, center=false)
        original = read(manifest)
        source = JWAS._read_streaming_manifest(joinpath(dir, "dense.meta"))
        function stage_second(staged, interrupt_after=nothing)
            for (key, suffix) in JWAS._PACKED_FILES
                cp(source[key], staged * suffix)
                key == interrupt_after && error("interrupted staging")
            end
            return JWAS._packed_manifest(staged, 4, 2, 2, false, parse(Float64, source["sum2pq"]))
        end

        @testset "Interrupted and competing writers" begin
            before = readdir(dir)
            first_meta = JWAS._read_streaming_manifest(manifest)
            original_calls = read(first_meta["data_path"])
            replacement_calls = read(source["data_path"])
            @test length(original_calls) == length(replacement_calls)
            @test original_calls != replacement_calls
            write(first_meta["data_path"], replacement_calls)
            @test_throws r"checksum" JWAS.load_streaming_backend(prefix)
            write(first_meta["data_path"], original_calls)

            for (key, _) in JWAS._PACKED_FILES
                @test_throws r"interrupted staging" JWAS._publish_packed_generation!(
                    staged -> stage_second(staged, key), prefix)
                @test read(manifest) == original
                @test readdir(dir) == before
            end
            @test_throws r"interrupted publication" JWAS._publish_packed_generation!(
                stage_second, prefix; replace_manifest=(_, _) -> error("interrupted publication"))
            @test read(manifest) == original
            @test readdir(dir) == before
            check_panel(prefix, true)

            function competing_writer(pending, dest)
                check_panel(prefix, true)
                @test_throws r"publication lock" JWAS._publish_packed_generation!(stage_second, prefix)
                @test read(manifest) == original
                JWAS._replace_packed_manifest(pending, dest)
                check_panel(prefix, false)
            end
            JWAS._publish_packed_generation!(stage_second, prefix; replace_manifest=competing_writer)
            @test !ispath(manifest * ".lock")
            check_panel(prefix, false)

            function interrupted_after_rename(pending, dest)
                JWAS._replace_packed_manifest(pending, dest)
                throw(InterruptException())
            end
            before = read(manifest)
            @test_throws InterruptException JWAS._publish_packed_generation!(
                stage_second, prefix; replace_manifest=interrupted_after_rename)
            @test !ispath(manifest * ".lock")
            @test read(manifest) != before
            check_panel(prefix, false)
        end

        @testset "A copied manifest cannot retire a different prefix" begin
            alias = joinpath(dir, "shared-copy")
            other = alias * ".jwas-other"
            JWAS.prepare_streaming_genotypes(first_csv; output_prefix=other, center=false)
            cp(other * ".meta", alias * ".meta")
            JWAS._publish_packed_generation!(stage_second, alias)
            check_panel(other, true)
            check_panel(alias, false)
        end

        @testset "Legacy manifests and payloads remain usable" begin
            legacy = joinpath(dir, "legacy")
            meta = copy(source)
            meta["version"] = "1"
            for (key, suffix) in JWAS._PACKED_FILES
                meta[key] = legacy * suffix
                cp(source[key], meta[key])
            end
            filter!(kv -> first(kv) ∉ ("generation", "owner_prefix") && !endswith(first(kv), "_sha256"), meta)
            JWAS._write_streaming_manifest(legacy * ".meta", collect(meta))
            for path in (legacy, legacy * ".meta", legacy * ".jgb2")
                check_panel(path, false)
            end
            JWAS.prepare_streaming_genotypes(first_csv; output_prefix=legacy, center=false)
            check_panel(legacy, true)
            @test read(legacy * ".jgb2") == read(source["data_path"])
        end
    end
end
