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

@testset "Packed transpose handles partial marker groups and observation bytes" begin
    nobs, nmarkers = 7, 19
    calls = [UInt8(mod(i * j + fld(i + j, 3) + fld(j, 4), 4)) for i in 1:nobs, j in 1:nmarkers]
    rowmajor = UInt8[
        sum(calls[i, j] << (2 * (j - start)) for j in start:min(start + 3, nmarkers))
        for i in 1:nobs for start in 1:4:nmarkers
    ]
    expected = UInt8[
        sum(calls[i, j] << (2 * (i - start)) for i in start:min(start + 3, nobs))
        for j in 1:nmarkers for start in 1:4:nobs
    ]

    mktempdir() do dir
        input = joinpath(dir, "rows.jgb2")
        write(input, rowmajor)
        @test_throws ArgumentError JWAS._transpose_packed_marker_groups!(input, joinpath(dir, "invalid"), nobs, nmarkers, 7)
        for group_markers in (8, nmarkers)
            output = joinpath(dir, "markers_$(group_markers).jgb2")
            JWAS._transpose_packed_marker_groups!(input, output, nobs, nmarkers, group_markers)
            @test read(output) == expected
        end
    end
end

@testset "Streaming low-memory prepare behavior" begin
    mktempdir() do tmpdir
        cd(tmpdir) do
            write_lowmem_genotype_file("geno.csv")

            @testset "Packed norms match decoded calls even for almost constant SNPs" begin
                μ, centered, raw = JWAS._packed_marker_stats(0, 999_999, 1, 1_000_000, "rare")
                @test μ == Float32(1.000001)
                @test centered == Float32(0.999999)
                @test raw == 1_000_003f0
                @test_throws r"empty has only missing" JWAS._packed_marker_stats(0, 0, 0, 5, "empty")
                n = 50_000
                open("norms.csv", "w") do io
                    println(io, "ID,snp9,fixed,snp1,imputed")
                    for i in 1:n
                        println(io, i, ',', i <= 2 ? 2 : 1, ",1,", i % 3, ',',
                                i % 5 == 0 ? 9 : (i <= 3 ? 0 : 1))
                    end
                end
                decoded = zeros(Float32, n)
                for mode in (:lowmem, :dense), center in (false, true)
                    prefix = prepare_streaming_genotypes("norms.csv";
                        output_prefix="norms_$(mode)_$center", conversion_mode=mode,
                        quality_control=center, center, missing_value=9.0)
                    geno = get_genotypes(prefix, 1.0; storage=:stream)
                    try
                        backend = geno.stream_backend
                        expected = center ? ["snp9", "snp1", "imputed"] : ["snp9", "fixed", "snp1", "imputed"]
                        @test backend.markerID == expected
                        for (j, id) in enumerate(backend.markerID)
                            JWAS.decode_marker!(decoded, backend, j)
                            @test backend.xpRinvx[j] == Float32(sum(x -> abs2(Float64(x)), decoded))
                            if center && id == "snp9"
                                @test backend.xpRinvx[j] ≈ 1.99992 rtol=1e-7
                            end
                        end
                    finally
                        close(geno)
                    end
                end
            end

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

            @testset "Prechecked hard calls preserve IDs, packed data, and statistics" begin
                obs_ids = ["animal_5", "animal_1", "animal_4", "animal_9", "animal_2"]
                marker_ids = ["rs7", "rs20", "static", "rs2", "rare", "rs3", "rs100"]
                rows = [
                    "$(obs_ids[1]);0;1;0;2.0;0;0;7",
                    "$(obs_ids[2]);1e0;0;0;1;0;2;0",
                    "$(obs_ids[3]);2; 1 ;0;2;0;0.0;1",
                    "$(obs_ids[4]);0;7;0;0;1;1;2",
                    "$(obs_ids[5]);1;2;0;1;0;2;0",
                ]
                header = join(["ID"; marker_ids], ';')
                write("prechecked.csv", join([header; rows], "\r\n"))
                calls = Float32[
                    0 1 0 2 0 0 7
                    1 0 0 1 0 2 0
                    2 1 0 2 0 0 1
                    0 7 0 0 1 1 2
                    1 2 0 1 0 2 0
                ]
                options = (separator=';', quality_control=false, MAF=0.3, missing_value=7.0)
                lowmem_prefix = prepare_streaming_genotypes("prechecked.csv";
                    output_prefix="prechecked_lowmem", conversion_mode=:lowmem, options...)
                dense_prefix = prepare_streaming_genotypes("prechecked.csv";
                    output_prefix="prechecked_dense", conversion_mode=:dense, options...)
                lowmem = get_genotypes(lowmem_prefix, 1.0; storage=:stream)
                dense = get_genotypes(dense_prefix, 1.0; storage=:stream)

                try
                    @test lowmem.obsID == dense.obsID == obs_ids
                    @test lowmem.markerID == dense.markerID == marker_ids
                    @test (lowmem.nObs, lowmem.nMarkers) == size(calls)
                    @test lowmem.stream_backend.selected_marker_indices == collect(1:length(marker_ids))
                    @test read(lowmem.stream_backend.data_path) == read(dense.stream_backend.data_path)

                    marker_index = Dict(id => i for (i, id) in enumerate(marker_ids))
                    decoded = zeros(Float32, length(obs_ids))
                    backend = lowmem.stream_backend
                    for (packed_index, id) in enumerate(backend.markerID)
                        raw = calls[:, marker_index[id]]
                        observed = filter(!=(7f0), raw)
                        μ = sum(observed) / length(observed)
                        expected = [call == 7f0 ? 0f0 : call - μ for call in raw]
                        JWAS.decode_marker!(decoded, backend, packed_index)
                        @test decoded ≈ expected atol=1e-6
                        @test backend.marker_means[packed_index] ≈ μ atol=1e-6
                        @test backend.allele_freq[packed_index] ≈ μ / 2 atol=1e-6
                        @test backend.xpRinvx[packed_index] ≈ dot(expected, expected) atol=1e-5
                    end
                finally
                    JWAS.close_streaming_backend!(lowmem.stream_backend)
                    JWAS.close_streaming_backend!(dense.stream_backend)
                end
            end

            @testset "Headerless input honors the missing code before hard calls" begin
                write("headerless.csv", "a9;1;0\na1;2;1\na5;2;2")
                prefix = prepare_streaming_genotypes("headerless.csv";
                    header=false, separator=';', quality_control=false, center=false, missing_value=1)
                genotypes = get_genotypes(prefix, 1.0; storage=:stream)
                try
                    @test genotypes.obsID == ["a9", "a1", "a5"]
                    @test genotypes.markerID == ["1", "2"]
                    decoded = zeros(Float32, 3)
                    JWAS.decode_marker!(decoded, genotypes.stream_backend, 1)
                    @test decoded == Float32[2, 2, 2]
                    @test genotypes.stream_backend.packed_buffer[1] & 0x03 == 0x03
                finally
                    JWAS.close_streaming_backend!(genotypes.stream_backend)
                end
            end

            @testset "Invalid prechecked input publishes no files" begin
                for (label, row) in [("short", "a2,1"), ("long", "a2,1,2,0"), ("dosage", "a2,1,0.5")]
                    input = "invalid_$(label).csv"
                    prefix = "invalid_$(label)_out"
                    write(input, "ID,m1,m2\na1,0,2\n$row\n")
                    @test_throws ErrorException prepare_streaming_genotypes(input;
                        output_prefix=prefix, conversion_mode=:lowmem, quality_control=false)
                    @test !any(name -> startswith(name, prefix * "."), readdir())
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
