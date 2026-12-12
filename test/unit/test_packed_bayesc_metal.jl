using Test
using JWAS
using DataFrames
using Random

@testset "Packed compute selection rejects invalid models early" begin
    mktempdir() do tmpdir
        global packed_metal_validation_genotypes = get_genotypes(
            Float32[0 1; 1 2; 2 0; 1 1], 1.0; method="BayesC", quality_control=false)
        phenotype = DataFrame(ID=copy(packed_metal_validation_genotypes.obsID),
                              y=Float32[0.5, -0.2, 0.8, -0.4])
        for (compute, block_size) in ((:invalid, 32), (:metal, 32), (:cpu, 0))
            model = build_model("y = intercept + packed_metal_validation_genotypes", 1.0)
            output_folder = joinpath(tmpdir, "$compute-$block_size")
            @test_throws ArgumentError runMCMC(
                model, phenotype; packed_compute=compute, packed_block_size=block_size,
                output_folder)
            @test !ispath(output_folder)
        end
    end
end

if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
    Metal.functional() || error("RUN_METAL_TESTS requires a functional Metal device.")

    @testset "Ordinary Metal Gram entries agree with CPU for tall tiles" begin
        n, width, tail = 50_000, 256, 3
        p = width + tail
        calls = rand(MersenneTwister(17), UInt8(0):UInt8(2), n, p)
        # Use a fixed center so the expected integer cross-products are exact in Float32.
        centered = Float32.(calls) .- 1f0
        reference = transpose(centered) * centered
        expected_full = [reference[i, j] for j in 1:width for i in (j+1):width]
        expected_tail = [i <= tail ? reference[width+i, width+j] : 0f0
                         for j in 1:width for i in (j+1):width]

        mktemp() do path, io
            # Write only the packed calls for this fixture, about 3 MB.
            stride = cld(n, 4)
            packed = zeros(UInt8, stride, p)
            for j in 1:p, i in 1:n
                byte, lane = divrem(i-1, 4)
                packed[byte+1, j] |= calls[i, j] << (2*lane)
            end
            write(io, packed)
            flush(io)
            backend = JWAS.Packed2BitBackend(
                path, path, io, n, p, p, stride, true, ones(Float32, p),
                [reference[j, j] for j in 1:p], fill(0.5f0, p), p/2,
                string.(1:n), string.(1:p), collect(1:p), true, zeros(UInt8, stride))

            extension = Base.get_extension(JWAS, :JWASMetalExt)
            workspace = extension.make_mt_workspace(backend, width, 2)
            @test size(workspace.grams) == (length(expected_full), 2)
            @test maximum(abs, view(workspace.grams, :, 1) .- expected_full) == 0f0
            @test maximum(abs, view(workspace.grams, :, 2) .- expected_tail) == 0f0
        end
    end

    function run_packed_metal_test(prefix, phenotype, output_folder;
                                   compute, center, seed, pi, starting_value)
        global packed_metal_test_genotypes = get_genotypes(
            prefix, 0.015; method="BayesC", storage=:stream, Pi=pi, center,
            G_is_marker_variance=true, estimate_variance=false, estimatePi=false,
            starting_value=copy(starting_value))
        backend = packed_metal_test_genotypes.stream_backend
        try
            model = build_model("y = intercept + packed_metal_test_genotypes", 1.0;
                                estimate_variance=false)
            output = runMCMC(
                model, phenotype; packed_compute=compute, packed_block_size=32,
                chain_length=24, burnin=4, output_samples_frequency=2, seed, output_folder,
                outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                printout_model_info=false)
            @test countlines(joinpath(output_folder, "MCMC_samples_residual_variance.txt")) == 11
            return output
        finally
            JWAS.close_streaming_backend!(backend)
            global packed_metal_test_genotypes = nothing
        end
    end

    @testset "Packed Metal BayesC retains the ordinary sweep" begin
        mktempdir() do tmpdir
            rng = MersenneTwister(20261206)
            n, p = 37, 67
            calls = rand(rng, 0:2, n, p)
            for j in 1:p
                calls[mod1(3j, n), j] = 9
            end
            # Exercise residual changes within a block and across a block boundary.
            calls[:, 2] = calls[:, 1]
            calls[:, 33] = calls[:, 32]
            ids = ["animal$i" for i in 1:n]
            marker_ids = ["snp$(mod1(17j, p))" for j in 1:p]
            genotype_path = joinpath(tmpdir, "genotypes.csv")
            open(genotype_path, "w") do io
                println(io, join(["ID"; marker_ids], ','))
                for row in 1:n
                    println(io, ids[row], ',', join(view(calls, row, :), ','))
                end
            end
            phenotype = DataFrame(ID=ids, y=randn(rng, Float32, n))
            starting_value = zeros(Float32, p)
            starting_value[[1, 32, 33, p]] = Float32[0.15, -0.10, 0.20, -0.12]

            for (center, seed, pi) in ((true, 73, 0.98), (false, 314, 0.15))
                @testset "center=$center, exclusion prior=$pi" begin
                    prefix = JWAS.prepare_streaming_genotypes(
                        genotype_path; output_prefix=joinpath(tmpdir, "packed-$seed"),
                        quality_control=false, center)
                    cpu = run_packed_metal_test(prefix, phenotype, joinpath(tmpdir, "cpu-$seed");
                                                compute=:cpu, center, seed, pi, starting_value)
                    gpu = run_packed_metal_test(prefix, phenotype, joinpath(tmpdir, "gpu-$seed");
                                                compute=:metal, center, seed, pi, starting_value)
                    normalize(id) = replace(strip(string(id)), r"^\"|\"$" => "")
                    cpu_markers = cpu["marker effects packed_metal_test_genotypes"]
                    gpu_markers = gpu["marker effects packed_metal_test_genotypes"]
                    cpu_markers.Marker_ID = normalize.(cpu_markers.Marker_ID)
                    gpu_markers.Marker_ID = normalize.(gpu_markers.Marker_ID)
                    @test nrow(cpu_markers) == nrow(gpu_markers) == p
                    @test allunique(cpu_markers.Marker_ID) && allunique(gpu_markers.Marker_ID)
                    @test Set(cpu_markers.Marker_ID) == Set(gpu_markers.Marker_ID) == Set(marker_ids)
                    paired = innerjoin(cpu_markers, gpu_markers; on=:Marker_ID,
                                       makeunique=true, validate=(true, true))
                    @test nrow(paired) == p
                    boundary_markers = (marker_ids[1], marker_ids[32], marker_ids[33], marker_ids[p])
                    boundary_rows = filter(row -> row.Marker_ID in boundary_markers, paired)
                    @test Set(boundary_rows.Marker_ID) == Set(boundary_markers)
                    @test paired.Estimate ≈ paired.Estimate_1 atol=5e-5 rtol=1e-4
                    @test paired.SD ≈ paired.SD_1 atol=5e-5 rtol=1e-4
                    @test paired.Model_Frequency ≈ paired.Model_Frequency_1 atol=1e-6
                    cpu_intercept = only(cpu["location parameters"].Estimate)
                    gpu_intercept = only(gpu["location parameters"].Estimate)
                    @test cpu_intercept ≈ gpu_intercept atol=5e-5 rtol=1e-4
                end
            end
        end
    end
end
