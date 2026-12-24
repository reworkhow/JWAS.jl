using Test, JWAS, DataFrames
if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
end

@testset "Packed genotype interface and existing scripts" begin
    mktempdir() do dir
        cd(dir) do
            write("calls.csv", """
                  ID,m3,m1,m2
                  a1,0,1,2
                  a2,1,0,1
                  a3,2,1,0
                  a4,0,2,1
                  a5,1,2,2
                  a6,2,0,1
                  """)
            phenotypes = DataFrame(ID=["a$i" for i in 1:6],
                                   y=Float32[1.0, -0.2, 0.5, -0.8, 0.2, 0.4])
            @test prepare_packed_genotypes("calls.csv"; output_prefix="panel") == abspath("panel")
            @test isfile("panel.meta")
            @test prepare_streaming_genotypes === prepare_packed_genotypes
            @test JWAS.estimate_marker_memory(6, 3; storage_mode=:packed, element_bytes=4) ==
                  JWAS.estimate_marker_memory(6, 3; storage_mode=:stream, element_bytes=4)
            legacy = prepare_streaming_genotypes("calls.csv")
            @test legacy == abspath("calls_stream")

            function with_model(f, file, storage)
                global packed_interface_geno = get_genotypes(file, 0.4; method="BayesC", storage)
                model = nothing
                try
                    if storage !== :dense
                        @test packed_interface_geno.storage_mode === :stream
                        @test size(packed_interface_geno.genotypes) == (6, 0)
                    end
                    model = build_model("y = intercept + packed_interface_geno", 1.0)
                    return f(model)
                finally
                    model === nothing || close(model)
                    close(packed_interface_geno)
                    global packed_interface_geno = nothing
                end
            end

            function fit(file, storage; kwargs...)
                with_model(file, storage) do model
                    output = runMCMC(model, copy(phenotypes); kwargs..., chain_length=8,
                        burnin=2, output_samples_frequency=1, seed=97, output_folder=tempname(dir),
                        outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                        printout_model_info=false)
                    return only(output["location parameters"].Estimate)
                end
            end

            # Reopen by the supplied prefix and mix both generations of API names.
            reference = fit(legacy, :stream; packed_compute=:cpu)
            @test isfinite(reference)
            @test fit("panel", :packed) == reference
            @test fit(legacy, :packed; compute=:cpu) == reference
            @test fit("panel", :stream; compute=:cpu, packed_compute=:cpu) == reference
            @test isfinite(fit("calls.csv", :dense; compute=:cpu))
            if get(ENV, "RUN_METAL_TESTS", "false") == "true"
                @test isfinite(fit("panel", :packed; compute=:metal))
            end

            with_model("panel", :packed) do model
                before = model.MCMCinfo
                for options in ((compute=:invalid,), (compute=:cpu, packed_compute=:metal),
                                (compute=:metal, packed_compute=:cpu))
                    @test_throws ArgumentError runMCMC(model, phenotypes; options..., output_folder="bad")
                    @test model.MCMCinfo === before
                    @test !ispath("bad")
                end
            end
            with_model("calls.csv", :dense) do model
                @test_throws ArgumentError runMCMC(model, phenotypes; compute=:metal, output_folder="bad")
                @test !ispath("bad")
            end
        end
    end
end
