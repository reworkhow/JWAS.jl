using Test, JWAS, CSV, DataFrames

@testset "Quoted rows avoid per-call allocations" begin
    function scan_row(line, n)
        JWAS._visit_genotype_calls(JWAS._genotype_fields(line, ','), 1, n) do _, token
            JWAS._parse_genotype_token(token, 9f0, 9.0)
        end
    end
    n = 32_768
    for cell in (",1", ",\"1\"")
        line = "\"cow,2\"" * repeat(cell, n)
        @test scan_row(line, n) == "cow,2" # compile before measuring
        @test (@allocated scan_row(line, n)) < 4 * n
    end
end

@testset "Quoted genotype CSV fields (#204)" begin
    mktempdir() do dir
        cd(dir) do
            write("geno.csv", join([
                "\ufeff\"ID\",\"m,10\", \"fixed\" ,\"m\"\"2\"",
                "\"001\",\"0\",0,2",
                "\"cow,2\",1,\"0\",\"1\"",
                "\"cow\"\"3\",2,0,0",
                "cow4,0,0,\"9\"",
            ], "\r\n"))
            write("pheno.csv", "ID,y\n001,0.4\n\"cow,2\",1.0\n\"cow\"\"3\",0.6\ncow4,1.1\n")
            pheno = CSV.read("pheno.csv", DataFrame; types=Dict(1 => String))
            @test pheno.ID == ["001", "cow,2", "cow\"3", "cow4"]
            calls = Dict("m,10" => Float32[0,1,2,0], "fixed" => zeros(Float32, 4),
                         "m\"2" => Float32[2,1,0,1])
            for qc in (true, false), mode in (:lowmem, :dense)
                @testset "$mode quality_control=$qc" begin
                    prefix = prepare_streaming_genotypes("geno.csv"; conversion_mode=mode,
                        output_prefix="panel_$(mode)_$qc", quality_control=qc, center=false)
                    backend = JWAS.load_streaming_backend(prefix)
                    try
                        @test backend.obsID == pheno.ID
                        @test backend.markerID == (qc ? ["m,10","m\"2"] : ["m,10","fixed","m\"2"])
                        @test backend.selected_marker_indices == (qc ? [1,3] : [1,2,3])
                        for (j, id) in enumerate(backend.markerID)
                            @test JWAS.decode_marker!(zeros(Float32, 4), backend, j) == calls[id]
                        end
                    finally
                        JWAS.close_streaming_backend!(backend)
                    end
                end
            end

            dense = get_genotypes("geno.csv", 1.0; quality_control=true, method="BayesC")
            @test dense.obsID == pheno.ID
            @test dense.markerID == ["m,10", "m\"2"]

            # A quoted first sample must not change the inferred column count.
            write("noheader.csv", "\ufeff\"a;1\";\"0\";2\n\"\"\"β\"\"\";1;1\nc;2;0\n")
            for limit in (0, 1024)
                prefix = prepare_streaming_genotypes("noheader.csv"; header=false,
                    separator=';', conversion_mode=:auto, auto_dense_max_bytes=limit)
                backend = JWAS.load_streaming_backend(prefix)
                try
                    @test backend.obsID == ["a;1", "\"β\"", "c"]
                    @test backend.markerID == ["1", "2"]
                finally
                    JWAS.close_streaming_backend!(backend)
                end
            end

            # A failed reconversion must leave the last valid generation usable.
            original = read("panel_lowmem_true.meta")
            for bad in ("ID,\"bad,m2\na,0,2\n", "ID,m1,m2\n\"a\"x,0,2\n",
                        "ID,m1,m2\n\"a\nb\",0,2\n", "ID,m1,m2\na,0,\"2\n")
                write("broken.csv", bad)
                @test_throws r"quot|line break" prepare_streaming_genotypes("broken.csv";
                    output_prefix="panel_lowmem_true", quality_control=false)
                @test read("panel_lowmem_true.meta") == original
            end
            for mode in (:dense, :lowmem), bad in ("ID,\"m1\r\",m2\na,0,2\n",
                                                   "ID,m1,m2\n\"a\r\",0,2\n")
                write("broken.csv", bad)
                @test_throws r"line break" prepare_streaming_genotypes("broken.csv";
                    conversion_mode=mode, quality_control=false, output_prefix="panel_lowmem_true")
                @test read("panel_lowmem_true.meta") == original
            end

            global quoted_csv_geno = get_genotypes("panel_lowmem_true", 0.1;
                storage=:stream, method="BayesC", Pi=0.5, estimatePi=false, center=false,
                G_is_marker_variance=true, estimate_variance=false)
            try
                model = build_model("y = intercept + quoted_csv_geno", 1.0; estimate_variance=false)
                try
                    output = runMCMC(model, copy(pheno); chain_length=4, seed=204,
                        output_samples_frequency=1, output_marker_effect_samples=false,
                        outputEBV=false, output_heritability=false, printout_model_info=false)
                    @test only(output["MCMC metadata"].retained_draws) == 4
                    @test model.obsID == pheno.ID
                finally
                    close(model)
                end
            finally
                close(quoted_csv_geno)
                global quoted_csv_geno = nothing
            end
        end
    end
end
