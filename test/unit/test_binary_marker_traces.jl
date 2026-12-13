using JWAS, Test, Random, DataFrames, CSV, DelimitedFiles, JWAS.Datasets

function binary_fixture(file, ids, rows; burnin=5, frequency=2)
    modes = UInt32[]
    open(file,"w") do io
        JWAS._write_trace_header(io, ids, "term", "trait", eltype(rows), size(rows,1), burnin, frequency)
        buffer = UInt8[]
        for i in axes(rows, 1)
            push!(modes, JWAS._write_marker_draw(io, rows[i,:], burnin + i*frequency, buffer))
        end
    end
    return modes
end

function binary_test_key(id)
    name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
    return occursin(r"^[+-]?\d+(?:\.0+)?$", name) ? string(parse(Int, first(split(name, '.')))) : String(name)
end

function binary_test_join(a, b, key, expected)
    a = copy(a)
    b = copy(b)
    for table in (a,b)
        table[!,key] = binary_test_key.(table[!,key])
        @test nrow(table) == length(expected)
        @test allunique(table[!,key]) && Set(table[!,key]) == expected
    end
    joined = innerjoin(a,b; on=key, validate=(true,true), makeunique=true)
    @test nrow(joined) == length(expected) && allunique(joined[!,key])
    return joined
end

@testset "Adaptive binary marker traces" begin
    mktempdir() do dir
        cd(dir) do
            for T in (Float32, Float64)
                # An odd number of SNPs exercises the partial byte in the last block.
                ids = ["a,1","a\"b","β"]
                append!(ids, string.(4:101))
                a = zeros(T, 5, 101)
                a[2,[1,end]] .= T[-0.0, nextfloat(zero(T))]
                a[3,1:5:101] .= T(0.125)
                a[4,:] .= T(0.9)
                a[5,:] .= -one(T)
                file = "effects-$T.jwas"
                @test binary_fixture(file, ids, a) == [1,1,2,0,0]
                info = marker_trace_info(file)
                @test info.genotype == "term" && info.trait == "trait"
                @test info.precision == T && info.iterations == 7:2:15
                @test info.marker_ids == ids
                @test isequal(read_marker_effects(file), a)
                @test isequal(read_marker_effects(file; draws=[3,1,3], markers=["101","a,1"]), a[[3,1,3],[101,1]])
                @test isequal(read_marker_effects(file; draws=2, markers=1), a[2:2,1:1])
                @test size(read_marker_effects(file; draws=Int[])) == (0,101)
                @test_throws BoundsError read_marker_effects(file; markers=102)
                @test_throws KeyError read_marker_effects(file; markers="absent")
                @test isequal(collect(each_marker_draw(file)), [a[i,:] for i in 1:5])
                partial = each_marker_draw(file) do it
                    @test isequal(first(it),a[1,:])
                    it
                end
                @test !isopen(partial.io)
                @test_throws ArgumentError export_marker_effects(file, file)
                before = read(file)
                for pos in (1, 25, length(before)-6)
                    b = copy(before)
                    b[pos] ⊻= 0x01
                    write("bad.jwas", b)
                    @test_throws ArgumentError read_marker_effects("bad.jwas")
                end
                write("bad.jwas", before[1:end-1])
                @test_throws ArgumentError GWAS("bad.jwas")
                @test_throws ArgumentError export_marker_effects("bad.jwas", "partial.txt")
                @test !ispath("partial.txt")
                write("bad.jwas", before, UInt8(0))
                @test_throws ArgumentError read_marker_effects("bad.jwas")
            end

            # Only the last marker on chromosome two has an effect. A sliding
            # window starts on a new chromosome at its first *marker*, even
            # when the previous chromosome has fewer windows than markers.
            names = ["a", "b", "c", "d", "e", "f"]
            calls = [0 1 2 0 2 0; 1 1 1 1 1 1; 2 1 0 2 0 2]
            effects = zeros(Float32, 2, 6)
            effects[:,end] = [1,-2]
            binary_fixture("boundary.jwas", names, effects)
            export_marker_effects("boundary.jwas", "boundary.txt")
            for (positions, expected) in (([100,200,300], [0.0 1.0; 0.0 1.0]),
                                          ([0,0,1_000_000], [0.0 0.0 1.0; 0.0 0.0 1.0]))
                CSV.write("boundary.csv", DataFrame(id=names, chr=[1,1,1,2,2,2],
                                                    pos=[100,200,300,positions...]))
                for sliding in (false,true)
                    opts = (; sliding_window=sliding, output_winVarProps=true)
                    txt = GWAS(calls,"boundary.csv","boundary.txt"; opts...)
                    bin = GWAS(calls,"boundary.csv","boundary.jwas"; opts...)
                    @test isequal(txt, bin)
                    @test only(bin[2]) == expected
                    @test sum(only(bin[1]).numSNP) == 6
                end
            end

            rng = MersenneTwister(612)
            n, p = 18, 37
            ids = ["id$i" for i in 1:n]
            markers = shuffle(rng, ["snp$j" for j in 1:p])
            expected = Set(markers)
            x = hcat([shuffle(rng, repeat(0:2, 6)) for _ in markers]...)
            geno = hcat(DataFrame(ID=ids), DataFrame(x, markers))
            CSV.write("geno.csv", geno)
            prefix = prepare_streaming_genotypes("geno.csv"; output_prefix="packed")
            pheno = DataFrame(ID=ids, y=randn(rng,n), z=randn(rng,n))
            # The sorted map deliberately differs from the order of the model columns.
            CSV.write("map.csv",DataFrame(markerID=reverse(markers), chr=fill(1,p),
                                            position=collect(1:p).*105_000))
            function fit(format, storage, seed, blocks, double; folder=tempname("."))
                global trace_pair = get_genotypes(storage == :stream ? prefix : "geno.csv",
                    [0.11 0.02; 0.02 0.12]; method="BayesC", storage, double_precision=double,
                    G_is_marker_variance=true, estimate_variance=false, estimatePi=false,
                    Pi=Dict([0.0,0.0]=>0.65,[0.0,1.0]=>0.10,[1.0,0.0]=>0.10,[1.0,1.0]=>0.15))
                model = build_model("y = intercept + trace_pair\nz = intercept + trace_pair",
                                    [1.0 0.2; 0.2 1.0]; estimate_variance=false)
                output = runMCMC(model, copy(pheno); seed, chain_length=blocks === false ? 33 : 132,
                    burnin=3, fast_blocks=blocks, output_samples_frequency=2, marker_trace_frequency=3,
                    marker_trace_format=format, output_folder=folder, double_precision=double,
                    outputEBV=false, output_heritability=false, printout_model_info=false)
                ext = format == :binary ? ".jwas" : ".txt"
                files = [joinpath(folder,"MCMC_samples_marker_effects_trace_pair_$t"*ext) for t in ("y","z")]
                return (; files, model, output)
            end

            @test_throws r"marker_trace_format" fit(:unknown, :dense, 1, false, false; folder="invalid")
            @test !ispath("invalid")
            for (storage, blocks, double) in ((:dense,false,false), (:dense,4,true),
                                              (:stream,false,false), (:stream,4,false)), seed in (96, 156)
                ref = fit(:text, storage, seed, blocks, double)
                bin = fit(:binary, storage, seed, blocks, double)
                try
                    meta = only(eachrow(bin.output["MCMC metadata"]))
                    @test meta.marker_trace_format == "binary"
                    @test meta.marker_trace_draws == 10 && meta.retained_draws == 15
                    @test sum(filesize,bin.files) <= meta.estimated_marker_trace_bytes
                    @test isequal(ref.output["residual variance"],bin.output["residual variance"])
                    for (j,trait) in enumerate(("y","z"))
                        file = bin.files[j]
                        info = marker_trace_info(file)
                        @test info.iterations == 6:3:33 && info.trait == trait
                        @test info.precision == (double ? Float64 : Float32)
                        @test !isfile(replace(file,".jwas"=>".txt"))
                        exported = export_marker_effects(file, tempname("."))
                        @test read(exported) == read(ref.files[j])
                        old = GWAS(ref.files[j])
                        new = GWAS(file)
                        paired = binary_test_join(old, new, :marker_ID, expected)
                        @test paired.modelfrequency == paired.modelfrequency_1
                        tables = [filter(:Trait => ==(trait), f.output["marker effects trace_pair"]) for f in (ref,bin)]
                        joined = binary_test_join(tables..., :Marker_ID, expected)
                        for key in (:Estimate,:SD,:Model_Frequency)
                            @test joined[!,key] == joined[!,Symbol(key, "_1")]
                        end
                    end
                    for sliding in (false,true)
                        options = (; output_winVarProps=true, sliding_window=sliding, genetic_correlation=true,
                                     local_EBV=true)
                        a = GWAS(ref.model, "map.csv", ref.files...; options...)
                        ebv = read("localEBV1.txt")
                        b = GWAS(bin.model, "map.csv", bin.files...; options...)
                        @test isequal(a,b)
                        @test length(b[1]) == 3
                        @test read("localEBV1.txt") == ebv
                    end
                    @test isequal(GWAS(ref.model, false, ref.files[1]; window_size=8),
                                  GWAS(bin.model, false, bin.files[1]; window_size=8))
                    if seed == 96 && storage == :dense && !double
                        a = read_marker_effects(bin.files[1])
                        binary_fixture("permuted.jwas", reverse(markers), a[:,end:-1:1])
                        @test isequal(GWAS(bin.model, "map.csv", bin.files[1]),
                                      GWAS(bin.model, "map.csv", "permuted.jwas"))
                        @test_throws r"iterations" GWAS(bin.model, "map.csv", bin.files[1],
                            "permuted.jwas"; GWAS=false, genetic_correlation=true)
                        binary_fixture("badids.jwas", ["other";markers[2:end]], a)
                        @test_throws r"Marker IDs" GWAS(bin.model, "map.csv", "badids.jwas")
                    end
                finally
                    if storage == :stream
                        for f in (ref,bin)
                            JWAS.close_streaming_backend!(only(f.model.M).stream_backend)
                        end
                    end
                end
            end
        end
    end
end

@testset "SEM direct and derived files" begin
    mktempdir() do tmp
        cd(tmp) do
            pheno=dropmissing(CSV.read(Datasets.dataset("phenotypes.txt",dataset_name="demo_7animals"),DataFrame,missingstring=["NA"]),[:y1,:y2])
            for seed in (29,54)
                for fmt in (:text,:binary)
                    global genotypes=get_genotypes(Datasets.dataset("genotypes.txt",dataset_name="demo_7animals"),
                        [1.0 0.2;0.2 1.0];method="BayesC")
                    model=build_model("y1 = intercept + genotypes\ny2 = intercept + genotypes",[1.0 0.2;0.2 1.0])
                    runMCMC(model,copy(pheno);causal_structure=[0.0 0.0;1.0 0.0], chain_length=35,
                        burnin=5,output_samples_frequency=2,marker_trace_format=fmt,
                        printout_model_info=false,outputEBV=false,output_heritability=false,
                        output_folder="$fmt$seed",seed)
                end
                for typ in ("direct","indirect","overall")
                    @test read("text$seed/$(typ)_marker_effects_genotypes.txt")==read("binary$seed/$(typ)_marker_effects_genotypes.txt")
                end
            end
        end
    end
end

@testset "Random regression coefficient files" begin
    mktempdir() do tmp
        for seed in (7,23)
            for fmt in (:text,:binary)
                global rrm_test = get_genotypes([0 1; 1 2; 2 0; 2 1; 1 0; 0 2], [1.0 0.0;0.0 1.0];
                    method="BayesC",G_is_marker_variance=true,estimate_variance=false,df=1.0,estimatePi=false,
                    quality_control=false,copy_genotypes=true,double_precision=true)
                data=DataFrame(ID=repeat(rrm_test.obsID,2),time=repeat(1:2;inner=6),
                    y=[-1.,1.,2.,-1.,0.,2.,1.,0.,-1.,1.,0.,1.])
                model=build_model("y = intercept + rrm_test",1.;df=1.0,estimate_variance=false)
                runMCMC(model,data; RRM=[1.0 -1.0;1.0 1.0],chain_length=11,burnin=1,seed,output_samples_frequency=3,
                    output_folder=joinpath(tmp,"$fmt$seed"),outputEBV=false,output_heritability=false,marker_trace_frequency=2,
                    marker_trace_format=fmt,double_precision=true,printout_model_info=false)
            end
            for coeff in (1,2)
                file = "MCMC_samples_marker_effects_rrm_test_$coeff"
                a = read(joinpath(tmp,"text$seed",file*".txt"))
                @test a == read(export_marker_effects(joinpath(tmp,"binary$seed",file*".jwas"),tempname(tmp)))
            end
        end
    end
end
