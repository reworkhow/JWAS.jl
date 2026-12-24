using Test, JWAS, DataFrames, CSV, Random
if get(ENV, "RUN_METAL_TESTS", "false") == "true"
    using Metal
end

@testset "Independent models from one genotype input" begin
    mktempdir() do tmp
        # Deliberately mix numeric and non-numeric IDs in genomic order.
        rng = MersenneTwister(193)
        ids = string.(1:17)
        markers = ["snp10", "2", "snp3", "-7", "200", "snp1", "snp9"]
        p = length(markers)
        x = hcat([shuffle(rng, [zeros(Int, 8); 1; fill(2, 8)]) for _ in markers]...)
        data = DataFrame(ID=ids, y1=randn(rng, 17), y2=randn(rng, 17))
        file = joinpath(tmp, "data.csv")
        CSV.write(file, hcat(select(data, :ID), DataFrame(x, markers)))
        prefix = JWAS.prepare_streaming_genotypes(file; output_prefix=joinpath(tmp, "packed"),
                                                  quality_control=false)
        annotation = reshape(Float64.(isodd.(1:p)), :, 1)
        cov = [0.25 0.02; 0.02 0.2]
        eq1 = "y1 = intercept + reuse_input"
        eq2 = eq1 * "; y2 = intercept + reuse_input"
        function load_input(storage, ntraits, annotated)
            starts = zeros(Float32, ntraits * p)
            starts[2] = 0.1f0
            Pi = ntraits == 1 ? 0.5 : Dict([0,0]=>0.50, [1,0]=>0.15, [0,1]=>0.15, [1,1]=>0.20)
            return get_genotypes(storage === :dense ? file : prefix, ntraits == 1 ? 0.25 : cov;
                storage, method="BayesC", Pi, df=4.0, estimatePi=true, G_is_marker_variance=true,
                starting_value=starts, annotations=annotated ? annotation : false, quality_control=false)
        end
        make_model(ntraits) = build_model(ntraits == 1 ? eq1 : eq2, ntraits == 1 ? 1.0 : [1.0 0.1; 0.1 1.0])
        function fit(model, seed, blocks, compute)
            cache = only(model.M).storage_mode === :stream && blocks !== false ?
                joinpath(tmp, "blocks-$compute.gram") : nothing
            out = runMCMC(model, copy(data); seed, chain_length=90, burnin=5,
                output_samples_frequency=2, output_folder=tempname(tmp), printout_model_info=false,
                outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                fast_blocks=blocks, packed_compute=compute, packed_block_size=3, packed_gram_cache=cache)
            return out["marker effects reuse_input"]
        end
        function marker_key(id)
            key = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
            return occursin(r"^[+-]?\d+(?:\.0+)?$", key) ? string(parse(Int, first(split(key, '.')))) : string(key)
        end
        function compare_to_fresh(a, b, ntraits)
            left, right = copy(a), reverse(b)
            expected = Set(("y$t", marker_key(id)) for t in 1:ntraits for id in markers)
            on = [:Trait, :Marker_ID]
            for table in (left, right)
                table.Marker_ID = marker_key.(table.Marker_ID)
                @test nrow(table) == length(expected) == p * ntraits
                @test allunique(table, on)
                @test Set(zip(table.Trait, table.Marker_ID)) == expected
            end
            joined = innerjoin(left, right; on, validate=(true, true), makeunique=true)
            @test nrow(joined) == length(expected)
            @test allunique(joined, on)
            @test Set(zip(joined.Trait, joined.Marker_ID)) == expected
            for id in ("snp10", "2")
                matchrow(row) = row.Trait == "y1" && row.Marker_ID == id
                sample = only(eachrow(filter(matchrow, joined)))
                @test sample.Estimate == only(filter(matchrow, left).Estimate)
                @test sample.Estimate_1 == only(filter(matchrow, right).Estimate)
            end
            for field in (:Estimate, :SD, :Model_Frequency)
                @test all(isfinite, joined[!, field])
                @test joined[!, field] == joined[!, Symbol(field, "_1")]
            end
        end

        backends = [(:dense, :cpu), (:stream, :cpu)]
        get(ENV, "RUN_METAL_TESTS", "false") == "true" && push!(backends, (:stream, :metal))
        for (storage, compute) in backends, ntraits in (1, 2), blocks in (false, 3), annotated in (false, true)
            @testset "$storage $compute traits=$ntraits blocks=$blocks annotations=$annotated" begin
                global reuse_input = load_input(storage, ntraits, annotated)
                source = reuse_input
                first_model, second_model = make_model(ntraits), make_model(ntraits)
                a, b = only(first_model.M), only(second_model.M)
                @test a !== b && a !== source && b !== source
                @test a.G !== b.G && b.G !== source.G
                @test a.genetic_variance !== b.genetic_variance
                @test a.G.df == b.G.df == (ntraits == 1 ? 4 : 6)
                @test source.G.df == 4 && source.ntraits === false
                @test a.α !== b.α && b.α !== source.α
                @test a.genotypes === b.genotypes === source.genotypes
                if annotated
                    @test a.annotations.design_matrix === b.annotations.design_matrix === source.annotations.design_matrix
                    @test a.annotations.coefficients !== b.annotations.coefficients
                    @test a.annotations.liability !== b.annotations.liability
                end
                if storage === :stream
                    aa, bb = a.stream_backend, b.stream_backend
                    @test aa.io !== bb.io && bb.io !== source.stream_backend.io
                    @test aa.packed_buffer !== bb.packed_buffer
                    @test aa.marker_means === bb.marker_means
                    @test samefile(stat(aa.io), stat(bb.io))
                    JWAS.decode_marker!(zeros(Float32, length(ids)), aa, 2)
                    @test position(bb.io) == position(source.stream_backend.io) == 0
                end

                before = deepcopy((b.G.val, b.π, b.α))
                first_results = fit(first_model, 193, blocks, compute)
                @test (b.G.val, b.π, b.α) == before
                @test b.meanAlpha === b.δ === b.β === false
                @test source.α == before[3] && source.G.val == before[1]
                @test source.meanAlpha === false
                first_state = deepcopy((a.G.val, a.π, a.α, a.meanAlpha))
                if annotated
                    @test all(iszero, b.annotations.liability)
                    @test all(iszero, source.annotations.liability)
                end
                close(first_model)
                storage === :stream && @test isopen(b.stream_backend.io)
                second_results = fit(second_model, 617, blocks, compute)
                @test (a.G.val, a.π, a.α, a.meanAlpha) == first_state
                @test first(a.meanAlpha) !== first(b.meanAlpha)
                close(second_model)
                # A new build after both fits must also start from the original input.
                later = make_model(ntraits)
                @test (only(later.M).G.val, only(later.M).π, only(later.M).α) == before
                close(later)
                close(source)
                for (seed, results) in ((193, first_results), (617, second_results))
                    global reuse_input = load_input(storage, ntraits, annotated)
                    fresh = make_model(ntraits)
                    close(reuse_input)
                    compare_to_fresh(results, fit(fresh, seed, blocks, compute), ntraits)
                    close(fresh)
                end
            end
        end

        @testset "Row alignment and trait labels belong to the model" begin
            global reuse_input = load_input(:dense, 1, false)
            m1 = make_model(1)
            m2 = build_model("y2 = intercept + reuse_input", 1.0)
            source = reuse_input
            global reuse_input = nothing
            @test only(m1.M).trait_names == ["y1"]
            @test only(m2.M).trait_names == ["y2"]
            for (m, rows) in ((m1, 1:10), (m2, 8:17))
                runMCMC(m, data[rows, :]; chain_length=12, seed=321, output_folder=tempname(tmp),
                    prediction_equation="reuse_input",
                    outputEBV=false, output_heritability=false, output_marker_effect_samples=false)
                @test only(m.M).obsID == ids[rows]
                @test parent(only(m.M).genotypes) === source.genotypes
            end
            @test only(m1.M).obsID == ids[1:10]
            @test source.obsID == ids
            @test source.genotypes == Float32.(x .- 1)
        end

        @testset "Method-specific state stays private" begin
            for method in ("BayesA", "BayesB", "BayesL", "RR-BLUP", "BayesR")
                global reuse_input = get_genotypes(file, 0.25; method, quality_control=false,
                    annotations=method == "BayesR" ? annotation : false,
                    Pi=method == "BayesR" ? [0.5, 0.2, 0.2, 0.1] : 0.4)
                a, b = make_model(1), make_model(1)
                fit(a, 123, false, :cpu)
                @test reuse_input.method == only(b.M).method == method
                @test only(b.M).α === reuse_input.α === false
                @test only(b.M).G.val === reuse_input.G.val === false
                @test only(b.M).π == reuse_input.π
                if method == "BayesR"
                    @test only(a.M).annotations.snp_pi !== only(b.M).annotations.snp_pi
                    @test only(b.M).annotations.snp_pi == reuse_input.annotations.snp_pi
                    @test only(b.M).annotations.coefficients == reuse_input.annotations.coefficients
                    @test only(b.M).annotations.coefficients !== reuse_input.annotations.coefficients
                end
                fit(b, 234, false, :cpu)
                @test first(only(a.M).α) !== first(only(b.M).α)
            end
        end

        @testset "An open model keeps its own packed generation" begin
            global reuse_input = load_input(:stream, 1, false)
            m1, m2 = make_model(1), make_model(1)
            readers = (only(m1.M).stream_backend, only(m2.M).stream_backend)
            try
                # Exercise simultaneous reads with independent positions and scratch buffers.
                tasks = map(enumerate(readers)) do (i, reader)
                    Threads.@spawn begin
                        buf = zeros(Float32, length(ids))
                        all(1:100) do k
                            j = mod1(k * i, p)
                            JWAS.decode_marker!(buf, reader, j) == x[:, j] .- 1
                        end
                    end
                end
                @test all(fetch.(tasks))
                # Run an ordinary and a block chain on the same file. A serial
                # rerun from a new model must reproduce each chain by marker ID.
                schedules = ((m1, 231, false), (m2, 579, 3))
                chains = map(schedules) do (model, seed, blocks)
                    Threads.@spawn fit(model, seed, blocks, :cpu)
                end
                results = fetch.(chains)
                for ((_, seed, blocks), parallel) in zip(schedules, results)
                    serial = make_model(1)
                    try
                        compare_to_fresh(parallel, fit(serial, seed, blocks, :cpu), 1)
                    finally
                        close(serial)
                    end
                end
                replacement = joinpath(tmp, "replacement.csv")
                CSV.write(replacement, hcat(select(data, :ID), DataFrame(2 .- x, markers)))
                JWAS.prepare_streaming_genotypes(replacement; output_prefix=prefix, quality_control=false)
                @test_throws r"Reload.*get_genotypes" make_model(1)
                @test JWAS.decode_marker!(zeros(Float32, length(ids)), readers[1], 1) == x[:, 1] .- 1
            finally
                close(m1)
                close(m2)
                close(reuse_input)
            end
            @test all(reader -> !isopen(reader.io), readers)
        end

        @testset "Building models never copies the full dense panel" begin
            panel = rand(rng, Float32, 2048, 1024)
            global reuse_input = get_genotypes(panel, 0.5; quality_control=false, center=false, copy_genotypes=false)
            m1 = make_model(1)
            allocated = @allocated make_model(1)
            @test only(m1.M).genotypes === panel
            @test allocated < sizeof(panel) ÷ 4
        end
        global reuse_input = nothing
    end
end
