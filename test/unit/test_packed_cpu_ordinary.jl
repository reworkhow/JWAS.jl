using Test, JWAS, DataFrames, LinearAlgebra, Random

@testset "Ordinary packed CPU sweeps" begin
    function marker_key(id)
        name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
        return occursin(r"^[+-]?\d+(?:\.0+)?$", name) ? string(parse(Int, first(split(name, '.')))) : name
    end

    # Use the original one-column data and immediate residual updates. The dense
    # single-trait loops accept exactly these columns and the packed norms.
    function reference_sweep!(g, residuals, R, variances)
        if g.ntraits > 1
            state = JWAS.packed_mt_bayesc_state(g, R)
            projection = zeros(Float32, 1, g.ntraits)
            for (j, x) in enumerate(g.mArray)
                for t in eachindex(residuals)
                    projection[1,t] = dot(x, residuals[t])
                end
                change = JWAS.packed_mt_bayesc_draw_marker!(state, projection, 1, j)
                for t in eachindex(residuals)
                    iszero(change[t]) || axpy!(change[t], x, residuals[t])
                end
            end
        elseif g.method == "BayesR"
            JWAS.BayesR!(g, only(residuals), R)
        elseif g.method == "BayesL"
            JWAS.BayesL!(g, only(residuals), R)
        elseif g.method == "RR-BLUP"
            JWAS.BayesC0!(g, only(residuals), R)
        else
            JWAS.BayesABC!(g, only(residuals), R, variances)
        end
    end

    function check_sweeps(w, columns, method, sampler)
        backend = w.backend
        p = backend.nMarkers
        nt = sampler === nothing ? 1 : 2
        rng = MersenneTwister(319)
        α = [0.02f0 .* randn(rng, Float32, p) for _ in 1:nt]
        δ = method == "BayesR" ? [fill(4, p)] : [ones(Float32, p) for _ in 1:nt]
        R = nt == 1 ? 1.2f0 : Float32[1.2 0.1; 0.1 0.8]
        G = (val=nt == 1 ? 0.1f0 : Float32[0.1 0.02; 0.02 0.15],)
        variances = method == "BayesC" ? fill(0.1f0, p) : rand(rng, Float32, p) .+ 0.01f0
        # Exercise marker-specific priors for BayesC and BayesR and the joint
        # annotated prior for both multi-trait samplers.
        priors = rand(rng, p, 4)
        priors ./= sum(priors; dims=2)
        annotations = nt > 1 || method == "BayesR" ? (snp_pi=priors,) : false
        π = if nt > 1
            Dict([a,b] => 0.25 for a in 0:1 for b in 0:1)
        elseif method == "BayesC"
            priors[:, 1]
        else
            method == "BayesA" ? 0.0 : 0.45
        end
        reference = (; method, ntraits=nt, multi_trait_sampler=sampler, α, β=copy.(α), δ, G,
            π, annotations, gammaArray=rand(rng, p) .+ 0.1, markerID=backend.markerID,
            mArray=columns, mRinvArray=columns, mpRinvm=backend.xpRinvx)
        tested = merge(deepcopy(reference), (; stream_backend=backend))
        residuals = [randn(rng, Float32, backend.nObs) for _ in 1:nt]
        actual = copy.(residuals)

        states(g) = Dict((t, marker_key(id)) => (g.α[t][j], g.β[t][j], g.δ[t][j])
                         for t in 1:nt for (j, id) in enumerate(g.markerID))
        for seed in (127, 829)
            Random.seed!(seed)
            reference_sweep!(reference, residuals, R, variances)
            next_random = rand(UInt64)
            Random.seed!(seed)
            if nt > 1
                JWAS.packed_mt_bayesc_sweep!(w, tested, actual, R)
            elseif method == "BayesR"
                JWAS.packed_bayesr_sweep!(w, tested, only(actual), R, 5, 2)
            elseif method in ("BayesL", "RR-BLUP")
                JWAS.packed_gaussian_sweep!(w, tested, only(actual), R)
            else
                JWAS.packed_bayesc_sweep!(w, tested, only(actual), R, variances)
            end
            @test rand(UInt64) == next_random
            @test isequal(actual, residuals)
            left, right = states(reference), states(tested)
            @test length(left) == length(right) == nt * p
            @test keys(left) == keys(right)
            @test all(isequal(left[key], right[key]) for key in keys(left))
        end
    end

    mktempdir() do dir
        rng = MersenneTwister(209)
        # Cover all four packed byte tails, panels smaller than one tile, a
        # full tile, one last column and a larger partial tile.
        for (n, p) in ((17, 3), (18, 32), (19, 33), (20, 67)), center in (true, false)
            ids = ["009"; "12.0"; ["snp-$j" for j in 3:p]]
            calls = rand(rng, 0:2, n, p)
            calls[1:3, :] .= 0:2
            calls[end, :] .= 9
            file = tempname(dir)
            open(file, "w") do io
                println(io, "ID,", join(ids, ','))
                for i in 1:n
                    println(io, "a", i, ',', join(view(calls, i, :), ','))
                end
            end
            prefix = prepare_streaming_genotypes(file; quality_control=false, center)
            backend = JWAS.load_streaming_backend(prefix)
            try
                w = JWAS.CPUPackedOrdinaryWorkspace(backend)
                @test size(w.tile) == (n, min(32, p))
                @test sizeof(w.packed) + sizeof(w.tile) == JWAS.cpu_ordinary_workspace_bytes(backend)
                columns = [JWAS.decode_marker!(zeros(Float32, n), backend, j) for j in 1:p]
                @test marker_key.(backend.markerID) == marker_key.(ids)
                @test allunique(marker_key.(ids))
                # Each pass starts at EOF. Copy the views before the tile is reused.
                for _ in 1:2
                    indices = Int[]
                    decoded = Dict{String,Vector{Float32}}()
                    JWAS.foreach_cpu_marker!(w) do j, x
                        push!(indices, j)
                        decoded[marker_key(backend.markerID[j])] = copy(x)
                    end
                    @test indices == collect(1:p)
                    @test length(decoded) == p && Set(keys(decoded)) == Set(marker_key.(ids))
                    @test all(isequal(decoded[marker_key(id)], columns[j]) for (j,id) in enumerate(ids))
                end
                if p == 67
                    for method in ("BayesA", "BayesB", "BayesC", "BayesR", "BayesL", "RR-BLUP")
                        @testset "$method center=$center" begin
                            check_sweeps(w, columns, method, nothing)
                        end
                    end
                    for sampler in (:I, :II)
                        @testset "Joint BayesC $sampler center=$center" begin
                            check_sweeps(w, columns, "BayesC", sampler)
                        end
                    end
                end
                JWAS.release_cpu_buffers!(w)
                @test isempty(w.packed) && isempty(w.tile)
                @test isopen(backend.io)

                if p == 67 && center
                    # Allow the previous single-column estimate, but only half the new tile.
                    base = JWAS.estimate_marker_memory(n, p; element_bytes=sizeof(Float32),
                                                       storage_mode=:stream)
                    tile = JWAS.cpu_ordinary_workspace_bytes(backend)
                    ratio = (base.bytes_total + tile ÷ 2) / Sys.total_memory()
                    global ordinary_guard_geno = get_genotypes(prefix, 0.1; storage=:stream, method="BayesC")
                    model = nothing
                    try
                        model = build_model("y = intercept + ordinary_guard_geno", 1.0)
                        pheno = DataFrame(ID=backend.obsID, y=randn(rng, Float32, n))
                        @test_throws r"Estimated marker memory usage exceeds.*storage=:packed.*compute=cpu, workspace="s runMCMC(
                            model, pheno; chain_length=4, seed=12, memory_guard=:error,
                            memory_guard_ratio=ratio, output_folder=tempname(dir), outputEBV=false,
                            output_marker_effect_samples=false, output_heritability=false)
                    finally
                        model === nothing || close(model)
                        close(ordinary_guard_geno)
                        global ordinary_guard_geno = nothing
                    end
                end
            finally
                JWAS.close_streaming_backend!(backend)
            end
        end
    end
end
