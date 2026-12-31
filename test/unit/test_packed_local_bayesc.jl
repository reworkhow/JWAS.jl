using Test, JWAS, Random, LinearAlgebra, Statistics, DataFrames, CSV

@testset "Packed local BayesC validation" begin
    @test_throws ArgumentError LocalBayesC(width=0)
    @test_throws ArgumentError LocalBayesC(rounds=-1)
    @test_throws ArgumentError LocalBayesC(every=0)
    cfg = LocalBayesC(width=8)
    term = (storage_mode=:stream, method="BayesC", nMarkers=21)
    mme = (M=[term], nModels=1, traits_type=["continuous"])
    check(model=mme, device=:cpu, inner=2, independent=false) =
        JWAS.validate_local_bayesc(cfg, model, device, inner, independent)
    @test check()
    for inner in (true, false, 0, -2, 2.0, 3, 16)
        @test_throws ArgumentError check(mme, :cpu, inner)
    end
    @test_throws ArgumentError check(mme, :metal)
    @test_throws ArgumentError check(mme, :cpu, 2, true)
    for change in ((nModels=2,), (M=0,), (M=[term,term],), (traits_type=["categorical"],))
        @test_throws ArgumentError check(merge(mme, change))
    end
    for change in ((method="BayesB",), (storage_mode=:dense,), (nMarkers=7,))
        @test_throws ArgumentError check(merge(mme, (M=[merge(term, change)],)))
    end
end

@testset "Packed scores and residual corrections" begin
    rng = MersenneTwister(483321)
    lut = JWAS.packed_score_buffer()
    # Exercise every tail of the 32-call score loop and the four-call update.
    for n in (1:65..., 195, 4096, 44209:44212...), centered in (true,false)
        h = cld(n,4)
        p = rand(rng,UInt8,4h)
        storage = randn(rng,Float32,n+2)
        edges = storage[[1,end]]
        r = view(storage, 2:n+1)
        for off in (0,h,2h,3h)
            μ, Δ = 2f0*rand(rng,Float32), randn(rng,Float32)
            x = Vector{Float32}(undef,n)
            for i in 1:n
                g = Float32((p[off+cld(i,4)] >> ((i-1)%4*2)) & 0x03)
                x[i] = (g == 3f0 ? μ : g) - (centered ? μ : 0f0)
            end
            ref = dot(Float64.(x), Float64.(r))
            z = JWAS.packed_score(p,off,r,μ,centered,lut)
            @test isapprox(z,ref; atol=1e-5sqrt(n),rtol=2e-6)
            y = muladd.(Δ,x,r)
            JWAS.packed_residual!(r,p,off,Δ,μ,centered,lut)
            @test isapprox(y,r; rtol=1e-6)
        end
        @test storage[[1,end]] == edges
    end
    r = ones(Float32,5)
    for (off, buf) in ((-1,lut), (1,lut), (0,lut[1:255]))
        @test_throws BoundsError JWAS.packed_score(UInt8[0,0],off,r,.1f0,true,buf)
        @test_throws BoundsError JWAS.packed_residual!(r,UInt8[0,0],off,.02f0,.1f0,true,buf)
    end
end

# Use the separately tested conditional draws, but compute each score directly
# from a dense column and update the individual residual after every draw.
function dense_local_bayesc_reference!(X,r,R,V,α,β,δ,q,inner,cfg,active,origins,separate)
    shifted = active && rand(Bool)
    starts = origins[1+shifted]
    m = size(X,2)
    scratch = JWAS.LocalBayesCScratch(cfg.width)
    changes = 0
    function gibbs!(lo, hi)
        for start in lo:inner:hi
            block = start:min(start+inner-1,hi)
            for _ in block, j in block
                x = view(X,:,j)
                change = JWAS.bayesabc_draw_marker!(α,β,δ,j,dot(x,r),dot(x,x),
                    inv(R),inv(V),log(V),V,log(q[j]),log(1-q[j]))
                r .+= change .* x
            end
        end
    end
    for (i,first) in enumerate(starts)
        last = i == length(starts) ? m : starts[i+1]-1
        idx = first:last
        if active
            window = X[:,idx]
            old = α[idx]
            _, changed = JWAS.local_bayesc_window!(Random.default_rng(),scratch,
                window' * r,window' * window,R,view(α,idx),view(β,idx),view(δ,idx),
                view(q,idx),V,cfg.rounds)
            changes += changed
            r .+= window * (old - α[idx])
        end
        separate || gibbs!(first,last)
    end
    # A crossing Gibbs block must keep all its SNPs and its full repeat count.
    separate && gibbs!(1,m)
    return length(starts)*cfg.rounds*active, changes, rand()
end

function test_packed_local_sweeps(b,X,y,cfg,inner,origins; mixing=false, separate=false, cache=nothing)
    state = JWAS.PackedLocalBayesC(b,cfg,inner,cache; mixing)
    try
        a, c = state.plain, state.shifted
        @test (a.block_starts, c.block_starts) == origins
        @test (a === c) == (origins[1] == origins[2])
        @test isnothing(state.fast) == !separate
        if separate
            @test state.fast.block_starts == collect(1:inner:b.nMarkers)
        end
        @test a.tile === c.tile && a.packed === c.packed
        @test a.delta === c.delta && a.projection === c.projection
        grids = separate ? (a,c,state.fast) : (a,c)
        buffers = Base.IdSet{Any}()
        for w in grids, buf in (w.tile,w.packed,w.delta,w.projection,w.block_starts,w.grams)
            push!(buffers,buf)
        end
        payload = sum(sizeof,buffers)
        payload += sum(k->sizeof(getfield(state.scratch,k)),fieldnames(typeof(state.scratch)))
        payload += sum(sizeof,state.lookups)
        @test JWAS.packed_local_bytes(b,cfg,inner; mixing) == payload
        @test length(state.lookups) == (VERSION >= v"1.10" ? min(max(cfg.width,inner),Threads.nthreads()) : 1)
        for w in grids
            seekstart(b.io)
            offset = 0
            for (i,start) in enumerate(w.block_starts)
                n = JWAS.marker_block_width(b,w.block_starts,i)
                score = view(w.projection,1:n)
                JWAS.local_bayesc_project!(score,w,start,n,y,state.lookups)
                cols = view(X,:,start:start+n-1)
                @test score ≈ cols' * y atol=3e-5
                @test reshape(w.grams[offset+1:offset+n*n],n,n) ≈ cols' * cols rtol=3e-6
                offset += n*n
            end
        end
        m = size(X,2)
        R, V = 0.85f0, 0.037f0
        q = collect(range(0.45f0,0.93f0,length=m))
        q[[1,end]] = [0,1]
        β, δ = zeros(Float32,m), ones(Float32,m)
        β[[1,6,14]] = [0.12,-0.06,0.08]
        δ[end] = 0
        α = copy(β)
        r = y - X*α
        @test_throws ArgumentError JWAS.packed_bayesc_sweep!(state,nothing,r,R,[V,2V])
        attempts = changes = passes = 0
        for sweep in 1:12
            active = sweep in 2:cfg.every:12
            passes += active
            # Force both origins independent of Julia's RNG version.
            seed = 5148+sweep
            Random.seed!(seed)
            while active && rand(Bool) != iseven(passes)
                seed += 1
                Random.seed!(seed)
            end
            rr, aa, bb, dd = copy(r), copy(α), copy(β), copy(δ)
            Random.seed!(seed)
            count, changed, next = dense_local_bayesc_reference!(X,rr,R,V,
                aa,bb,dd,q,inner,cfg,active,origins,separate)
            attempts += count
            changes += changed
            Random.seed!(seed)
            JWAS.cpu_local_bayesc_sweep!(state,r,R,V,α,β,δ,b.xpRinvx,q)
            @test rand() == next
            @test (state.sweep,state.local_passes,state.attempts,state.changes) ==
                  (sweep,passes,attempts,changes)
            @test α ≈ aa atol=3e-5
            @test β ≈ bb atol=3e-5
            @test δ == dd
            @test α == β .* δ
            @test r ≈ rr atol=1e-4
            @test r ≈ y - X*α atol=1e-4
        end
    finally
        JWAS.release_cpu_buffers!(state)
        @test isempty(state.plain.grams) && isempty(state.shifted.grams)
        @test isnothing(state.fast) || isempty(state.fast.grams)
    end
end

@testset "Ordered packed local BayesC with linked markers" begin
    mktempdir() do dir
        rng = MersenneTwister(51201)
        n, m = 67, 21
        ids, markers = ["cow_$i" for i in 1:n], ["snp_$j" for j in 1:m]
        y = randn(rng,Float32,n)
        calls = rand(rng,0:2,n,m)
        for j in 1:m
            calls[j,j] = calls[n,j] = 9
        end
        calls[:,6] = calls[:,1]
        calls[:,14] = calls[:,1]
        calls[:,end] = calls[:,3]
        f = joinpath(dir,"calls.csv")
        CSV.write(f, hcat(DataFrame(ID=ids),DataFrame(calls,markers)))
        for center in (true,false)
            prefix = JWAS.prepare_packed_genotypes(f; center,quality_control=false,
                output_prefix=joinpath(dir,"packed_$center"))
            b = JWAS.load_streaming_backend(prefix)
            try
                @test b.centered == center
                @test b.obsID == ids && b.markerID == markers
                X = Matrix{Float32}(undef,n,m)
                for j in 1:m
                    μ = Float32(mean(filter(!=(9),calls[:,j])))
                    for i in 1:n
                        X[i,j] = (calls[i,j] == 9 ? μ : calls[i,j]) - (center ? μ : 0f0)
                    end
                end
                test_packed_local_sweeps(b,X,y,LocalBayesC(width=8,rounds=3,every=1),2,
                                         ([1,9,17],[1,5,13,21]))
                test_packed_local_sweeps(b,X,y,LocalBayesC(width=6,rounds=1,every=3),2,
                                         ([1,7,13,19],[1,3,9,15,21]))
                test_packed_local_sweeps(b,X,y,LocalBayesC(width=4,rounds=2,every=2),4,
                                         ([1,5,9,13,17,21],[1,5,9,13,17,21]))
                # Same window and inner width as above, now with a half-window
                # shift independent of the Gibbs grid. Only the shifted grid crosses.
                test_packed_local_sweeps(b,X,y,LocalBayesC(width=4,rounds=2),4,
                    ([1,5,9,13,17,21],[1,3,7,11,15,19]); mixing=true,separate=true)
                test_packed_local_sweeps(b,X,y,LocalBayesC(width=8,rounds=2),4,
                    ([1,9,17],[1,5,13,21]); mixing=true)
                # Non-divisible width, followed by a Gibbs block wider than
                # the odd exchange window. The latter has a three-SNP tail.
                test_packed_local_sweeps(b,X,y,LocalBayesC(width=7,rounds=2),4,
                    ([1,8,15],[1,4,11,18]); mixing=true,separate=true)
                cache = joinpath(dir,"crossing_$center.gram")
                cfg = LocalBayesC(width=5,rounds=2)
                origins = ([1,6,11,16,21],[1,3,8,13,18])
                test_packed_local_sweeps(b,X,y,cfg,6,origins; mixing=true,separate=true,cache)
                files = [cache,cache*".shifted",cache*".fast"]
                bytes = read.(files)
                @test all(!isempty,bytes)
                test_packed_local_sweeps(b,X,y,cfg,6,origins; mixing=true,separate=true,cache)
                @test read.(files) == bytes
            finally
                JWAS.close_streaming_backend!(b)
            end
        end
    end
end

@testset "Local BayesC packed runMCMC and annotation draws" begin
    mktempdir() do dir
        rng = MersenneTwister(8116)
        n, m = 67, 21
        ids, markers = ["id$i" for i in 1:n], ["marker$j" for j in 1:m]
        calls = rand(rng,0:2,n,m)
        calls[n,1] = 9
        calls[:,5] = calls[:,1]
        f = joinpath(dir,"genotypes.csv")
        CSV.write(f,hcat(DataFrame(ID=ids),DataFrame(calls,markers)))
        prefix = JWAS.prepare_packed_genotypes(f; quality_control=false,
            output_prefix=joinpath(dir,"packed"))
        data = DataFrame(ID=ids,y=randn(rng,Float32,n))
        A = Float64[isodd(j ÷ k) for j in 1:m, k in 1:2]
        cfg = LocalBayesC(width=8,rounds=3,every=3)
        cache = joinpath(dir,"local.gram")
        function fit(label,sampler)
            folder = joinpath(dir,label)
            annotated = !isnothing(sampler)
            global test_packed_local_geno = get_genotypes(prefix,0.04; storage=:packed,
                method="BayesC",Pi=0.8,G_is_marker_variance=true,estimatePi=annotated,
                annotations=annotated ? A : false,annotation_sampler=sampler)
            model = nothing
            try
                model = build_model("y = intercept + test_packed_local_geno",1.0)
                @test_throws ArgumentError runMCMC(model,copy(data); local_bayesc=cfg,
                    fast_blocks=3,output_folder=joinpath(dir,"invalid"))
                out = runMCMC(model,copy(data); local_bayesc=cfg,compute=:cpu,
                    fast_blocks=2,packed_gram_cache=cache,chain_length=24,burnin=2,
                    seed=873,output_folder=folder,output_samples_frequency=1,
                    output_marker_effect_samples=false,outputEBV=false,
                    output_heritability=false,printout_model_info=false)
                @test out === model.output
                diag = only(eachrow(out["Local BayesC"]))
                meta = only(eachrow(out["MCMC metadata"]))
                @test (diag.width,diag.rounds,diag.every) == (8,3,3)
                @test diag.sweeps == meta.effective_passes == 12
                @test diag.local_passes == 4  # passes 2, 5, 8 and 11
                @test diag.attempts in (3*4*3):3:(4*4*3)
                @test 0 <= diag.changes <= diag.attempts
                @test isfinite(diag.setup_seconds) && diag.setup_seconds >= 0
                term = only(model.M)
                @test diag.workspace_bytes == JWAS.packed_local_bytes(term.stream_backend,cfg,2)
                @test CSV.read(joinpath(folder,"Local_BayesC.txt"),DataFrame) == out["Local BayesC"]
                @test meta.retained_draws == 10
                @test size(term.genotypes) == (n,0)
                @test all(isfinite,only(term.α))
                @test only(term.α) == only(term.β) .* only(term.δ)
                path = joinpath(folder,"MCMC_samples_annotation_test_packed_local_geno.txt")
                @test isfile(path) == annotated
                if annotated
                    draws = CSV.read(path,DataFrame)
                    @test nrow(draws) == meta.retained_draws
                    @test all(isfinite,Matrix(draws))
                    @test draws.selected[end] == count(isone,only(term.δ))
                    @test all(0 .<= draws.mean_inclusion .<= 1)
                    return draws
                end
                return nothing
            finally
                isnothing(model) || close(model)
                close(test_packed_local_geno)
                global test_packed_local_geno = nothing
            end
        end
        slice = BayesCProbit(sampler=:slice,slope_sd=0.25)
        fresh = fit("fresh",slice)
        files = [cache,cache*".shifted"]
        bytes = read.(files)
        @test all(!isempty,bytes)
        @test bytes[1] != bytes[2]
        @test fresh == fit("replay",slice)
        fit("mean",BayesCProbit(sampler=:mean,slope_sd=0.25))
        fit("plain",nothing)
        @test bytes == read.(files)
    end
end
