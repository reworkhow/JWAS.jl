"""
    LocalBayesC(; width=384, rounds=4, every=1)

Optional joint marker updates for single-trait packed CPU BayesC. Pass as
`local_bayesc=LocalBayesC(...)` to `runMCMC` with an integer fast-block size
dividing `width`. The ordinary fast-block scan is retained. Starting on pass
two, add `rounds` auxiliary marker-set draws in each window every `every`
passes. The two window origins differ by half the number of inner blocks
(rounded down). The individual residual carries dependence across windows.
The support changes count includes intermediate draws, not unique SNPs.
"""
struct LocalBayesC
    width::Int
    rounds::Int
    every::Int
    function LocalBayesC(; width::Int=384, rounds::Int=4, every::Int=1)
        width>0 && rounds>0 && every>0 ||
            throw(ArgumentError("LocalBayesC width, rounds and every must be positive."))
        new(width,rounds,every)
    end
end

function validate_local_bayesc(cfg::Union{Nothing,LocalBayesC}, mme, device, fast_blocks, independent_blocks;
                               mixing=false)
    (device === :cpu && !independent_blocks && mme.nModels==1 &&
     mme.M != 0 && length(mme.M)==1 && only(mme.M).storage_mode===:stream &&
     only(mme.M).method=="BayesC" && all(==("continuous"),mme.traits_type)) ||
        throw(ArgumentError("LocalBayesC requires a single continuous trait and one ordered packed CPU BayesC term."))
    if mixing
        m = only(mme.M).nMarkers
        isnothing(cfg) || cfg.width <= m || throw(ArgumentError(
            "better_mixing_window ($(cfg.width)) cannot exceed the marker count ($m). Set a smaller window."))
        (fast_blocks === true || (fast_blocks isa Integer && 0 < fast_blocks < m)) ||
            throw(ArgumentError("better_mixing requires fast_blocks=true or a positive integer smaller than the marker count."))
    else
        (!isnothing(cfg) && fast_blocks isa Integer && !(fast_blocks isa Bool) && fast_blocks>0 &&
         cfg.width % fast_blocks == 0 && cfg.width <= only(mme.M).nMarkers) ||
            throw(ArgumentError("LocalBayesC width must be a multiple of an integer fast_blocks size and cannot exceed the marker count."))
    end
    return true
end

# One workspace per concurrent task. Unpack the 256 possible byte patterns
# into four centered Float32 calls, independently of marker length. The
# workspace avoids materializing and reading a full dosage vector.
const PackedScoreQuad = NTuple{4,VecElement{Float32}}
const PACKED_DOSAGES = [ntuple(k -> VecElement(Float32((v >> (2*(k-1))) & 3)), Val(4)) for v in 0:255]
const PACKED_ZERO = ntuple(_ -> VecElement(0f0), Val(4))
packed_score_buffer() = Vector{PackedScoreQuad}(undef,256)
@inline function _lookup_center!(lut, μ, centered)
    center = centered ? μ : 0f0
    impute = centered ? 0f0 : μ
    @inbounds for k in 1:256
        x = PACKED_DOSAGES[k]
        lut[k] = ntuple(i->VecElement(ifelse(x[i].value==3f0,impute,x[i].value-center)), Val(4))
    end
    return nothing
end
@inline function _lookup_score(x,r,k,y)
    @inbounds z = (VecElement(r[k]),VecElement(r[k+1]),VecElement(r[k+2]),VecElement(r[k+3]))
    # Register arithmetic only. Portable LLVM vector operations, no pointer
    # manipulation and no architecture-specific instructions.
    return Base.llvmcall("""
        %p = fmul contract <4 x float> %0, %1
        %s = fadd contract <4 x float> %p, %2
        ret <4 x float> %s
    """, PackedScoreQuad, Tuple{PackedScoreQuad,PackedScoreQuad,PackedScoreQuad}, x,z,y)
end
function packed_score(p::Vector{UInt8}, offset::Int, r::AbstractVector{Float32}, μ::Float32, centered::Bool, lut::Vector{PackedScoreQuad})
    n = length(r)
    @boundscheck begin
        Base.require_one_based_indexing(r)
        0 <= offset <= length(p)-cld(n,4) || throw(BoundsError(p,offset+cld(n,4)))
        length(lut) >= 256 || throw(BoundsError(lut,256))
    end
    _lookup_center!(lut,μ,centered)
    a = b = c = d = e = f = g = h = PACKED_ZERO
    @inbounds for j in 1:8:((n>>2)-7)
        k = 4j-3
        a = _lookup_score(lut[Int(p[offset+j])+1], r, k, a)
        b = _lookup_score(lut[Int(p[offset+j+1])+1], r, k+4, b)
        c = _lookup_score(lut[Int(p[offset+j+2])+1], r, k+8, c)
        d = _lookup_score(lut[Int(p[offset+j+3])+1], r, k+12, d)
        e = _lookup_score(lut[Int(p[offset+j+4])+1], r, k+16, e)
        f = _lookup_score(lut[Int(p[offset+j+5])+1], r, k+20, f)
        g = _lookup_score(lut[Int(p[offset+j+6])+1], r, k+24, g)
        h = _lookup_score(lut[Int(p[offset+j+7])+1], r, k+28, h)
    end
    total = 0f0
    @inbounds for i in 1:4
        l = (a[i].value+b[i].value)+(c[i].value+d[i].value)
        v = (e[i].value+f[i].value)+(g[i].value+h[i].value)
        total += l+v
    end
    @inbounds for i in ((n>>5)<<5)+1:n
        x = lut[Int(p[offset+((i-1)>>2)+1])+1][((i-1)&3)+1].value
        total = muladd(r[i],x,total)
    end
    return total
end
# Sparse correction for one changed effect (old minus new). Reuse the
# per-task buffer after the packed_score pass has completed.
function packed_residual!(r::AbstractVector{Float32}, p::Vector{UInt8}, offset::Int,
                          change::Float32, μ::Float32, centered::Bool,
                          lut::Vector{PackedScoreQuad})
    n = length(r)
    @boundscheck begin
        Base.require_one_based_indexing(r)
        0 <= offset <= length(p)-cld(n,4) || throw(BoundsError(p,offset+cld(n,4)))
        length(lut) >= 256 || throw(BoundsError(lut,256))
    end
    iszero(change) && return nothing
    _lookup_center!(lut,μ,centered)
    @inbounds for j in 1:(n>>2)
        x = lut[Int(p[offset+j])+1]
        k = 4j-3
        for i in 1:4
            r[k+i-1] = muladd(change,x[i].value,r[k+i-1])
        end
    end
    @inbounds for i in ((n>>2)<<2)+1:n
        x = lut[Int(p[offset+((i-1)>>2)+1])+1][((i-1)&3)+1].value
        r[i] = muladd(change,x,r[i])
    end
    return nothing
end

# Static chunk ownership keeps lookup buffers task-private even if a task
# migrates between threads. No worker draws random numbers.
local_projection_workers(width) = VERSION >= v"1.10" ? min(width, Threads.nthreads()) : 1

mutable struct PackedLocalBayesC
    config::Union{Nothing,LocalBayesC}
    local_exchanges::Bool
    inner::Int
    plain::CPUPackedFastBlockWorkspace
    shifted::CPUPackedFastBlockWorkspace
    fast::Union{Nothing,CPUPackedFastBlockWorkspace}
    scratch::LocalBayesCScratch
    lookups::Vector{Vector{PackedScoreQuad}}
    sweep::Int
    local_passes::Int
    attempts::Int
    changes::Int
end

function local_bayesc_starts(m, width, inner; mixing=false)
    a = collect(1:width:m)
    # Standalone LocalBayesC historically shifts by whole inner blocks.
    # Better mixing sets its exchange boundaries independently of the Gibbs grid.
    shift = mixing ? width ÷ 2 : (width ÷ inner ÷ 2)*inner
    b = iszero(shift) ? a : [1; collect((1+shift):width:m)]
    # Fusing the two scans is safe only when neither origin cuts a full block.
    aligned = iszero(width % inner) && iszero(shift % inner)
    fast = aligned ? nothing : (inner == width ? a : collect(1:inner:m))
    return a, b, fast
end

# HMC alone uses the same packed projections and Gibbs kernel as the optional
# moves, with just the ordered Gibbs grid and no exchange grid.
function _packed_bayesc_grids(m, cfg, inner, mixing)
    if isnothing(cfg)
        starts = collect(1:inner:m)
        return starts, starts, nothing
    end
    return local_bayesc_starts(m,cfg.width,inner; mixing)
end

function packed_local_bytes(b, cfg, inner; mixing=false, local_exchanges=!isnothing(cfg))
    a,c,fast = _packed_bayesc_grids(b.nMarkers,cfg,inner,mixing)
    width = isnothing(cfg) ? inner : max(cfg.width,inner)
    result = cpu_fast_block_workspace_bytes(b,a)
    result += sizeof(PackedScoreQuad)*256*local_projection_workers(width)
    if local_exchanges
        result += local_bayesc_scratch_bytes(cfg.width) + 2*sizeof(Float64)*(width-cfg.width)
    else
        result += 2*sizeof(Float64)*width
    end
    result += Int128(length(a))*sizeof(Int)
    if c !== a
        result += last(fast_block_gram_shape(b,c))*sizeof(Float32) + Int128(length(c))*sizeof(Int)
    end
    if !isnothing(fast) && fast !== a
        result += cpu_fast_block_workspace_bytes(b,fast) + Int128(length(fast))*sizeof(Int)
    end
    return result
end

function PackedLocalBayesC(b, cfg::Union{Nothing,LocalBayesC}, inner::Int, cache;
                          mixing=false, local_exchanges=!isnothing(cfg))
    first, shifted, starts = _packed_bayesc_grids(b.nMarkers,cfg,inner,mixing)
    a = make_cpu_fast_block_workspace(b,first,cache)
    # Reuse all decode and projection buffers. Only the two sets of within-
    # window cross-products and the partition origins have to be distinct.
    c = a
    fast = nothing
    try
        if shifted !== first
            ngrams = last(fast_block_gram_shape(b,shifted))
            c = CPUPackedFastBlockWorkspace(b,shifted,a.packed,a.tile,
                Vector{Float32}(undef,Int(ngrams)),a.projection,a.delta)
            altcache = cache isa AbstractString ? string(cache,".shifted") : cache
            load_or_build_fast_gram!(c.grams,b,shifted,altcache) do grams
                build_cpu_fast_block_grams!(grams,c)
            end
        end
        if starts === first
            fast = a
        elseif !isnothing(starts)
            fastcache = cache isa AbstractString ? string(cache,".fast") : cache
            fast = make_cpu_fast_block_workspace(b,starts,fastcache)
        end
        width = isnothing(cfg) ? inner : max(cfg.width,inner)
        lookups = [packed_score_buffer() for _ in 1:local_projection_workers(width)]
        # A fused Gibbs scan may span several blocks, even without Local.
        scratch = LocalBayesCScratch(width; exchange_width=local_exchanges ? cfg.width : 0)
        return PackedLocalBayesC(cfg,local_exchanges,inner,a,c,fast,scratch,lookups,0,0,0,0)
    catch
        isnothing(fast) || fast === a || release_cpu_buffers!(fast)
        release_cpu_buffers!(a)
        c===a || release_cpu_buffers!(c)
        rethrow()
    end
end

function release_cpu_buffers!(w::PackedLocalBayesC)
    isnothing(w.fast) || w.fast === w.plain || release_cpu_buffers!(w.fast)
    release_cpu_buffers!(w.plain)
    w.shifted === w.plain || release_cpu_buffers!(w.shifted)
    nothing
end

function packed_bayesc_sweep!(w::PackedLocalBayesC, geno, ycorr, vare, var_effects)
    v=first(var_effects)
    all(==(v),var_effects) || throw(ArgumentError("LocalBayesC requires one common slab variance."))
    cpu_local_bayesc_sweep!(w,ycorr,vare,v,only(geno.α),only(geno.β),only(geno.δ),
                            geno.mpRinvm,bayesabc_pi_vector(geno.π,geno.nMarkers))
end

function cpu_local_bayesc_sweep!(state::PackedLocalBayesC,r,R,V,α,β,δ,norms,q)
    state.sweep += 1
    # The ordinary first sweep replaces JWAS's placeholder indicators. Even
    # when skipping the auxiliary step, update every marker and the residual.
    active = state.local_exchanges && state.sweep>1 && (state.sweep-2) % state.config.every == 0
    state.local_passes += active
    w = active && rand(Bool) ? state.shifted : state.plain
    if isnothing(state.fast)
        return local_bayesc_scan!(state,w,r,R,V,α,β,δ,norms,q,active,true)
    end
    # Finish the exchange scan before entering the first Gibbs block. Each
    # scan projects the same live residual, including all preceding changes.
    active && local_bayesc_scan!(state,w,r,R,V,α,β,δ,norms,q,true,false)
    return local_bayesc_scan!(state,state.fast,r,R,V,α,β,δ,norms,q,false,true)
end

function local_bayesc_scan!(state,w,r,R,V,α,β,δ,norms,q,exchange,gibbs)
    inner = state.inner
    b = w.backend
    invR,invV,logV = inv(R),inv(V),log(V)
    offset=0
    seekstart(b.io)
    for (i,start) in enumerate(w.block_starts)
        n = marker_block_width(b,w.block_starts,i)
        idx = start:(start+n-1)
        score = view(w.projection,1:n)
        old = view(w.delta,1:n)
        copyto!(old,1,α,start,n)
        gram = reshape(view(w.grams,(offset+1):(offset+n*n)),n,n)
        offset += n*n
        local_bayesc_project!(score,w,start,n,r,state.lookups)
        if exchange
            attempts,changes = local_bayesc_window!(Random.default_rng(),state.scratch,score,gram,R,
                view(α,idx),view(β,idx),view(δ,idx),view(q,idx),V,state.config.rounds)
            state.attempts += attempts
            state.changes += changes
        end
        if gibbs
            # Changes also affect the scores of later blocks in a fused scan.
            logq,logp = state.scratch.h,state.scratch.logodds
            @inbounds for k in 1:n
                prob = q[start+k-1]
                logq[k],logp[k] = log(prob),log(1-prob)
            end
            for lo in 1:inner:n
                hi = min(lo+inner-1,n)
                @inbounds for _ in lo:hi, k in lo:hi
                    j = start+k-1
                    change = bayesabc_draw_marker!(α,β,δ,j,score[k],norms[j],invR,invV,logV,
                                                   V,logq[k],logp[k])
                    if !iszero(change)
                        @simd for h in 1:n
                            score[h] += change*gram[h,k]
                        end
                    end
                end
            end
        end
        for k in 1:n
            diff = old[k]-α[start+k-1]
            if !iszero(diff)
                packed_residual!(r, w.packed, (k-1)*b.stride_bytes, diff,
                                 b.marker_means[start+k-1], b.centered, state.lookups[1])
            end
        end
    end
    return nothing
end

function local_projection_chunk!(score, w, start, columns, r, lut)
    b = w.backend
    for k in columns
        score[k] = packed_score(w.packed, (k-1)*b.stride_bytes, r,
                                 b.marker_means[start+k-1], b.centered, lut)
    end
    return nothing
end

function local_bayesc_project!(score,w,start,n,r,lookups)
    b = w.backend
    read!(b.io, view(w.packed, 1:(n*b.stride_bytes)))
    count = min(length(lookups), n)
    if count > 1
        Threads.@threads for worker in 1:count
            columns = (1+fld(n*(worker-1),count)):fld(n*worker,count)
            local_projection_chunk!(score, w, start, columns, r, lookups[worker])
        end
    else
        local_projection_chunk!(score, w, start, 1:n, r, lookups[1])
    end
    return nothing
end
