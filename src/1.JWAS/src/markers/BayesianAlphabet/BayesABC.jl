# Use the genotype precision for in-place block residual accumulation.
function bayesc_block_residual!(residual, block, delta)
    scale = one(eltype(block))
    mul!(residual,block,delta,scale,scale)
    nothing
end

# Other methods share the ABC sampler and retain upstream residual arithmetic.
legacy_abc_block_residual!(residual, block, delta) = mul!(residual,block,delta,1.0,1.0)
legacy_mt_abc_block_residual!(residual, block, delta) = (residual[:] = residual + block*delta)

function megaBayesABC!(genotypes,wArray,vare,locus_effect_variances)
    Threads.@threads for i in 1:length(wArray) #ntraits
         BayesABC!(genotypes.mArray,genotypes.mRinvArray,genotypes.mpRinvm,
                    wArray[i],genotypes.α[i],genotypes.β[i],genotypes.δ[i],vare[i,i],
                    [vari[i,i] for vari in locus_effect_variances],genotypes.π[i])
    end
end


function BayesABC!(genotypes,ycorr,vare,locus_effect_variances)
    BayesABC!(genotypes.mArray,genotypes.mRinvArray,genotypes.mpRinvm,
              ycorr,genotypes.α[1],genotypes.β[1],genotypes.δ[1],vare,
              locus_effect_variances,genotypes.π)
end

@inline function bayesabc_pi_vector(π, nMarkers::Integer)
    if π isa AbstractVector
        length(π) == nMarkers || error("BayesABC pi vector length $(length(π)) must match the number of markers ($nMarkers).")
        return π
    end
    return fill(π, nMarkers)
end

function bayesabc_initial_indicators(genotypes, effects::AbstractVector{T}, π) where T
    exclusion = bayesabc_pi_vector(π, length(effects))
    indicators = ones(T, length(effects))
    for j in eachindex(effects, exclusion)
        if isone(exclusion[j])
            iszero(effects[j]) || throw(ArgumentError(
                "Starting marker effect for $(genotypes.name), trait $(only(genotypes.trait_names)), marker $(genotypes.markerID[j]) must be zero when Pi excludes this marker."))
            indicators[j] = zero(T)
        end
    end
    return indicators
end

@inline function bayesabc_draw_marker!(α,β,δ,
                                       j::Int,
                                       xRinvy,
                                       xpRinvx_j,
                                       invVarRes,
                                       invVarEffect_j,
                                       logVarEffect_j,
                                       varEffect_j,
                                       logDelta0,
                                       logPiComp)
    rhs = (xRinvy + xpRinvx_j*α[j])*invVarRes
    lhs = xpRinvx_j*invVarRes + invVarEffect_j
    invLhs = 1/lhs
    gHat   = rhs*invLhs
    logDelta1  = -0.5*(log(lhs) + logVarEffect_j - gHat*rhs) + logPiComp
    probDelta1 = 1/(1+ exp(logDelta0 - logDelta1))
    oldAlpha = α[j]

    if rand() < probDelta1
        δ[j] = 1
        β[j] = gHat + randn()*sqrt(invLhs)
        α[j] = β[j]
        return oldAlpha-α[j]
    else
        δ[j] = 0
        β[j] = randn()*sqrt(varEffect_j)
        α[j] = 0
        return oldAlpha
    end
end

@inline function bayesabc_update_marker!(x,
                                         yCorr,
                                         α,β,δ,
                                         j::Int,
                                         xRinvy,
                                         xpRinvx_j,
                                         invVarRes,
                                         invVarEffect_j,
                                         logVarEffect_j,
                                         varEffect_j,
                                         logDelta0,
                                         logPiComp)
    delta = bayesabc_draw_marker!(α,β,δ,j,xRinvy,xpRinvx_j,invVarRes,invVarEffect_j,
                                 logVarEffect_j,varEffect_j,logDelta0,logPiComp)
    if δ[j] != 0 || delta != 0
        BLAS.axpy!(delta,x,yCorr)
    end
    return nothing
end

function BayesABC!(xArray,xRinvArray,xpRinvx,
                   yCorr,
                   α,β,δ,
                   vare,varEffects,π)

    nMarkers      = length(α)
    pi_vec        = bayesabc_pi_vector(π, nMarkers)
    logPi         = log.(pi_vec)
    logPiComp     = log.(1 .- pi_vec)
    invVarRes     = 1/vare
    invVarEffects = 1 ./  varEffects
    logVarEffects = log.(varEffects)

    for j=1:nMarkers
        x, xRinv = xArray[j], xRinvArray[j]
        bayesabc_update_marker!(x,yCorr,α,β,δ,j,
                                dot(xRinv,yCorr),xpRinvx[j],
                                invVarRes,invVarEffects[j],logVarEffects[j],varEffects[j],
                                logPi[j],logPiComp[j])
    end
end

function BayesABC_streaming!(genotypes,ycorr,vare,locus_effect_variances)
    BayesABC_streaming!(genotypes.stream_backend,genotypes.mpRinvm,
                        ycorr,genotypes.α[1],genotypes.β[1],genotypes.δ[1],vare,
                        locus_effect_variances,genotypes.π)
end

# Optional compute extensions provide their own packed ABC workspaces.
function packed_bayesc_sweep! end

function BayesABC_streaming!(backend,xpRinvx,
                             yCorr,
                             α,β,δ,
                             vare,varEffects,π)
    nMarkers      = length(α)
    pi_vec        = bayesabc_pi_vector(π, nMarkers)
    logPi         = log.(pi_vec)
    logPiComp     = log.(1 .- pi_vec)
    invVarRes     = 1/vare
    invVarEffects = 1 ./ varEffects
    logVarEffects = log.(varEffects)
    marker_buffer = Vector{eltype(yCorr)}(undef, backend.nObs)

    for j in 1:nMarkers
        decode_marker!(marker_buffer,backend,j)
        bayesabc_update_marker!(marker_buffer,yCorr,α,β,δ,j,
                                dot(marker_buffer,yCorr),xpRinvx[j],
                                invVarRes,invVarEffects[j],logVarEffects[j],varEffects[j],
                                logPi[j],logPiComp[j])
    end
end


function BayesABC_block!(genotypes,ycorr,vare,locus_effect_variances,Rinv=ones(eltype(ycorr),length(ycorr)),independent_blocks=false)
    BayesABC_block!(genotypes.MArray,genotypes.mpRinvm,
              genotypes.genotypes,genotypes.MpRinvM,
              ycorr,genotypes.α[1],genotypes.β[1],genotypes.δ[1],vare,
              locus_effect_variances,genotypes.π,Rinv,independent_blocks;
              residual_update! = genotypes.method == "BayesC" ? bayesc_block_residual! : legacy_abc_block_residual!)
end

function BayesABC_block!(XArray,xpRinvx,
                   X, XpRinvX,
                   yCorr,
                   α,β,δ,
                   vare,varEffects,π,Rinv,independent_blocks=false;residual_update! = bayesc_block_residual!)
    if independent_blocks == true
        return BayesABC_block_independent!(XArray,xpRinvx,
                                           X,XpRinvX,
                                           yCorr,
                                           α,β,δ,
                                           vare,varEffects,π,Rinv;residual_update!)
    end

    nMarkers      = length(α)
    pi_vec        = bayesabc_pi_vector(π, nMarkers)
    logPi         = log.(pi_vec)
    logPiComp     = log.(1 .- pi_vec)
    invVarRes     = 1/vare
    invVarEffects = 1 ./  varEffects
    logVarEffects = log.(varEffects)
    XpRinvX       = XpRinvX
    nblocks       = length(XpRinvX)
    start_pos     = 0
    max_block_size = maximum(size(XpRinvX[i],1) for i in 1:nblocks)
    αold_block = Vector{eltype(α)}(undef,max_block_size)
    rhs_block = Vector{eltype(yCorr)}(undef,max_block_size)
    unit_weights = is_unit_weights(Rinv)
    for i in 1:nblocks
        block_size  = size(XpRinvX[i],1)
        block_start = start_pos + 1
        block_end   = start_pos + block_size
        block_range = block_start:block_end
        copyto!(view(αold_block,1:block_size),view(α,block_range))
        XpRinvycorr = view(rhs_block,1:block_size)
        block_rhs!(XpRinvycorr,XArray[i],yCorr,Rinv,unit_weights)
        nreps       = block_size #user-defined nreps=block_size, outer_niter =niter/block_size
        for reps = 1:nreps
            for j=1:block_size #additional code to save all sampled αs is needed
                locus_j    = start_pos+j
                rhs        = (XpRinvycorr[j] + xpRinvx[locus_j]*α[locus_j])*invVarRes
                lhs        = xpRinvx[locus_j]*invVarRes + invVarEffects[locus_j]
                invLhs     = 1/lhs
                gHat       = rhs*invLhs
                logDelta1  = -0.5*(log(lhs) + logVarEffects[locus_j] - gHat*rhs) + logPiComp[locus_j]
                probDelta1 = 1/(1+ exp(logPi[locus_j] - logDelta1))
                oldAlpha   = α[locus_j]

                if rand() < probDelta1
                    δ[locus_j] = 1
                    β[locus_j] = gHat + randn()*sqrt(invLhs)
                    α[locus_j] = β[locus_j]
                    BLAS.axpy!(oldAlpha-α[locus_j],view(XpRinvX[i],:,j),XpRinvycorr)
                else
                    if oldAlpha != 0
                        BLAS.axpy!(oldAlpha,view(XpRinvX[i],:,j),XpRinvycorr)
                    end
                    δ[locus_j] = 0
                    β[locus_j] = randn()*sqrt(varEffects[locus_j])
                    α[locus_j] = 0
                end
            end
        end

        @views begin
            αold_view = view(αold_block,1:block_size)
            αold_view .-= α[block_range]
            residual_update!(yCorr,XArray[i],αold_view)
        end
        start_pos += block_size
    end
end

function BayesABC_block_independent!(XArray,xpRinvx,
                                     X, XpRinvX,
                                     yCorr,
                                     α,β,δ,
                                     vare,varEffects,π,Rinv;residual_update! = bayesc_block_residual!)
    nMarkers      = length(α)
    pi_vec        = bayesabc_pi_vector(π, nMarkers)
    logPi         = log.(pi_vec)
    logPiComp     = log.(1 .- pi_vec)
    invVarRes     = 1/vare
    invVarEffects = 1 ./  varEffects
    logVarEffects = log.(varEffects)
    nblocks       = length(XpRinvX)
    block_sizes   = [size(XpRinvX[i],1) for i in 1:nblocks]
    block_offsets = cumsum([0; block_sizes[1:end-1]])
    yCorr_snapshot = copy(yCorr)
    unit_weights  = is_unit_weights(Rinv)
    block_deltas  = Vector{Vector{eltype(α)}}(undef,nblocks)
    block_seeds   = rand(UInt,nblocks)

    Threads.@threads for i in 1:nblocks
        rng = MersenneTwister(block_seeds[i])
        block_size  = block_sizes[i]
        start_pos   = block_offsets[i]
        block_range = start_pos + 1:start_pos + block_size
        old_alpha   = copy(view(α,block_range))
        XpRinvycorr = Vector{eltype(yCorr)}(undef,block_size)
        block_rhs!(XpRinvycorr,XArray[i],yCorr_snapshot,Rinv,unit_weights)
        nreps       = block_size

        for reps = 1:nreps
            for j=1:block_size
                locus_j    = start_pos+j
                rhs        = (XpRinvycorr[j] + xpRinvx[locus_j]*α[locus_j])*invVarRes
                lhs        = xpRinvx[locus_j]*invVarRes + invVarEffects[locus_j]
                invLhs     = 1/lhs
                gHat       = rhs*invLhs
                logDelta1  = -0.5*(log(lhs) + logVarEffects[locus_j] - gHat*rhs) + logPiComp[locus_j]
                probDelta1 = 1/(1+ exp(logPi[locus_j] - logDelta1))
                oldAlpha   = α[locus_j]

                if rand(rng) < probDelta1
                    δ[locus_j] = 1
                    β[locus_j] = gHat + randn(rng)*sqrt(invLhs)
                    α[locus_j] = β[locus_j]
                    BLAS.axpy!(oldAlpha-α[locus_j],view(XpRinvX[i],:,j),XpRinvycorr)
                else
                    if oldAlpha != 0
                        BLAS.axpy!(oldAlpha,view(XpRinvX[i],:,j),XpRinvycorr)
                    end
                    δ[locus_j] = 0
                    β[locus_j] = randn(rng)*sqrt(varEffects[locus_j])
                    α[locus_j] = 0
                end
            end
        end

        old_alpha .-= α[block_range]
        block_deltas[i] = old_alpha
    end

    for i in 1:nblocks
        residual_update!(yCorr,XArray[i],block_deltas[i])
    end
    return nothing
end
