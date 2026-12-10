function megaBayesL!(genotypes,wArray,vare)
    Threads.@threads for i in 1:length(wArray) #ntraits
        BayesL!(genotypes.mArray,genotypes.mRinvArray,genotypes.mpRinvm,
            wArray[i],genotypes.α[i],genotypes.gammaArray,vare[i,i],genotypes.G.val[i,i])
    end
end

function BayesL!(genotypes,ycorr,vare)
    BayesL!(genotypes.mArray,genotypes.mRinvArray,genotypes.mpRinvm,
            ycorr,genotypes.α[1],genotypes.gammaArray,vare,genotypes.G.val)
end

function megaBayesC0!(genotypes,wArray,vare)
    Threads.@threads for i in 1:length(wArray) #ntraits
        BayesL!(genotypes.mArray,genotypes.mRinvArray,genotypes.mpRinvm,
                wArray[i],genotypes.α[i],[1.0],vare[i,i],genotypes.G.val[i,i])
    end
end

function BayesC0!(genotypes,ycorr,vare)
    BayesL!(genotypes.mArray,genotypes.mRinvArray,genotypes.mpRinvm,
            ycorr,genotypes.α[1],[1.0],vare,genotypes.G.val)
end

function gaussian_sweep_state(vare, vEff, gammaArray)
    # The ordinary sampler uses the common variance for a one-element scale array.
    local_scales = gammaArray !== nothing && length(gammaArray) > 1 ? gammaArray : nothing
    return (; vare, λ=vare/vEff, local_scales)
end

function gaussian_sweep_state(genotypes, vare)
    if genotypes.method == "BayesL"
        return gaussian_sweep_state(vare, genotypes.G.val, genotypes.gammaArray)
    elseif genotypes.method == "RR-BLUP"
        return gaussian_sweep_state(vare, genotypes.G.val, nothing)
    end
    throw(ArgumentError("The Gaussian marker sampler requires BayesL or RR-BLUP."))
end

@inline function gaussian_draw_marker!(state, α, j, projection, norm)
    rhs = projection + norm * α[j]
    penalty = state.local_scales === nothing ? state.λ : state.λ / state.local_scales[j]
    lhs = norm + penalty
    invLhs = 1.0 / lhs
    mean = invLhs * rhs
    oldAlpha = α[j]
    α[j] = mean + randn() * sqrt(invLhs * state.vare)
    return oldAlpha - α[j]
end

function BayesL!(xArray,xRinvArray,xpRinvx,
                 yCorr,
                 α,gammaArray,
                 vRes,vEff)
    state = gaussian_sweep_state(vRes, vEff, gammaArray)
    for j in 1:length(α)
        x, xRinv = xArray[j], xRinvArray[j]
        change = gaussian_draw_marker!(state, α, j, dot(xRinv, yCorr), xpRinvx[j])
        BLAS.axpy!(change, x, yCorr)
    end
end

function Gaussian_block!(genotypes, ycorr, vare, Rinv)
    return Gaussian_block!(genotypes.MArray, genotypes.mpRinvm, genotypes.MpRinvM,
                           ycorr, genotypes.α[1], gaussian_sweep_state(genotypes, vare), Rinv)
end

function Gaussian_block!(blocks, marker_norms, block_grams, ycorr, α, state, Rinv)
    width = maximum(block -> size(block, 2), blocks)
    old_effects = Vector{eltype(α)}(undef, width)
    rhs = Vector{eltype(ycorr)}(undef, width)
    unit_weights = is_unit_weights(Rinv)
    first_marker = 1

    for (block, gram) in zip(blocks, block_grams)
        count = size(block, 2)
        projection = view(rhs, 1:count)
        delta = view(old_effects, 1:count)
        copyto!(delta, 1, α, first_marker, count)
        block_rhs!(projection, block, ycorr, Rinv, unit_weights)

        for _ in 1:count, k in 1:count
            j = first_marker + k - 1
            change = gaussian_draw_marker!(state, α, j, projection[k], marker_norms[j])
            if !iszero(change)
                BLAS.axpy!(change, view(gram, :, k), projection)
            end
        end

        delta .-= view(α, first_marker:(first_marker + count - 1))
        bayesc_block_residual!(ycorr, block, delta)
        first_marker += count
    end
    return nothing
end
