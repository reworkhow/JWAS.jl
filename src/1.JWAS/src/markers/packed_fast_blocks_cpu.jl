mutable struct CPUPackedFastBlockWorkspace
    backend::Packed2BitBackend
    block_starts::Vector{Int}
    packed::Vector{UInt8}
    tile::Matrix{Float32}
    grams::Vector{Float32}
    projection::Vector{Float32}
    delta::Vector{Float32}
end

function cpu_fast_block_workspace_bytes(backend, starts)
    width, gram_entries = fast_block_gram_shape(backend, starts)
    packed_bytes = Int128(backend.stride_bytes) * width
    tile_entries = Int128(backend.nObs) * width
    return packed_bytes + sizeof(Float32) * (tile_entries + gram_entries + 2 * width)
end

@inline function cpu_fast_block_call(bits, center, imputed)
    code = bits & 0x03
    return ifelse(code == 0x03, imputed, Float32(code) - center)
end

function decode_cpu_fast_block_column!(w, first_marker, column)
    backend = w.backend
    packed, tile = w.packed, w.tile
    mean = backend.marker_means[first_marker+column-1]
    center = backend.centered ? mean : 0f0
    imputed = backend.centered ? 0f0 : mean
    packed_offset = (column - 1) * backend.stride_bytes
    full_bytes, tail = divrem(backend.nObs, 4)
    @inbounds @simd for byte in 1:full_bytes
        bits = packed[packed_offset+byte]
        row = 4 * (byte - 1) + 1
        tile[row, column] = cpu_fast_block_call(bits, center, imputed)
        tile[row+1, column] = cpu_fast_block_call(bits >> 2, center, imputed)
        tile[row+2, column] = cpu_fast_block_call(bits >> 4, center, imputed)
        tile[row+3, column] = cpu_fast_block_call(bits >> 6, center, imputed)
    end
    if tail != 0
        @inbounds bits = packed[packed_offset+full_bytes+1]
        @inbounds for i in 1:tail
            tile[4*full_bytes+i, column] = cpu_fast_block_call(bits >> (2*(i-1)), center, imputed)
        end
    end
    return nothing
end

function decode_cpu_fast_block!(w, first_marker, count)
    backend = w.backend
    read!(backend.io, view(w.packed, 1:(count*backend.stride_bytes)))
    # Before Julia 1.10, launching tasks can advance the sampler's RNG.
    if VERSION >= v"1.10" && Threads.nthreads() > 1 && count > 1
        Threads.@threads for column in 1:count
            decode_cpu_fast_block_column!(w, first_marker, column)
        end
    else
        for column in 1:count
            decode_cpu_fast_block_column!(w, first_marker, column)
        end
    end
    return view(w.tile, :, 1:count)
end

function build_cpu_fast_block_grams!(grams, w)
    backend = w.backend
    max_cross_product = 4f0 * backend.nObs
    offset = 0
    seekstart(backend.io)
    @showprogress desc="Building packed CPU fast-block Gram matrices ..." for (block, first_marker) in enumerate(w.block_starts)
        count = marker_block_width(backend, w.block_starts, block)
        tile = decode_cpu_fast_block!(w, first_marker, count)
        gram = reshape(view(grams, (offset+1):(offset+count^2)), count, count)
        BLAS.syrk!('L', 'T', 1f0, tile, 0f0, gram)
        @inbounds for column in 1:count, row in 1:(column-1)
            gram[row, column] = gram[column, row]
        end
        if !all(value -> abs(value) <= max_cross_product, gram)
            error("Invalid packed CPU Gram cross-products in block $block.")
        end
        for k in 1:count
            expected = backend.xpRinvx[first_marker+k-1]
            if !isapprox(gram[k, k], expected; rtol=1f-3, atol=0.05f0)
                error("Packed CPU Gram diagonal disagrees with the packed marker norm in block $block, marker $(first_marker+k-1).")
            end
        end
        offset += count^2
    end
    return nothing
end

function make_cpu_fast_block_workspace(backend::Packed2BitBackend, starts, cache_path)
    width, entries = fast_block_gram_shape(backend, starts)
    w = CPUPackedFastBlockWorkspace(
        backend, starts, Vector{UInt8}(undef, backend.stride_bytes * width),
        Matrix{Float32}(undef, backend.nObs, width), Vector{Float32}(undef, Int(entries)),
        Vector{Float32}(undef, width), Vector{Float32}(undef, width))
    try
        cache_status = load_or_build_fast_gram!(w.grams, backend, w.block_starts, cache_path) do grams
            build_cpu_fast_block_grams!(grams, w)
        end
        if cache_path !== nothing
            println("Packed CPU fast-block Gram cache $(cache_status) at $(cache_path).")
        end
        set_fast_block_diagonals!(w)
    catch
        release_cpu_fast_block_buffers!(w)
        rethrow()
    end
    return w
end

function release_cpu_fast_block_buffers!(w::CPUPackedFastBlockWorkspace)
    # Completed decoder tasks can keep their workspace closure between fits.
    w.packed = UInt8[]
    w.tile = Matrix{Float32}(undef, 0, 0)
    w.grams = Float32[]
    return nothing
end

function packed_bayesc_sweep!(w::CPUPackedFastBlockWorkspace, geno, ycorr, vare, var_effects)
    return cpu_fast_block_sweep!(w, ycorr, vare, var_effects, geno.α[1], geno.β[1],
                                 geno.δ[1], geno.mpRinvm, geno.π)
end

function cpu_fast_block_sweep!(w, ycorr, vare, var_effects, α, β, δ, xpRinvx, π)
    backend = w.backend
    pi = bayesabc_pi_vector(π, backend.nMarkers)
    log_pi = log.(pi)
    log_inclusion = log.(1 .- pi)
    inv_residual_variance = 1 / vare
    inv_marker_variances = 1 ./ var_effects
    log_marker_variances = log.(var_effects)
    gram_offset = 0
    seekstart(backend.io)

    for (block, first_marker) in enumerate(w.block_starts)
        count = marker_block_width(backend, w.block_starts, block)
        tile = decode_cpu_fast_block!(w, first_marker, count)
        projection = view(w.projection, 1:count)
        delta = view(w.delta, 1:count)
        mul!(projection, transpose(tile), ycorr)
        copyto!(delta, 1, α, first_marker, count)

        # Match dense fast blocks: one ordered inner pass per SNP in this block.
        @inbounds for _ in 1:count, k in 1:count
            j = first_marker + k - 1
            change = bayesabc_draw_marker!(α, β, δ, j, projection[k], xpRinvx[j],
                inv_residual_variance, inv_marker_variances[j], log_marker_variances[j],
                var_effects[j], log_pi[j], log_inclusion[j])
            if !iszero(change)
                column_start = gram_offset + (k-1) * count + 1
                column = view(w.grams, column_start:(column_start+count-1))
                BLAS.axpy!(change, column, projection)
            end
        end

        changed = false
        @inbounds for k in 1:count
            delta[k] -= α[first_marker+k-1]
            changed |= !iszero(delta[k])
        end
        if changed
            bayesc_block_residual!(ycorr, tile, delta)
        end
        gram_offset += count^2
    end
    return nothing
end

function packed_bayesr_sweep!(::Nothing, geno, ycorr, vare, iter, burnin)
    return cpu_bayesr_marker_sweep!(geno.stream_backend, ycorr, geno.α[1], geno.δ[1],
                                   geno.mpRinvm, bayesr_sweep_state(geno, vare))
end

function cpu_bayesr_marker_sweep!(backend::Packed2BitBackend, ycorr, α, δ, xpRinvx, state)
    marker_buffer = Vector{eltype(ycorr)}(undef, backend.nObs)
    for j in eachindex(α)
        decode_marker!(marker_buffer, backend, j)
        change = bayesr_draw_marker!(state, α, δ, j, dot(marker_buffer, ycorr), xpRinvx[j])
        if δ[j] != 1 || !iszero(change)
            BLAS.axpy!(change, marker_buffer, ycorr)
        end
    end
    return nothing
end

function packed_bayesr_sweep!(w::CPUPackedFastBlockWorkspace, geno, ycorr, vare, iter, burnin)
    return cpu_bayesr_fast_block_sweep!(w, ycorr, geno.α[1], geno.δ[1], geno.mpRinvm,
                                       bayesr_sweep_state(geno, vare), iter, burnin)
end

function cpu_bayesr_fast_block_sweep!(w, ycorr, α, δ, xpRinvx, state, iter, burnin)
    draw! = (j, projection) -> bayesr_draw_marker!(state, α, δ, j, projection, xpRinvx[j])
    repeats = count -> bayesr_block_nreps(iter, burnin, count)
    return cpu_ordered_fast_block_sweep!(w, ycorr, α, draw!, repeats)
end

function packed_gaussian_sweep!(::Nothing, geno, ycorr, vare)
    return cpu_gaussian_marker_sweep!(geno.stream_backend, ycorr, geno.α[1], geno.mpRinvm,
                                      gaussian_sweep_state(geno, vare))
end

function cpu_gaussian_marker_sweep!(backend::Packed2BitBackend, ycorr, α, marker_norms, state)
    marker_buffer = Vector{eltype(ycorr)}(undef, backend.nObs)
    for j in eachindex(α)
        decode_marker!(marker_buffer, backend, j)
        change = gaussian_draw_marker!(state, α, j, dot(marker_buffer, ycorr), marker_norms[j])
        BLAS.axpy!(change, marker_buffer, ycorr)
    end
    return nothing
end

function packed_gaussian_sweep!(w::CPUPackedFastBlockWorkspace, geno, ycorr, vare)
    return cpu_gaussian_fast_block_sweep!(w, ycorr, geno.α[1], geno.mpRinvm,
                                          gaussian_sweep_state(geno, vare))
end

function cpu_gaussian_fast_block_sweep!(w, ycorr, α, marker_norms, state)
    draw! = (j, projection) -> gaussian_draw_marker!(state, α, j, projection, marker_norms[j])
    return cpu_ordered_fast_block_sweep!(w, ycorr, α, draw!, identity)
end

function cpu_ordered_fast_block_sweep!(w, ycorr, α, draw!::Draw, repeats::Repeats) where {Draw,Repeats}
    backend = w.backend
    gram_offset = 0
    seekstart(backend.io)

    for (block, first_marker) in enumerate(w.block_starts)
        count = marker_block_width(backend, w.block_starts, block)
        tile = decode_cpu_fast_block!(w, first_marker, count)
        projection = view(w.projection, 1:count)
        delta = view(w.delta, 1:count)
        mul!(projection, transpose(tile), ycorr)
        copyto!(delta, 1, α, first_marker, count)

        @inbounds for _ in 1:repeats(count), k in 1:count
            j = first_marker + k - 1
            change = draw!(j, projection[k])
            if !iszero(change)
                column_start = gram_offset + (k - 1) * count + 1
                column = view(w.grams, column_start:(column_start + count - 1))
                BLAS.axpy!(change, column, projection)
            end
        end

        @inbounds for k in 1:count
            delta[k] -= α[first_marker + k - 1]
        end
        mul!(ycorr, tile, delta, 1f0, 1f0)
        gram_offset += count^2
    end
    return nothing
end
