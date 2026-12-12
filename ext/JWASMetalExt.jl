module JWASMetalExt

import JWAS, Metal
using LinearAlgebra: BLAS, mul!
using ProgressMeter: @showprogress

using JWAS: marker_block_width, fast_block_gram_shape, load_or_build_fast_gram!,
            set_fast_block_diagonals!

struct MetalPackedWorkspace{G,H}
    backend::JWAS.Packed2BitBackend
    gpu::G
    host::H
    grams::Matrix{Float32}
end

struct MetalPackedFastBlockWorkspace{G,H,S}
    backend::JWAS.Packed2BitBackend
    gpu::G
    host::H
    block_starts::S
    grams::Vector{Float32}
end

gram_cache_entries(width) = width * (width - 1) ÷ 2
const FAST_GRAM_SLAB_ROWS = 8192

function metal_buffer_bytes(backend, width::Int128, ntraits=1)
    rows = Int128(backend.nObs)
    packed_bytes = Int128(backend.stride_bytes) * width
    floats = rows * width + width^2 + width + ntraits * (rows + 2 * width)
    return packed_bytes + sizeof(Float32) * floats
end

function workspace_bytes(backend, block_size; ntraits=1)
    width = Int128(min(block_size, backend.nMarkers))
    tiles = cld(backend.nMarkers, width)
    return metal_buffer_bytes(backend, width, ntraits) +
           sizeof(Float32) * tiles * gram_cache_entries(width)
end

mt_workspace_bytes(backend, block_size, ntraits) = workspace_bytes(backend, block_size; ntraits)

function fast_block_tile_width(width)
    # Align larger tile widths for the GPU matrix kernels.
    return width >= 64 && width % 8 != 0 ? cld(width, 64) * 64 : width
end

function fast_block_workspace_bytes(backend, block_starts; ntraits=1)
    width, entries = fast_block_gram_shape(backend, block_starts)
    tile_width = Int128(fast_block_tile_width(width))
    slab_rows = min(backend.nObs, FAST_GRAM_SLAB_ROWS)
    return metal_buffer_bytes(backend, tile_width, ntraits) +
           sizeof(Float32) * (entries + slab_rows * tile_width)
end

mt_fast_block_workspace_bytes(backend, block_starts, ntraits) =
    fast_block_workspace_bytes(backend, block_starts; ntraits)

@inline function packed_dosage(packed, means, row, marker, stride, centered)
    @inbounds begin
        byte = packed[marker * stride + (row >> 2) + UInt32(1)]
        code = (byte >> ((row & UInt32(3)) << 1)) & 0x03
        mean = means[marker + UInt32(1)]
    end
    call = ifelse(code == 0x03, mean, Float32(code))
    return ifelse(centered, call - mean, call)
end

function decode_tile!(tile, packed, means, rows, stride, count, centered)
    index = Metal.thread_position_in_grid().x
    if index <= UInt32(length(tile))
        offset = index - UInt32(1)
        marker, row = divrem(offset, rows)
        @inbounds if marker < count
            tile[index] = packed_dosage(packed, means, row, marker, stride, centered)
        else
            tile[index] = 0f0
        end
    end
    return nothing
end

function decode_gram_slab!(slab, packed, means, first_row, rows, stride, count, centered)
    position = Metal.thread_position_in_grid()
    slab_row = position.x - UInt32(1)
    marker = position.y - UInt32(1)
    row = first_row + slab_row
    @inbounds if slab_row < UInt32(size(slab, 1))
        value = row < rows && marker < count ?
            packed_dosage(packed, means, row, marker, stride, centered) : 0f0
        slab[position.x, position.y] = value
    end
    return nothing
end

function read_packed_tile!(w, first_marker, count)
    backend = w.backend
    bytes = count * backend.stride_bytes
    read!(backend.io, view(w.host.packed, 1:bytes))
    copyto!(w.host.means, 1, backend.marker_means, first_marker, count)
    return nothing
end

function stage_tile!(w, first_marker, count)
    backend = w.backend
    read_packed_tile!(w, first_marker, count)
    grid = cld(length(w.gpu.tile), 256)
    Metal.@metal threads=256 groups=grid decode_tile!(
        w.gpu.tile, w.gpu.packed, w.gpu.means, UInt32(backend.nObs),
        UInt32(backend.stride_bytes), UInt32(count), backend.centered)
    return nothing
end

function metal_buffers(backend, width; ntraits=nothing)
    Metal.functional() || error("Packed Metal sampling needs a functional Metal device.")
    rows = backend.nObs
    Int128(rows) * width < typemax(UInt32) ||
        throw(ArgumentError("Packed Metal tile is too large. Reduce packed_block_size."))
    packed = Metal.MtlArray{UInt8,1,Metal.SharedStorage}(undef, backend.stride_bytes * width)
    means = Metal.MtlArray{Float32,1,Metal.SharedStorage}(undef, width)
    trait_dims = ntraits === nothing ? () : (ntraits,)
    projection = similar(means, (width, trait_dims...))
    delta = similar(projection)
    residual = similar(means, (rows, trait_dims...))
    tile = Metal.MtlArray{Float32,2,Metal.PrivateStorage}(undef, rows, width)
    gram = Metal.MtlArray{Float32,2,Metal.SharedStorage}(undef, width, width)
    gpu = (; packed, means, projection, delta, residual, tile, gram)
    host = map(a -> unsafe_wrap(Array, a), (; packed, means, projection, delta, residual, gram))
    return gpu, host
end

function make_workspace(backend::JWAS.Packed2BitBackend, block_size::Int; ntraits=nothing)
    width = min(block_size, backend.nMarkers)
    gpu, host = metal_buffers(backend, width; ntraits)
    entries = gram_cache_entries(width)
    grams = Matrix{Float32}(undef, entries, cld(backend.nMarkers, width))
    w = MetalPackedWorkspace(backend, gpu, host, grams)

    GC.@preserve w begin
        seekstart(backend.io)
        for (block, first_marker) in enumerate(1:width:backend.nMarkers)
            count = min(width, backend.nMarkers - first_marker + 1)
            stage_tile!(w, first_marker, count)
            # MPSGraph can read past the row count in tall transposed products (#180).
            Metal.with(Metal.matmul_alg => :native, Metal.matmul_precision => :default) do
                mul!(gpu.gram, transpose(gpu.tile), gpu.tile)
            end
            Metal.synchronize()

            # Only later SNPs use a projection updated by the current draw.
            destination = (block - 1) * entries + 1
            for k in 1:(width-1)
                count_below = width - k
                first_below = (k - 1) * width + k + 1
                copyto!(grams, destination, host.gram, first_below, count_below)
                destination += count_below
            end
        end
    end
    return w
end

make_mt_workspace(backend, block_size, ntraits) = make_workspace(backend, block_size; ntraits)

function build_fast_block_grams!(grams, w)
    backend = w.backend
    padded_width = size(w.gpu.tile, 2)
    rows_per_slab = min(backend.nObs, FAST_GRAM_SLAB_ROWS)
    slab = Metal.MtlArray{Float32,2,Metal.PrivateStorage}(undef, rows_per_slab, padded_width)
    slab_groups = (cld(rows_per_slab, 256), padded_width)
    max_cross_product = 4f0 * backend.nObs
    destination = 1

    # Decode contiguous slabs to keep the native Float32 GEMM's column stride bounded.
    Metal.with(Metal.matmul_alg => :native, Metal.matmul_precision => :default) do
        GC.@preserve w slab begin
            seekstart(backend.io)
            @showprogress desc="Building packed Metal fast-block Gram matrices ..." for (block, first_marker) in enumerate(w.block_starts)
                count = marker_block_width(backend, w.block_starts, block)
                read_packed_tile!(w, first_marker, count)
                for first_row in 1:rows_per_slab:backend.nObs
                    Metal.@metal threads=(256,1) groups=slab_groups decode_gram_slab!(
                        slab, w.gpu.packed, w.gpu.means, UInt32(first_row-1), UInt32(backend.nObs),
                        UInt32(backend.stride_bytes), UInt32(count), backend.centered)
                    mul!(w.gpu.gram, transpose(slab), slab, 1f0, first_row == 1 ? 0f0 : 1f0)
                end
                Metal.synchronize()

                if count == padded_width
                    copyto!(grams, destination, w.host.gram, 1, count^2)
                else
                    for j in 1:count
                        copyto!(grams, destination + (j-1)*count,
                                w.host.gram, (j-1)*padded_width+1, count)
                    end
                end
                block_end = destination + count^2 - 1
                if !all(value -> abs(value) <= max_cross_product, view(grams, destination:block_end))
                    error("Invalid packed Metal Gram cross-products in block $block.")
                end
                for k in 1:count
                    observed = grams[destination + (k-1)*(count+1)]
                    expected = backend.xpRinvx[first_marker+k-1]
                    if !isapprox(observed, expected; rtol=1f-3, atol=0.05f0)
                        error("Packed Metal Gram diagonal disagrees with the packed marker norm in block $block, marker $(first_marker+k-1).")
                    end
                end
                destination += count^2
            end
        end
    end
    return nothing
end

function make_fast_block_workspace(backend::JWAS.Packed2BitBackend, block_starts, cache_path;
                                   ntraits=nothing)
    width, entries = fast_block_gram_shape(backend, block_starts)
    gpu, host = metal_buffers(backend, fast_block_tile_width(width); ntraits)
    grams = Vector{Float32}(undef, Int(entries))
    w = MetalPackedFastBlockWorkspace(backend, gpu, host, block_starts, grams)

    cache_status = load_or_build_fast_gram!(grams, backend, block_starts, cache_path) do gram_values
        build_fast_block_grams!(gram_values, w)
    end
    if cache_path !== nothing
        println("Packed Metal fast-block Gram cache $(cache_status) at $(cache_path).")
    end
    set_fast_block_diagonals!(w)
    return w
end

make_mt_fast_block_workspace(backend, block_starts, cache_path, ntraits) =
    make_fast_block_workspace(backend, block_starts, cache_path; ntraits)

function project_tile!(w, first_marker, count)
    stage_tile!(w, first_marker, count)
    mul!(w.gpu.projection, transpose(w.gpu.tile), w.gpu.residual)
    Metal.synchronize()
    return nothing
end

function bayesabc_projection_draw(α, β, δ, xpRinvx, π, vare, var_effects)
    pi = JWAS.bayesabc_pi_vector(π, length(α))
    log_pi = log.(pi)
    log_inclusion = log.(1 .- pi)
    inv_residual_variance = 1 / vare
    inv_marker_variances = 1 ./ var_effects
    log_marker_variances = log.(var_effects)
    return (j, projection) -> JWAS.bayesabc_draw_marker!(
        α, β, δ, j, projection, xpRinvx[j], inv_residual_variance,
        inv_marker_variances[j], log_marker_variances[j], var_effects[j], log_pi[j], log_inclusion[j])
end

function bayesr_projection_draw(α, δ, xpRinvx, state)
    return (j, projection) -> JWAS.bayesr_draw_marker!(state, α, δ, j, projection, xpRinvx[j])
end

function gaussian_projection_draw(α, xpRinvx, state)
    return (j, projection) -> JWAS.gaussian_draw_marker!(state, α, j, projection, xpRinvx[j])
end

function JWAS.packed_bayesc_sweep!(w::Union{MetalPackedWorkspace,MetalPackedFastBlockWorkspace},
                                  geno, ycorr, vare, var_effects)
    α = geno.α[1]
    draw! = bayesabc_projection_draw(α, geno.β[1], geno.δ[1], geno.mpRinvm, geno.π, vare, var_effects)
    return metal_packed_sweep!(w, ycorr, α, draw!, identity)
end

function JWAS.packed_bayesr_sweep!(w::Union{MetalPackedWorkspace,MetalPackedFastBlockWorkspace},
                                  geno, ycorr, vare, iter, burnin)
    α = geno.α[1]
    state = JWAS.bayesr_sweep_state(geno, vare)
    draw! = bayesr_projection_draw(α, geno.δ[1], geno.mpRinvm, state)
    repetitions = count -> JWAS.bayesr_block_nreps(iter, burnin, count)
    return metal_packed_sweep!(w, ycorr, α, draw!, repetitions)
end

function JWAS.packed_gaussian_sweep!(w::Union{MetalPackedWorkspace,MetalPackedFastBlockWorkspace},
                                    geno, ycorr, vare)
    α = geno.α[1]
    state = JWAS.gaussian_sweep_state(geno, vare)
    draw! = gaussian_projection_draw(α, geno.mpRinvm, state)
    return metal_packed_sweep!(w, ycorr, α, draw!, identity)
end

function metal_packed_sweep!(w::MetalPackedWorkspace, ycorr, α, draw!::Draw, repetitions) where {Draw}
    backend = w.backend
    width = size(w.gpu.tile, 2)

    GC.@preserve w begin
        copyto!(w.host.residual, ycorr)
        seekstart(backend.io)
        for (block, first_marker) in enumerate(1:width:backend.nMarkers)
            count = min(width, backend.nMarkers - first_marker + 1)
            project_tile!(w, first_marker, count)

            fill!(w.host.delta, 0f0)
            changed = false
            offset = 0
            for k in 1:count
                j = first_marker + k - 1
                change = draw!(j, w.host.projection[k])
                w.host.delta[k] = change
                if !iszero(change)
                    changed = true
                    if k < count
                        remaining = (k+1):count
                        entries = (offset+1):(offset + count-k)
                        BLAS.axpy!(change, view(w.grams, entries, block),
                                  view(w.host.projection, remaining))
                    end
                end
                offset += width - k
            end
            if changed
                mul!(w.gpu.residual, w.gpu.tile, w.gpu.delta, 1f0, 1f0)
            end
        end
        Metal.synchronize()
        copyto!(ycorr, w.host.residual)
    end
    return nothing
end

function metal_packed_sweep!(w::MetalPackedFastBlockWorkspace, ycorr, α,
                             draw!::Draw, repetitions::Repetitions) where {Draw,Repetitions}
    backend = w.backend
    gram_offset = 0

    GC.@preserve w begin
        copyto!(w.host.residual, ycorr)
        seekstart(backend.io)
        for (block, first_marker) in enumerate(w.block_starts)
            count = marker_block_width(backend, w.block_starts, block)
            project_tile!(w, first_marker, count)

            projection = view(w.host.projection, 1:count)
            fill!(w.host.delta, 0f0)
            copyto!(w.host.delta, 1, α, first_marker, count)

            # Use the matching dense method's number of ordered inner passes.
            for _ in 1:repetitions(count), k in 1:count
                j = first_marker + k - 1
                change = draw!(j, projection[k])
                if !iszero(change)
                    column_start = gram_offset + (k-1) * count + 1
                    column = view(w.grams, column_start:(column_start+count-1))
                    BLAS.axpy!(change, column, projection)
                end
            end

            changed = false
            @inbounds for k in 1:count
                w.host.delta[k] -= α[first_marker+k-1]
                changed |= !iszero(w.host.delta[k])
            end
            if changed
                mul!(w.gpu.residual, w.gpu.tile, w.gpu.delta, 1f0, 1f0)
            end
            gram_offset += count^2
        end
        Metal.synchronize()
        copyto!(ycorr, w.host.residual)
    end
    return nothing
end

function JWAS.packed_mt_bayesc_sweep!(w::Union{MetalPackedWorkspace,MetalPackedFastBlockWorkspace},
                                     geno, residuals, vare)
    state = JWAS.packed_mt_bayesc_state(geno, vare, eltype(first(residuals)))
    GC.@preserve w begin
        for (trait, residual) in enumerate(residuals)
            copyto!(view(w.host.residual, :, trait), residual)
        end
        seekstart(w.backend.io)
        metal_mt_blocks!(w, state)
        Metal.synchronize()
        for (trait, residual) in enumerate(residuals)
            gpu_residual = view(w.host.residual, :, trait)
            if eltype(residual) === Float32
                copyto!(residual, gpu_residual)
            else
                # Apply the GPU's change without rounding the host residual itself.
                @. residual += gpu_residual - Float32(residual)
            end
        end
    end
    return nothing
end

function metal_mt_blocks!(w::MetalPackedWorkspace, state)
    width = size(w.gpu.tile, 2)
    for (block, first_marker) in enumerate(1:width:w.backend.nMarkers)
        count = min(width, w.backend.nMarkers - first_marker + 1)
        project_tile!(w, first_marker, count)
        projection = view(w.host.projection, 1:count, :)
        fill!(w.host.delta, 0f0)
        changed = false
        offset = 0
        for k in 1:count
            changes = JWAS.packed_mt_bayesc_draw_marker!(state, projection, k, first_marker + k - 1)
            for trait in axes(projection, 2)
                change = changes[trait]
                w.host.delta[k, trait] = change
                if !iszero(change)
                    changed = true
                    if k < count
                        entries = (offset+1):(offset + count-k)
                        BLAS.axpy!(change, view(w.grams, entries, block),
                                  view(projection, (k+1):count, trait))
                    end
                end
            end
            offset += width - k
        end
        if changed
            mul!(w.gpu.residual, w.gpu.tile, w.gpu.delta, 1f0, 1f0)
        end
    end
    return nothing
end

function metal_mt_blocks!(w::MetalPackedFastBlockWorkspace, state)
    gram_offset = 0
    for (block, first_marker) in enumerate(w.block_starts)
        count = marker_block_width(w.backend, w.block_starts, block)
        project_tile!(w, first_marker, count)
        projection = view(w.host.projection, 1:count, :)
        fill!(w.host.delta, 0f0)
        changes = view(w.host.delta, 1:count, :)
        gram = reshape(view(w.grams, (gram_offset+1):(gram_offset+count^2)), count, count)
        JWAS.packed_mt_bayesc_block!(state, projection, changes, gram, first_marker, count)
        if !all(iszero, changes)
            mul!(w.gpu.residual, w.gpu.tile, w.gpu.delta, 1f0, 1f0)
        end
        gram_offset += count^2
    end
    return nothing
end

end
