# Ordinary sweeps stage consecutive SNPs, with no Gram storage or repeated draws.
mutable struct CPUPackedOrdinaryWorkspace
    backend::Packed2BitBackend
    packed::Vector{UInt8}
    tile::Matrix{Float32}
end

cpu_ordinary_width(backend) = min(32, backend.nMarkers)

function cpu_tile_bytes(backend, width)
    return Int128(width) * (backend.stride_bytes + Int128(backend.nObs) * sizeof(Float32))
end

cpu_ordinary_workspace_bytes(backend) = cpu_tile_bytes(backend, cpu_ordinary_width(backend))

function CPUPackedOrdinaryWorkspace(backend::Packed2BitBackend)
    width = cpu_ordinary_width(backend)
    return CPUPackedOrdinaryWorkspace(backend, Vector{UInt8}(undef, backend.stride_bytes * width),
                                     Matrix{Float32}(undef, backend.nObs, width))
end

function release_cpu_buffers!(w::CPUPackedOrdinaryWorkspace)
    # Decoder tasks may keep the workspace alive after a fit.
    w.packed = UInt8[]
    w.tile = Matrix{Float32}(undef, 0, 0)
    return nothing
end

# Both ordinary and fast-block workspaces use these packed and decoded buffers.
@inline function cpu_packed_call(bits, center, imputed)
    code = bits & 0x03
    return ifelse(code == 0x03, imputed, Float32(code) - center)
end

function decode_cpu_column!(w, first_marker, column)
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
        tile[row, column] = cpu_packed_call(bits, center, imputed)
        tile[row+1, column] = cpu_packed_call(bits >> 2, center, imputed)
        tile[row+2, column] = cpu_packed_call(bits >> 4, center, imputed)
        tile[row+3, column] = cpu_packed_call(bits >> 6, center, imputed)
    end
    if tail != 0
        @inbounds bits = packed[packed_offset+full_bytes+1]
        @inbounds for i in 1:tail
            tile[4*full_bytes+i, column] = cpu_packed_call(bits >> (2*(i-1)), center, imputed)
        end
    end
    return nothing
end

function decode_cpu_tile!(w, first_marker, count)
    backend = w.backend
    read!(backend.io, view(w.packed, 1:(count*backend.stride_bytes)))
    # Before Julia 1.10, launching tasks can advance the sampler's RNG.
    if VERSION >= v"1.10" && Threads.nthreads() > 1 && count > 1
        Threads.@threads for column in 1:count
            decode_cpu_column!(w, first_marker, column)
        end
    else
        for column in 1:count
            decode_cpu_column!(w, first_marker, column)
        end
    end
    return view(w.tile, :, 1:count)
end

# Reads are sequential within a sweep. Only decoding can run concurrently.
# The callback consumes a column view before the next tile reuses its storage.
function foreach_cpu_marker!(update!::F, w::CPUPackedOrdinaryWorkspace) where {F}
    seekstart(w.backend.io)
    width = size(w.tile, 2)
    for first_marker in 1:width:w.backend.nMarkers
        count = min(width, w.backend.nMarkers - first_marker + 1)
        tile = decode_cpu_tile!(w, first_marker, count)
        for column in 1:count
            update!(first_marker + column - 1, view(tile, :, column))
        end
    end
    return nothing
end
