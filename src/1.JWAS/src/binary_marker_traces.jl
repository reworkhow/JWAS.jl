using CRC32c: crc32c

export marker_trace_info, read_marker_effects, each_marker_draw, export_marker_effects

# Native endian, with a byte-order check. The fixed header includes the signature,
# body length, version, byte order, precision, dimensions, schedule and checksum.
const TRACE_MAGIC = "JWASMRK\0"
const TRACE_VERSION = UInt16(1)
const TRACE_HEADER_BYTES = 55
const TRACE_RECORD_BYTES = 20  # Int64 pass, UInt32 encoding, UInt32 count, CRC32c
const TRACE_DENSE = UInt32(0)
const TRACE_INDEX = UInt32(1)
const TRACE_BITMAP = UInt32(2)

_trace_check(ok, msg) = ok || throw(ArgumentError("Invalid JWAS marker trace. " * msg))
_trace_string_bytes(s) = 4 + ncodeunits(s)

function _trace_string(io, s)
    write(io, UInt32(ncodeunits(s)), s)
end

function _trace_string(io)
    n = read(io, UInt32)
    _trace_check(n <= bytesavailable(io), "Truncated identifier.")
    return String(read(io, n))
end

function _write_trace_header(io, ids, term, trait, ::Type{T}, draws, burnin, frequency) where T
    T in (Float32, Float64) || throw(ArgumentError("Unsupported marker precision $T."))
    0 < length(ids) <= typemax(UInt32) || throw(ArgumentError("Invalid marker count."))
    body = IOBuffer()
    write(body, TRACE_VERSION, Base.ENDIAN_BOM, UInt8(sizeof(T)), UInt32(length(ids)),
          Int64(draws), Int64(burnin), Int64(frequency))
    _trace_string(body, term)
    _trace_string(body, trait)
    for id in ids
        _trace_string(body, id)
    end
    data = take!(body)
    write(io, TRACE_MAGIC, Int64(length(data)), data, crc32c(data)) == length(data) + 20 ||
        error("Short write for marker trace header.")
    return nothing
end

function _trace_header(io)
    _trace_check(filesize(io) >= TRACE_HEADER_BYTES && read(io, 8) == codeunits(TRACE_MAGIC), "Missing or truncated header.")
    n = read(io, Int64)
    _trace_check(43 <= n <= filesize(io) - 20, "Invalid header length or byte order.")
    data = read(io, n)
    _trace_check(crc32c(data) == read(io, UInt32), "Header checksum mismatch.")
    body = IOBuffer(data)
    _trace_check(read(body, UInt16) == TRACE_VERSION, "Unsupported version.")
    _trace_check(read(body, UInt32) == Base.ENDIAN_BOM, "Incompatible byte order.")
    width = read(body, UInt8)
    _trace_check(width in (4, 8), "Unsupported numeric precision.")
    precision = width == 4 ? Float32 : Float64
    nmarkers = Int(read(body, UInt32))
    draws, burnin, frequency = read(body, Int64), read(body, Int64), read(body, Int64)
    _trace_check(draws > 0 && burnin >= 0 && frequency > 0 &&
        draws <= div(typemax(Int64) - burnin, frequency), "Invalid sampling schedule.")
    _trace_check(draws <= div(filesize(io) - position(io), TRACE_RECORD_BYTES), "Missing draws.")
    genotype, trait = _trace_string(body), _trace_string(body)
    _trace_check(0 < nmarkers <= div(bytesavailable(body), 4), "Invalid number of markers.")
    marker_ids = [_trace_string(body) for _ in 1:nmarkers]
    _trace_check(eof(body), "Unexpected marker metadata.")
    iterations = range(burnin + frequency; step=frequency, length=draws)
    return (; genotype, trait, nmarkers, marker_ids, draws, precision, burnin, frequency, iterations)
end

"""Read the marker IDs, term, trait, numeric precision and iteration schedule of a binary marker file."""
marker_trace_info(file::AbstractString) = open(_trace_header, file)

function _is_binary_trace(file)
    file isa AbstractString || return false
    open(file) do io
        read(io, 8) == codeunits(TRACE_MAGIC) && return true
        endswith(lowercase(file), ".jwas") && throw(ArgumentError("Missing JWAS binary marker signature in $file."))
        return false
    end
end

# Store negative zero as a value so decoding is bit-exact for both precisions.
_stored_effect(x) = !isequal(x, zero(x))

function _trace_encoding(m, k, width)
    indices = 4k
    bitmap = cld(m, 8)
    if m * width <= k * width + min(indices, bitmap)
        return TRACE_DENSE
    end
    return indices <= bitmap ? TRACE_INDEX : TRACE_BITMAP
end

function _write_marker_draw(io, x::AbstractVector{T}, pass, buffer) where T<:Union{Float32,Float64}
    m = length(x)
    k = count(_stored_effect, x)
    mode = _trace_encoding(m, k, sizeof(T))
    mode == TRACE_DENSE && (k = m)
    extra = mode == TRACE_DENSE ? 0 : mode == TRACE_INDEX ? 4k : cld(m, 8)
    resize!(buffer, 16 + extra + k * sizeof(T))
    reinterpret(Int64, view(buffer, 1:8))[1] = pass
    fields = reinterpret(UInt32, view(buffer, 9:16))
    fields[1], fields[2] = mode, k
    values = reinterpret(T, view(buffer, 17+extra:length(buffer)))
    if mode == TRACE_DENSE
        copyto!(values, x)
    else
        mask = view(buffer, 17:16+extra)
        mode == TRACE_BITMAP && fill!(mask, 0)
        indices = reinterpret(UInt32, view(buffer, 17:(mode == TRACE_INDEX ? 16+extra : 16)))
        offset = 0
        @inbounds for j in eachindex(x)
            _stored_effect(x[j]) || continue
            offset += 1
            if mode == TRACE_INDEX
                indices[offset] = j
            else
                mask[1 + ((j-1) >>> 3)] |= UInt8(1) << ((j-1) & 7)
            end
            values[offset] = x[j]
        end
    end
    write(io, buffer, crc32c(buffer)) == length(buffer) + 4 || error("Short write for marker draw $pass.")
    return mode
end

# One buffer for the encoded record. Iteration returns independent, owned vectors.
struct MarkerDraws{T,H}
    io::IOStream
    info::H
    buffer::Vector{UInt8}
end
Base.close(r::MarkerDraws) = close(r.io)
Base.length(r::MarkerDraws) = r.info.draws
Base.eltype(::Type{<:MarkerDraws{T}}) where T = Vector{T}

"""
    each_marker_draw(file)
    each_marker_draw(file) do draws
        for effects in draws
            # effects is a vector in marker order
        end
    end

Stream one binary marker draw at a time. The iterator closes at exhaustion.
Use the do-block form or call close if stopping early.
"""
function each_marker_draw(file::AbstractString)
    io = open(file)
    try
        info = _trace_header(io)
        return MarkerDraws{info.precision,typeof(info)}(io, info, UInt8[])
    catch
        close(io)
        rethrow()
    end
end

function each_marker_draw(f::Function, file::AbstractString)
    draws = each_marker_draw(file)
    try
        return f(draws)
    finally
        close(draws)
    end
end

function _read_marker_draw(r::MarkerDraws{T}, i) where T
    io, info, bytes = r.io, r.info, r.buffer
    m = info.nmarkers
    read!(io, resize!(bytes, 16))
    _trace_check(reinterpret(Int64, bytes)[1] == info.iterations[i], "Unexpected iteration at draw $i.")
    fields = reinterpret(UInt32, bytes)
    mode, k = fields[3], Int(fields[4])
    _trace_check(mode <= TRACE_BITMAP && k <= m && (mode != TRACE_DENSE || k == m),
                 "Bad encoding or count at draw $i.")
    extra = mode == TRACE_DENSE ? 0 : mode == TRACE_INDEX ? 4k : cld(m, 8)
    resize!(bytes, 16 + extra + k * sizeof(T))
    read!(io, view(bytes, 17:length(bytes)))
    _trace_check(crc32c(bytes) == read(io, UInt32), "Checksum mismatch at draw $i.")
    i == length(r) && _trace_check(eof(io), "Extra bytes after final draw.")
    values = reinterpret(T, view(bytes, 17+extra:length(bytes)))
    mode == TRACE_DENSE && return collect(values)
    x = zeros(T, m)
    if mode == TRACE_INDEX
        indices = reinterpret(UInt32, view(bytes, 17:16+extra))
        previous = 0
        for j in 1:k
            index = Int(indices[j])
            previous < index <= m || throw(ArgumentError("Invalid marker index at draw $i."))
            x[index] = values[j]
            previous = index
        end
    else
        offset = 0
        for byte in 1:extra
            bits = bytes[16 + byte]
            while !iszero(bits)
                j = 8*(byte-1) + trailing_zeros(bits) + 1
                offset += 1
                j <= m && offset <= k || throw(ArgumentError("Invalid bitmap at draw $i."))
                x[j] = values[offset]
                bits &= bits - 0x01
            end
        end
        _trace_check(offset == k, "Invalid bitmap at draw $i.")
    end
    return x
end

function Base.iterate(r::MarkerDraws, i=1)
    i > length(r) && return nothing
    try
        x = _read_marker_draw(r, i)
        i == length(r) && close(r)
        return x, i+1
    catch err
        close(r)
        err isa EOFError && throw(ArgumentError("Truncated JWAS marker trace at draw $i."))
        rethrow()
    end
end

function _trace_subset(selection, n, ids=nothing)
    selection isa Colon && return 1:n
    items = selection isa Union{Integer,AbstractString} ? (selection,) : selection
    if ids !== nothing && eltype(items) <: AbstractString
        lookup = Dict(id => i for (i,id) in enumerate(ids))
        length(lookup) == n || throw(ArgumentError("Ambiguous marker IDs. Use column indices."))
        return [lookup[id] for id in items]
    end
    idx = collect(Int, items)
    all(i -> 1 <= i <= n, idx) || throw(BoundsError(1:n, idx))
    return idx
end

"""
    read_marker_effects(file; draws=:, markers=:)

Return a draws-by-markers matrix in its stored precision. Use one-based draw
numbers and marker columns, or supply marker IDs as strings. For large files
use each_marker_draw to avoid holding all draws in memory.
"""
function read_marker_effects(file::AbstractString; draws=:, markers=:)
    each_marker_draw(file) do stream
        info = stream.info
        rows = _trace_subset(draws, info.draws)
        cols = _trace_subset(markers, info.nmarkers, info.marker_ids)
        result = Matrix{info.precision}(undef, length(rows), length(cols))
        isempty(rows) && return result
        order = sortperm(rows)
        next = 1
        for (i, x) in enumerate(stream)
            while next <= length(order) && rows[order[next]] == i
                result[order[next], :] .= view(x, cols)
                next += 1
            end
            next > length(order) && break
        end
        return result
    end
end

"""Stream a binary marker file to a new comma-delimited JWAS text trace."""
function export_marker_effects(file::AbstractString, destination::AbstractString)
    (ispath(destination) || islink(destination)) && throw(ArgumentError("Destination already exists."))
    each_marker_draw(file) do stream
        # A truncated or corrupt draw must not leave a plausible partial CSV.
        mktemp(dirname(abspath(destination))) do path, io
            writedlm(io, permutedims(stream.info.marker_ids), ',')
            for x in stream
                writedlm(io, x', ',')
            end
            close(io)
            mv(path, destination)
        end
    end
    return destination
end
