import SHA

const FAST_GRAM_MAGIC = "JWASGRM\0"
const FAST_GRAM_VERSION = UInt32(4)
const FAST_GRAM_CHECKSUM_BYTES = 32

fast_gram_file_identity(info) = (UInt64(info.device), UInt64(info.inode),
                                 UInt64(info.size), info.mtime, info.ctime)

function fast_gram_header(grams, backend, block_starts)
    source = stat(backend.io)
    identity = fast_gram_file_identity(source)
    if !isfile(source) || source.size != Int128(backend.stride_bytes) * backend.nMarkers ||
       identity != fast_gram_file_identity(stat(backend.data_path))
        throw(ArgumentError("Packed genotype file changed or no longer matches its open handle: $(backend.data_path)"))
    end

    # Layout and checksums refer to native-endian, contiguous Float32 Gram values.
    header = IOBuffer()
    write(header, FAST_GRAM_MAGIC, FAST_GRAM_VERSION, Base.ENDIAN_BOM,
          reinterpret(UInt32, 1f0), identity..., UInt64(backend.nObs),
          UInt64(backend.nMarkers), UInt64(backend.stride_bytes), UInt8(backend.centered),
          UInt64(length(grams)), UInt64(length(block_starts)))
    write(header, SHA.sha256(reinterpret(UInt8, backend.marker_means)))
    write(header, SHA.sha256(reinterpret(UInt8, backend.xpRinvx)))
    write(header, SHA.sha256(reinterpret(UInt8, block_starts)))
    return take!(header)
end

function read_fast_gram_cache!(grams, path, header)
    isfile(path) || throw(ArgumentError("Packed Gram cache is not a regular file: $path"))
    open(path, "r") do io
        expected_size = length(header) + FAST_GRAM_CHECKSUM_BYTES + sizeof(grams)
        if stat(io).size != expected_size
            throw(ArgumentError("Packed Gram cache has an invalid length for this fit or uses an older format. Choose a new cache path to rebuild it: $path"))
        end
        if read(io, length(header)) != header
            throw(ArgumentError("Packed Gram cache is incompatible with the genotype input or block layout: $path"))
        end
        checksum = read(io, FAST_GRAM_CHECKSUM_BYTES)
        try
            read!(io, grams)
        catch error
            error isa EOFError || rethrow()
            throw(ArgumentError("Packed Gram cache is truncated: $path"))
        end
        if !eof(io) || SHA.sha256(reinterpret(UInt8, grams)) != checksum
            throw(ArgumentError("Packed Gram cache failed its payload checksum validation: $path"))
        end
    end
    return nothing
end

function verify_fast_gram_source(header, grams, backend, block_starts)
    if fast_gram_header(grams, backend, block_starts) != header
        throw(ArgumentError("Packed genotype input or block layout changed while preparing the Gram cache."))
    end
    return nothing
end

function publish_fast_gram_cache(path, header, grams, backend, block_starts)
    return mktemp(dirname(path)) do temporary, io
        checksum = SHA.sha256(reinterpret(UInt8, grams))
        expected_size = length(header) + FAST_GRAM_CHECKSUM_BYTES + sizeof(grams)
        write(io, header, checksum, grams) == expected_size ||
            error("Incomplete write for packed Gram cache: $path")
        close(io)
        filesize(temporary) == expected_size || error("Incomplete write for packed Gram cache: $path")
        verify_fast_gram_source(header, grams, backend, block_starts)

        # The link publishes the complete file only if the destination is absent.
        try
            hardlink(temporary, path)
        catch error
            (error isa Base.IOError && error.code == Base.UV_EEXIST) || rethrow()
            return false
        end
        return true
    end
end

function load_or_build_fast_gram!(build!, grams::Vector{Float32}, backend::Packed2BitBackend,
                                  block_starts, cache_path)
    if cache_path === nothing
        build!(grams)
        return :built
    end

    path = abspath(cache_path)
    header = fast_gram_header(grams, backend, block_starts)
    if !(ispath(path) || islink(path))
        mkpath(dirname(path))
        build!(grams)
        if !(ispath(path) || islink(path)) && publish_fast_gram_cache(path, header, grams, backend, block_starts)
            return :built
        end
    end

    # If another writer won the race, validate and use its published data.
    read_fast_gram_cache!(grams, path, header)
    verify_fast_gram_source(header, grams, backend, block_starts)
    return :loaded
end

function marker_block_width(backend, block_starts, block)
    next_start = block < length(block_starts) ? block_starts[block+1] : backend.nMarkers + 1
    return next_start - block_starts[block]
end

function fast_block_gram_shape(backend, block_starts)
    max_width = 0
    entries = Int128(0)
    for block in eachindex(block_starts)
        width = marker_block_width(backend, block_starts, block)
        max_width = max(max_width, width)
        entries += Int128(width)^2
    end
    return max_width, entries
end

function checked_fast_block_norm(observed, backend, marker, block)
    expected = backend.xpRinvx[marker]
    # The converter, BLAS and Metal sum Float32 products in different orders.
    # Both operands are squared norms, including zero for constant columns.
    limit = 4f0 * backend.nObs
    if !(0f0 <= observed <= limit && 0f0 <= expected <= limit &&
         isapprox(observed, expected; rtol=1f-3, atol=0.05f0))
        throw(ArgumentError("Packed Gram diagonal disagrees with the packed marker norm in block $block, marker $marker."))
    end
    return expected
end

function set_fast_block_diagonals!(w)
    # The cache stores the raw decoded products. Validate them before using
    # the exact norm from the sampler's conditional for projection updates.
    offset = 0
    for (block, first_marker) in enumerate(w.block_starts)
        count = marker_block_width(w.backend, w.block_starts, block)
        for k in 1:count
            index = offset + (k-1)*count + k
            w.grams[index] = checked_fast_block_norm(w.grams[index], w.backend, first_marker+k-1, block)
        end
        offset += count^2
    end
    return nothing
end
