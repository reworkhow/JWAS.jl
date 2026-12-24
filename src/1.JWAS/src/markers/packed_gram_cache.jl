import SHA

const FAST_GRAM_MAGIC = "JWASGRM\0"
const FAST_GRAM_VERSION = UInt32(4)
const FAST_GRAM_CHECKSUM_BYTES = 32

struct AutoGramCache
    disk_guard_ratio::Float64
    output_folder::String
    reserved_bytes::Int128
end

fast_gram_file_identity(info) = (UInt64(info.device), UInt64(info.inode),
                                 UInt64(info.size), info.mtime, info.ctime)

function write_fast_gram_identity(io, identity)
    write(io, FAST_GRAM_MAGIC, FAST_GRAM_VERSION, Base.ENDIAN_BOM,
          reinterpret(UInt32, 1f0), identity...)
end

function fast_gram_header(grams, backend, block_starts)
    source = stat(backend.io)
    identity = fast_gram_file_identity(source)
    if !isfile(source) || source.size != Int128(backend.stride_bytes) * backend.nMarkers ||
       identity != fast_gram_file_identity(stat(backend.data_path))
        throw(ArgumentError("Packed genotype file changed or no longer matches its open handle: $(backend.data_path)"))
    end

    # Layout and checksums refer to native-endian, contiguous Float32 Gram values.
    header = IOBuffer()
    write_fast_gram_identity(header, identity)
    write(header, UInt64(backend.nObs),
          UInt64(backend.nMarkers), UInt64(backend.stride_bytes), UInt8(backend.centered),
          UInt64(length(grams)), UInt64(length(block_starts)))
    write(header, SHA.sha256(reinterpret(UInt8, backend.marker_means)))
    write(header, SHA.sha256(reinterpret(UInt8, backend.xpRinvx)))
    write(header, SHA.sha256(reinterpret(UInt8, block_starts)))
    return take!(header)
end

auto_gram_name(header) = "blocks-" * bytes2hex(SHA.sha256(header)) * ".gram"

function auto_gram_directory(data_path)
    parent = dirname(data_path)
    # Current panels each own a generation directory. Legacy panels can
    # share a directory, so give each flat file its own cache directory.
    return basename(data_path) == "packed.jgb2" && occursin(".jwas-", basename(parent)) ?
           joinpath(parent, "gram") : data_path * ".gram.d"
end

function retire_auto_grams(data_path)
    directory = auto_gram_directory(data_path)
    (islink(directory) || !isdir(directory) || islink(data_path) || !isfile(data_path)) && return
    # Only remove files whose names match their headers and whose headers
    # identify this generation. Never recursively delete a cache directory.
    prefix = IOBuffer()
    write_fast_gram_identity(prefix, fast_gram_file_identity(stat(data_path)))
    identity = take!(prefix)
    # v4 appends nObs, nMarkers, stride, centered, both lengths and three digests.
    header_bytes = length(identity) + 5 * sizeof(UInt64) + sizeof(UInt8) + 3 * FAST_GRAM_CHECKSUM_BYTES
    for name in readdir(directory)
        occursin(r"^blocks-[0-9a-f]{64}\.gram$", name) || continue
        path = joinpath(directory, name)
        (islink(path) || !isfile(path)) && continue
        header = open(io -> read(io, header_bytes), path)
        length(header) == header_bytes && view(header, eachindex(identity)) == identity &&
            auto_gram_name(header) == name && rm(path; force=true)
    end
    isempty(readdir(directory)) && rm(directory; force=true)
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

function check_auto_gram_space(directory, bytes, cache::AutoGramCache)
    available = trace_available_bytes(directory)
    shared_disk = stat(directory).device == stat(cache.output_folder).device
    reserved = shared_disk ? cache.reserved_bytes : 0
    budget = floor(Int128, available * cache.disk_guard_ratio) - reserved
    bytes <= budget || throw(ArgumentError(
        "Insufficient disk space for $(format_bytes_human(bytes)) of Gram data " *
        "after reserving $(format_bytes_human(reserved)) for marker output."))
end

function gram_cache_fallback(err, path)
    # Only IO and cache-format failures are recoverable. Computation and
    # checks on the genotype source run outside these handlers.
    err isa Union{Base.IOError,SystemError,EOFError,ArgumentError,ErrorException,
                  Base.ProcessFailedException} || rethrow()
    @warn "Automatic Gram cache unavailable. Using in-memory Gram matrices for this fit." path exception=err
    return :memory
end

function gram_cache_exists(path, auto)
    auto && (islink(dirname(path)) || islink(path)) &&
        throw(ArgumentError("Automatic cache paths must not be symbolic links."))
    return ispath(path) || islink(path)
end

function load_or_build_fast_gram!(build!, grams::Vector{Float32}, backend::Packed2BitBackend,
                                  block_starts, cache)
    if cache === nothing
        build!(grams)
        set_fast_block_diagonals!(grams, backend, block_starts)
        return :built
    end

    header = fast_gram_header(grams, backend, block_starts)
    auto = cache isa AutoGramCache
    path = auto ? joinpath(auto_gram_directory(backend.data_path), auto_gram_name(header)) : abspath(cache)
    bytes = length(header) + FAST_GRAM_CHECKSUM_BYTES + sizeof(grams)
    auto && println("Automatic packed Gram cache ($(format_bytes_human(bytes))) at $path")
    status = try
        if gram_cache_exists(path, auto)
            :read
        else
            directory = dirname(path)
            auto && check_auto_gram_space(isdir(directory) ? directory : dirname(directory), bytes, cache)
            mkpath(directory)
            :write
        end
    catch err
        auto || rethrow()
        gram_cache_fallback(err, path)
    end

    if status === :write
        auto && println("Computing block cross-products for the new cache.")
        build!(grams)
        status = try
            # A competing writer may publish while we build. Only use the
            # winner's bytes after the same validation as any existing cache.
            if gram_cache_exists(path, auto)
                :read
            else
                auto && check_auto_gram_space(dirname(path), bytes, cache)
                publish_fast_gram_cache(path, header, grams, backend, block_starts) ? :built : :read
            end
        catch err
            auto || rethrow()
            gram_cache_fallback(err, path)
        end
    elseif status === :memory
        build!(grams)
    end
    if status === :read
        status = try
            auto && gram_cache_exists(path, auto) # Recheck links after a publication race.
            read_fast_gram_cache!(grams, path, header)
            set_fast_block_diagonals!(grams, backend, block_starts)
            :loaded
        catch err
            auto || rethrow()
            gram_cache_fallback(err, path)
        end
        # A failed read may have filled only part of the buffer. Rebuild
        # every entry, leaving the damaged file intact for inspection.
        status === :memory && build!(grams)
    end
    verify_fast_gram_source(header, grams, backend, block_starts)
    status === :loaded || set_fast_block_diagonals!(grams, backend, block_starts)
    auto && status !== :memory && println("Automatic packed Gram cache $status.")
    return status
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

function set_fast_block_diagonals!(grams, backend, block_starts)
    # The cache stores the raw decoded products. Validate them before using
    # the exact norm from the sampler's conditional for projection updates.
    offset = 0
    for (block, first_marker) in enumerate(block_starts)
        count = marker_block_width(backend, block_starts, block)
        for k in 1:count
            index = offset + (k-1)*count + k
            grams[index] = checked_fast_block_norm(grams[index], backend, first_marker+k-1, block)
        end
        offset += count^2
    end
    return nothing
end
