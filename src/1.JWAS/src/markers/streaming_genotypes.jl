import SHA

"""
    Packed2BitBackend

Streaming backend for marker-major 2-bit packed genotypes used by
`storage=:packed` in `get_genotypes`.
"""
mutable struct Packed2BitBackend
    prefix::String
    data_path::String
    io::IOStream
    nObs::Int
    nMarkers::Int
    nMarkersAll::Int
    stride_bytes::Int
    centered::Bool
    marker_means::Vector{Float32}
    xpRinvx::Vector{Float32}
    allele_freq::Vector{Float32}
    sum2pq::Float64
    obsID::Vector{String}
    markerID::Vector{String}
    selected_marker_indices::Vector{Int}
    has_raw_marker_mapping::Bool
    packed_buffer::Vector{UInt8}
end

function close_streaming_backend!(backend::Packed2BitBackend)
    if isopen(backend.io)
        close(backend.io)
    end
    return nothing
end

function Base.close(term::Genotypes)
    term.stream_backend === false || close_streaming_backend!(term.stream_backend)
    return nothing
end

function Base.close(model::MME)
    model.M == 0 || foreach(close, model.M)
    return nothing
end

# Share the validated metadata, but give each model a separate file position
# and decoding buffer. Never follow a replaced manifest to a different panel.
function independent_packed_reader(source::Packed2BitBackend)
    isopen(source.io) || throw(ArgumentError("Packed genotype input is closed. Reload it with get_genotypes."))
    io = try
        open(source.data_path, "r")
    catch err
        err isa SystemError && !isfile(source.data_path) || rethrow()
        throw(ArgumentError("Packed genotype file is no longer available. Reload it with get_genotypes."))
    end
    try
        info = stat(io)
        samefile(info, stat(source.io)) && info.size == Int128(source.nMarkers) * source.stride_bytes ||
            throw(ArgumentError("Packed genotype data changed. Reload it with get_genotypes."))
        reader = Packed2BitBackend(
            source.prefix, source.data_path, io, source.nObs, source.nMarkers, source.nMarkersAll,
            source.stride_bytes, source.centered, source.marker_means, source.xpRinvx,
            source.allele_freq, source.sum2pq, source.obsID, source.markerID,
            source.selected_marker_indices, source.has_raw_marker_mapping, similar(source.packed_buffer))
        return finalizer(close_streaming_backend!, reader)
    catch
        close(io)
        rethrow()
    end
end

function _write_f32_vector(path::AbstractString, values::AbstractVector{Float32})
    open(path, "w") do io
        write(io, values)
    end
    return nothing
end

function _write_i32_vector(path::AbstractString, values::AbstractVector{<:Integer})
    open(path, "w") do io
        write(io, Int32.(values))
    end
    return nothing
end

function _write_string_lines(path::AbstractString, values::Vector{String})
    open(path, "w") do io
        for value in values
            println(io, value)
        end
    end
    return nothing
end

function _write_streaming_manifest(path::AbstractString, entries::Vector{Pair{String,String}})
    open(path, "w") do io
        for (k, v) in entries
            println(io, k, "\t", v)
        end
    end
    return nothing
end

function _read_streaming_manifest(path::AbstractString)
    entries = Dict{String,String}()
    for line in eachline(path)
        parts = split(line, '\t', limit=2)
        if length(parts) == 2
            entries[parts[1]] = parts[2]
        end
    end
    return entries
end

function _resolve_streaming_prefix(path::AbstractString)
    if endswith(path, ".meta")
        return path[1:end-5]
    elseif endswith(path, ".jgb2")
        return path[1:end-5]
    else
        return path
    end
end

@inline function _parse_genotype_token(token::AbstractString, missing_value32::Float32, missing_value::Real)
    token_stripped = strip(token)
    if isempty(token_stripped)
        error("Empty genotype value is not supported in storage=:packed.")
    end

    first_byte = codeunit(token_stripped, 1)
    parsed = if ncodeunits(token_stripped) == 1 && 0x30 <= first_byte <= 0x32
        Float32(first_byte - 0x30)
    else
        tryparse(Float32, token_stripped)
    end
    if parsed === nothing
        error("Non-numeric genotype value '$token_stripped' is not supported in storage=:packed.")
    end
    value = parsed::Float32

    if value == missing_value32
        return (value, true)
    end
    if value == 0.0f0 || value == 1.0f0 || value == 2.0f0
        return (value, false)
    end
    error("Only 0/1/2 genotypes (and missing_value=$missing_value) are supported in storage=:packed.")
end

@inline function _pack_genotype!(packed_row, marker, value, is_missing)
    code = is_missing ? UInt8(3) : UInt8(value)
    byte_index = ((marker - 1) >>> 2) + 1
    shift = ((marker - 1) & 0x03) << 1
    packed_row[byte_index] |= code << shift
    return nothing
end

function _read_first_line(path::AbstractString)
    open(path, "r") do io
        if eof(io)
            error("Genotype data is empty.")
        end
        return readline(io)
    end
end

# Keep wide rows lazy, even when every genotype is quoted. Only fields with
# escaped quotes need a copy. The packed ID files store one ID per line.
struct _QuotedGenotypeFields{D}
    line::String
    separator::D
end

Base.IteratorSize(::Type{<:_QuotedGenotypeFields}) = Base.SizeUnknown()
Base.eltype(::Type{<:_QuotedGenotypeFields}) = SubString{String}

function _genotype_fields(line::String, separator; first_line=false)
    if first_line && startswith(line, '\ufeff')
        line = line[nextind(line, 1):end]
    end
    occursin('"', line) || return eachsplit(line, separator; keepempty=true)
    separator isa AbstractString && isempty(separator) && error("Empty genotype delimiter.")
    return _QuotedGenotypeFields(line, separator)
end

# CSV.jl allows padding outside quotes, unless the whitespace is the delimiter.
@inline function _skip_csv_padding(line, pos, sep)
    while pos <= ncodeunits(line) && line[pos] in (' ', '\t') && !startswith(SubString(line, pos), sep)
        pos += 1
    end
    return pos
end

# Inline the optional iterator result so it need not allocate a tuple per SNP.
@inline function Base.iterate(fields::_QuotedGenotypeFields, start=1)
    line, sep = fields.line, fields.separator
    stop = ncodeunits(line) + 1
    start > stop && return nothing
    opening = _skip_csv_padding(line, start, sep)
    if opening == stop || line[opening] != '"'
        delim = findnext(sep, line, start)
        pos = isnothing(delim) ? stop : first(delim)
        token = SubString(line, start, prevind(line, pos))
        return token, isnothing(delim) ? stop + 1 : nextind(line, last(delim))
    end

    # A doubled quote is literal. A closing quote must end the field.
    pos = opening + 1
    escaped = false
    while true
        closing = findnext('"', line, pos)
        isnothing(closing) && error("Unclosed quote in genotype CSV. Fields must fit on one line.")
        pos = closing + 1
        if pos < stop && line[pos] == '"'
            escaped = true
            pos += 1
            continue
        end
        token = SubString(line, opening + 1, prevind(line, closing))
        if escaped
            token = SubString(replace(token, "\"\"" => "\""))
        end
        pos = _skip_csv_padding(line, pos, sep)
        pos == stop && return token, stop + 1
        startswith(SubString(line, pos), sep) || error("Expected a delimiter after a closing quote in genotype CSV.")
        return token, pos + ncodeunits(sep)
    end
end

function _check_genotype_id(id)
    (occursin('\r', id) || occursin('\n', id)) && error("Genotype IDs cannot contain line breaks.")
    return id
end

function _header_marker_ids(file::AbstractString, separator, header::Bool)
    fields = _genotype_fields(_read_first_line(file), separator; first_line=true)
    marker_ids = String[]
    for (j, token) in enumerate(Iterators.drop(fields, 1))
        push!(marker_ids, header ? String(_check_genotype_id(token)) : string(j))
    end
    isempty(marker_ids) && error("Genotype file must contain an ID column and at least one marker column.")
    return marker_ids, length(marker_ids)
end

# Specialize the inner loop on the chosen field iterator once per row.
function _visit_genotype_calls(f, fields, row, nmarkers)
    first_field = iterate(fields)
    first_field === nothing && error("Encountered an empty genotype row.")
    id, state = first_field
    j = 0
    for token in Iterators.rest(fields, state)
        j += 1
        j <= nmarkers || error("Row $row has more marker columns than expected ($nmarkers).")
        f(j, token)
    end
    j == nmarkers || error("Row $row has $j marker columns but expected $nmarkers.")
    return id
end

function _df_available_bytes(path::AbstractString)
    parent = isdir(path) ? path : dirname(path)
    if isempty(parent)
        parent = "."
    end
    out = read(`df -kP $parent`, String)
    lines = split(chomp(out), '\n')
    if length(lines) < 2
        error("Unable to read free-space information for path '$parent'.")
    end
    fields = split(strip(lines[end]))
    if length(fields) < 4
        error("Unable to parse free-space information for path '$parent'.")
    end
    available_kb = parse(Int128, fields[4])
    filesystem = fields[1]
    return available_kb * Int128(1024), filesystem
end

function _check_streaming_disk_guard!(output_dir::AbstractString,
                                      temp_dir::AbstractString,
                                      required_output_bytes::Int128,
                                      required_temp_bytes::Int128,
                                      disk_guard_ratio::Float64)
    if !(0.0 <= disk_guard_ratio <= 1.0)
        error("disk_guard_ratio must be between 0.0 and 1.0.")
    end

    # Skip guard when ratio is exactly 1.0 and requirements are tiny, but keep deterministic behavior.
    avail_out, fs_out = _df_available_bytes(output_dir)
    avail_tmp, fs_tmp = _df_available_bytes(temp_dir)

    if fs_out == fs_tmp
        required_total = required_output_bytes + required_temp_bytes
        threshold = floor(Int128, avail_out * disk_guard_ratio)
        if required_total > threshold
            error("Insufficient disk for packed genotype conversion (same filesystem).\n" *
                  "required (output + temp): $(required_total) bytes\n" *
                  "available: $(avail_out) bytes\n" *
                  "threshold via disk_guard_ratio=$(disk_guard_ratio): $(threshold) bytes\n" *
                  "Try a larger filesystem via tmpdir, reduce data size, or lower disk_guard_ratio.")
        end
        return nothing
    end

    threshold_out = floor(Int128, avail_out * disk_guard_ratio)
    threshold_tmp = floor(Int128, avail_tmp * disk_guard_ratio)
    if required_output_bytes > threshold_out || required_temp_bytes > threshold_tmp
        error("Insufficient disk for packed genotype conversion (separate filesystems).\n" *
              "required output: $(required_output_bytes) bytes; available output: $(avail_out) bytes; threshold: $(threshold_out) bytes\n" *
              "required temp: $(required_temp_bytes) bytes; available temp: $(avail_tmp) bytes; threshold: $(threshold_tmp) bytes\n" *
              "Try a larger tmpdir/output path, reduce data size, or lower disk_guard_ratio.")
    end
    return nothing
end

# Match the Float32 calls emitted by decode_marker!, then square and sum in
# Float64. Subtracting two raw moments loses most of the variance near a constant.
@inline function _packed_marker_stats(n0, n1, n2, nobs, marker_id)
    observed = n0 + n1 + n2
    observed == 0 && error("Marker $marker_id has only missing values.")
    μ = Float32((n1 + 2 * n2) / observed)
    centered = n0 * abs2(Float64(μ)) +
               n1 * abs2(Float64(1f0 - μ)) +
               n2 * abs2(Float64(2f0 - μ))
    # Missing calls decode to the mean before centering and zero afterwards.
    raw = n1 + 4 * n2 + (nobs - observed) * abs2(Float64(μ))
    return μ, Float32(centered), Float32(raw)
end

function _scan_streaming_stats!(file::AbstractString,
                                separator,
                                header::Bool,
                                nmarkers::Int,
                                marker_ids::Vector{String},
                                missing_value::Real,
                                quality_control::Bool,
                                maf::Real,
                                center::Bool,
                                obsid_stage_path::AbstractString;
                                packed_io::Union{Nothing,IO}=nothing,
                                expected_nobs::Union{Nothing,Int}=nothing)
    missing_value32 = Float32(missing_value)
    maf32 = Float32(maf)

    counts = zeros(Int64, 3, nmarkers)
    keep = trues(nmarkers)
    marker_means = zeros(Float32, nmarkers)
    allele_freq = zeros(Float32, nmarkers)
    xp_all = zeros(Float32, nmarkers)
    packed_row = packed_io === nothing ? UInt8[] : zeros(UInt8, cld(nmarkers, 4))

    nobs = open(obsid_stage_path, "w") do obs_io
        open(file, "r") do io
            if header
                if eof(io)
                    error("Genotype data is empty.")
                end
                readline(io) # skip header line
            end

            rows_seen = 0
            for line in eachline(io)
                rows_seen += 1
                if expected_nobs !== nothing && rows_seen > expected_nobs
                    error("Number of rows increased after the disk preflight (expected $expected_nobs).")
                end
                if packed_io !== nothing
                    fill!(packed_row, 0x00)
                end
                fields = _genotype_fields(line, separator; first_line=!header && rows_seen == 1)
                obs_token = _visit_genotype_calls(fields, rows_seen, nmarkers) do j, token
                    value, is_missing = _parse_genotype_token(token, missing_value32, missing_value)
                    if !is_missing
                        counts[1 + Int(value), j] += 1
                    end
                    if packed_io !== nothing
                        _pack_genotype!(packed_row, j, value, is_missing)
                    end
                end
                println(obs_io, _check_genotype_id(obs_token))
                if packed_io !== nothing
                    write(packed_io, packed_row)
                end
            end
            return rows_seen
        end
    end

    if expected_nobs !== nothing && nobs != expected_nobs
        error("Number of rows changed after the disk preflight ($nobs vs expected $expected_nobs).")
    end
    if nobs == 0
        error("Genotype data is empty.")
    end

    @showprogress desc="preparing packed genotypes ..." for j in 1:nmarkers
        μ, ss_centered, ss_raw = _packed_marker_stats(
            counts[1, j], counts[2, j], counts[3, j], nobs, marker_ids[j])
        marker_means[j] = μ
        allele_freq[j] = μ / 2.0f0
        xp_all[j] = center ? ss_centered : ss_raw

        if quality_control
            maf_ok = (maf32 < allele_freq[j] < (1.0f0 - maf32))
            var_ok = (ss_centered != 0.0f0)
            keep[j] = maf_ok && var_ok
        end
    end

    selected = quality_control ? findall(keep) : collect(1:nmarkers)
    if isempty(selected)
        error("No markers remain after packed genotype quality control.")
    end

    marker_kept = marker_ids[selected]
    means_kept = marker_means[selected]
    afreq_kept = allele_freq[selected]
    xp_kept = xp_all[selected]
    sum2pq = Float64(sum(2.0f0 .* afreq_kept .* (1.0f0 .- afreq_kept)))

    return (
        nObs = nobs,
        nMarkersAll = nmarkers,
        selected = selected,
        markerID = marker_kept,
        means = means_kept,
        afreq = afreq_kept,
        xp = xp_kept,
        sum2pq = sum2pq
    )
end

function _write_row_major_spool!(file::AbstractString,
                                 separator,
                                 header::Bool,
                                 nmarkers_all::Int,
                                 selected_map::Vector{Int32},
                                 nmarkers_kept::Int,
                                 nobs::Int,
                                 missing_value::Real,
                                 rowmajor_path::AbstractString)
    missing_value32 = Float32(missing_value)
    row_stride = cld(nmarkers_kept, 4)
    packed_row = zeros(UInt8, row_stride)
    rows_seen = 0

    open(rowmajor_path, "w") do out_io
        open(file, "r") do io
            if header
                if eof(io)
                    error("Genotype data is empty.")
                end
                readline(io) # skip header line
            end

            prog = Progress(nobs; desc="writing packed genotypes ...")
            for line in eachline(io)
                rows_seen += 1
                next!(prog)
                fill!(packed_row, 0x00)

                fields = _genotype_fields(line, separator; first_line=!header && rows_seen == 1)
                _visit_genotype_calls(fields, rows_seen, nmarkers_all) do j, token
                    pos = selected_map[j]
                    if pos > 0
                        value, is_missing = _parse_genotype_token(token, missing_value32, missing_value)
                        _pack_genotype!(packed_row, pos, value, is_missing)
                    end
                end
                write(out_io, packed_row) == row_stride || error("Incomplete packed spool write.")
            end
            finish!(prog)
        end
    end

    if rows_seen != nobs
        error("Number of rows changed between conversion passes ($rows_seen vs expected $nobs).")
    end
    return row_stride
end

function _transpose_packed_marker_groups!(rowmajor_path::AbstractString,
                                          markermajor_path::AbstractString,
                                          nobs::Int,
                                          nmarkers::Int,
                                          group_markers::Int)
    row_stride = cld(nmarkers, 4)
    marker_stride = cld(nobs, 4)
    (0 < group_markers <= nmarkers && (group_markers == nmarkers || group_markers % 4 == 0)) ||
        throw(ArgumentError("Marker groups must start on a packed byte boundary."))
    group_row_stride = cld(group_markers, 4)
    input_tile_bytes = 1 << 20
    rows_per_tile = clamp(4 * fld(input_tile_bytes, 4 * group_row_stride), 4, 1024)
    raw_rows = Matrix{UInt8}(undef, group_row_stride, rows_per_tile)
    marker_group = Matrix{UInt8}(undef, marker_stride, group_markers)

    open(rowmajor_path, "r") do in_io
        open(markermajor_path, "w") do out_io
            @showprogress desc="transposing packed marker groups ..." for marker_start in 1:group_markers:nmarkers
                markers_this_group = min(group_markers, nmarkers - marker_start + 1)
                group_row_bytes = cld(markers_this_group, 4)
                row_byte_offset = (marker_start - 1) >>> 2

                for row_start in 1:rows_per_tile:nobs
                    rows_this_tile = min(rows_per_tile, nobs - row_start + 1)
                    if group_row_bytes == row_stride
                        read!(in_io, view(raw_rows, :, 1:rows_this_tile))
                    else
                        for local_row in 1:rows_this_tile
                            row_offset = Int64(row_start + local_row - 2) * row_stride
                            seek(in_io, row_offset + row_byte_offset)
                            read!(in_io, view(raw_rows, 1:group_row_bytes, local_row))
                        end
                    end

                    first_marker_byte = (row_start - 1) >>> 2
                    full_bytes, remaining_rows = divrem(rows_this_tile, 4)
                    @inbounds for marker in 1:markers_this_group
                        row_byte = ((marker - 1) >>> 2) + 1
                        shift = ((marker - 1) & 0x03) << 1
                        for packed_byte in 1:full_bytes
                            r = (packed_byte - 1) * 4 + 1
                            code1 = (raw_rows[row_byte, r] >> shift) & 0x03
                            code2 = (raw_rows[row_byte, r + 1] >> shift) & 0x03
                            code3 = (raw_rows[row_byte, r + 2] >> shift) & 0x03
                            code4 = (raw_rows[row_byte, r + 3] >> shift) & 0x03
                            marker_group[first_marker_byte + packed_byte, marker] =
                                code1 | (code2 << 2) | (code3 << 4) | (code4 << 6)
                        end
                        if remaining_rows > 0
                            tail = 0x00
                            for i in 1:remaining_rows
                                code = (raw_rows[row_byte, 4 * full_bytes + i] >> shift) & 0x03
                                tail |= code << (2 * (i - 1))
                            end
                            marker_group[first_marker_byte + full_bytes + 1, marker] = tail
                        end
                    end
                end

                write(out_io, view(marker_group, :, 1:markers_this_group)) == marker_stride * markers_this_group ||
                    error("Short write for packed markers starting at $marker_start.")
            end
        end
    end
    return nothing
end

function _transpose_row_major_to_marker_major!(rowmajor_path::AbstractString,
                                               markermajor_path::AbstractString,
                                               nobs::Int,
                                               nmarkers::Int)
    row_stride = cld(nmarkers, 4)
    marker_stride = cld(nobs, 4)
    total_bytes = Int64(nmarkers) * Int64(marker_stride)
    row_tile_target_bytes = 32 * 1024 * 1024
    marker_tile = 4096

    row_tile = max(4, Int(floor(row_tile_target_bytes / max(row_stride, 1))))
    row_tile = min(row_tile, 4096)
    row_tile -= row_tile % 4
    row_tile = max(row_tile, 4)

    # Read each group from byte-aligned row segments, then write contiguous markers.
    # Prefer the existing sequential spool read for narrow segments or few row tiles.
    group_bytes = 128 * (1 << 20)
    group_capacity = 4 * fld(min(fld(group_bytes, marker_stride), 1 << 20), 4)
    if group_capacity >= 4096 && row_tile < nobs
        n_groups = cld(nmarkers, group_capacity)
        # Balance the groups so a narrow final group does not require a full pass of tiny reads.
        group_markers = min(nmarkers, 4 * cld(cld(nmarkers, n_groups), 4))
        group_reads = Int128(nobs) * cld(nmarkers, group_markers)
        row_tile_writes = Int128(nmarkers) * cld(nobs, row_tile)
        if group_markers >= 4096 && 4 * group_reads <= row_tile_writes
            _transpose_packed_marker_groups!(rowmajor_path, markermajor_path, nobs, nmarkers, group_markers)
            return marker_stride
        end
    end

    max_row_tile_bytes = row_tile * row_stride
    max_row_tile_packed_bytes = cld(row_tile, 4)

    raw_rows = Vector{UInt8}(undef, max_row_tile_bytes)
    tile_packed = Matrix{UInt8}(undef, marker_tile, max_row_tile_packed_bytes)
    src_byte_idx = Vector{Int}(undef, marker_tile)
    src_shift = Vector{UInt8}(undef, marker_tile)

    open(markermajor_path, "w+") do out_io
        seek(out_io, total_bytes - 1)
        write(out_io, UInt8(0))
        flush(out_io)
        seekstart(out_io)
        open(rowmajor_path, "r") do in_io
            @showprogress desc="transposing packed genotypes ..." for row_start in 1:row_tile:nobs
                rows_this_tile = min(row_tile, nobs - row_start + 1)
                row_bytes_this_tile = rows_this_tile * row_stride
                read!(in_io, view(raw_rows, 1:row_bytes_this_tile))

                packed_row_bytes_this_tile = cld(rows_this_tile, 4)
                byte_start = ((row_start - 1) >>> 2) + 1

                for marker_start in 1:marker_tile:nmarkers
                    markers_this_tile = min(marker_tile, nmarkers - marker_start + 1)
                    fill!(view(tile_packed, 1:markers_this_tile, 1:packed_row_bytes_this_tile), 0x00)

                    @inbounds for mj in 1:markers_this_tile
                        g = marker_start + mj - 1
                        src_byte_idx[mj] = ((g - 1) >>> 2) + 1
                        src_shift[mj] = UInt8(((g - 1) & 0x03) << 1)
                    end

                    @inbounds for r in 1:rows_this_tile
                        row_offset = (r - 1) * row_stride
                        packed_byte = ((r - 1) >>> 2) + 1
                        packed_shift = UInt8(((r - 1) & 0x03) << 1)
                        for mj in 1:markers_this_tile
                            code = (raw_rows[row_offset + src_byte_idx[mj]] >> src_shift[mj]) & 0x03
                            tile_packed[mj, packed_byte] |= code << packed_shift
                        end
                    end

                    @inbounds for mj in 1:markers_this_tile
                        g = marker_start + mj - 1
                        dest_start = (g - 1) * marker_stride + byte_start
                        seek(out_io, dest_start - 1)
                        bytes = write(out_io, view(tile_packed, mj, 1:packed_row_bytes_this_tile))
                        bytes == packed_row_bytes_this_tile || error("Incomplete packed tile write.")
                    end
                end
            end
        end
    end
    return marker_stride
end

const _PACKED_FILES = (
    "data_path" => ".jgb2", "obs_path" => ".obsid.txt", "marker_path" => ".markerid.txt",
    "selected_path" => ".selected.i32", "mean_path" => ".mean.f32",
    "xp_path" => ".xpRinvx.f32", "afreq_path" => ".afreq.f32",
)

# A generation is private until its manifest is installed. The nonce is
# allocated by mktempdir, so concurrent converters never share writable files.
function _packed_manifest(prefix, nobs, nmarkers, nmarkers_all, center, sum2pq)
    return [
        "version" => "2",
        "generation" => basename(dirname(prefix)),
        "nObs" => string(nobs),
        "nMarkers" => string(nmarkers),
        "nMarkersAll" => string(nmarkers_all),
        "stride_bytes" => string(cld(nobs, 4)),
        "centered" => string(Int(center)),
        "sum2pq" => string(sum2pq)
    ]
end

function _packed_digest(io)
    bytes = clamp(stat(io).size, 1, 1024 * 1024)
    return bytes2hex(SHA.sha256(io, bytes))
end

function _packed_manifest_digest(entries)
    lines = sort!([k * "\t" * v * "\n" for (k, v) in entries if k != "manifest_sha256"])
    return bytes2hex(SHA.sha256(join(lines)))
end

function _seal_packed_generation!(prefix, entries)
    metadata = Dict(entries)
    nmarkers = parse(Int, metadata["nMarkers"])
    for (key, suffix) in _PACKED_FILES
        path = prefix * suffix
        if key == "obs_path" || key == "marker_path"
            expected_ids = key == "obs_path" ? parse(Int, metadata["nObs"]) : nmarkers
            count(!isempty, eachline(path)) == expected_ids ||
                error("Incorrect number of identifiers in $path")
        else
            stride = key == "data_path" ? parse(Int, metadata["stride_bytes"]) : 4
            filesize(path) == Int128(nmarkers) * stride || error("Incomplete packed file: $path")
        end
        push!(entries, key => path, key * "_sha256" => open(_packed_digest, path))
    end
    push!(entries, "manifest_sha256" => _packed_manifest_digest(entries))
    _write_streaming_manifest(prefix * ".meta", entries)
end

function _retire_packed_generation(prefix, old)
    # Only unlink files belonging to a generation we created for this prefix.
    # Never recursively delete a path supplied by an existing manifest.
    get(old, "version", "") == "2" && get(old, "owner_prefix", "") == prefix || return
    get(old, "manifest_sha256", "") == _packed_manifest_digest(old) || return
    generation = get(old, "generation", "")
    startswith(generation, basename(prefix) * ".jwas-") || return
    basename(generation) == generation || return
    directory = joinpath(dirname(prefix), generation)
    islink(directory) && return
    previous = joinpath(directory, "packed")
    isfile(previous * ".meta") && !islink(previous * ".meta") || return
    _read_streaming_manifest(previous * ".meta") == old || return
    for (key, suffix) in _PACKED_FILES
        get(old, key, "") == previous * suffix || return
    end
    retire_auto_grams(previous * ".jgb2")
    for (_, suffix) in _PACKED_FILES
        rm(previous * suffix; force=true)
    end
    rm(previous * ".meta"; force=true)
    isempty(readdir(directory)) && rm(directory; force=true)
end

function _replace_packed_manifest(src, dst)
    # Unlike mv(...; force=true), this cannot unlink the old manifest first
    # or fall back to copying through a partially written destination.
    err = ccall(:jl_fs_rename, Int32, (Cstring, Cstring), src, dst)
    err < 0 && Base.uv_error("Publishing packed manifest $dst", err)
    return nothing
end

function _publish_packed_generation!(build!, prefix; replace_manifest=_replace_packed_manifest)
    parent = dirname(prefix)
    mkpath(parent)
    directory = mktempdir(parent; prefix=basename(prefix) * ".jwas-", cleanup=false)
    staged = joinpath(directory, "packed")
    manifest = prefix * ".meta"
    committed = false
    try
        entries = build!(staged)
        push!(entries, "owner_prefix" => prefix)
        _seal_packed_generation!(staged, entries)
        pending = joinpath(directory, "publish.meta")
        cp(staged * ".meta", pending)
        _read_streaming_manifest(pending) == Dict(entries) || error("Incomplete packed manifest: $pending")
        # Serialize only the pointer swap and discovery of its predecessor.
        # Readers need no lock, and converters can stage generations in parallel.
        lockdir = manifest * ".lock"
        try
            mkdir(lockdir)
        catch err
            (err isa Base.IOError && err.code == Base.UV_EEXIST) || rethrow()
            error("Packed publication lock already exists at $lockdir. Retry after the other writer finishes. Remove a stale lock only after confirming that no writer is active.")
        end
        previous = nothing
        try
            previous = isfile(manifest) ? _read_streaming_manifest(manifest) : nothing
            try
                replace_manifest(pending, manifest)
            finally
                # A failed rename leaves its source intact. An interrupt just
                # after a successful rename must not remove the new generation.
                committed = !ispath(pending)
            end
        finally
            rm(lockdir)
        end
        if previous !== nothing
            try
                _retire_packed_generation(prefix, previous)
            catch err
                err isa InterruptException && rethrow()
                @warn "Could not remove the previous packed generation" prefix exception=err
            end
        end
    finally
        committed || rm(directory; recursive=true, force=true)
    end
    return nothing
end

function _count_genotype_rows(file::AbstractString, header::Bool)
    nobs = countlines(file) - Int(header)
    if nobs <= 0
        error("Genotype data is empty.")
    end
    return nobs
end

function _normalize_conversion_mode(conversion_mode)
    mode = conversion_mode isa Symbol ? conversion_mode : Symbol(conversion_mode)
    if mode in (:auto, :dense, :lowmem)
        return mode
    end
    error("conversion_mode must be one of :auto, :dense, :lowmem.")
end

function _choose_conversion_mode(requested_mode::Symbol,
                                 nobs::Int,
                                 nmarkers::Int,
                                 auto_dense_max_bytes::Int128)
    if requested_mode != :auto
        return requested_mode
    end
    dense_bytes = Int128(nobs) * Int128(nmarkers) * Int128(sizeof(Float32))
    return dense_bytes <= auto_dense_max_bytes ? :dense : :lowmem
end

function _prepare_streaming_genotypes_dense!(file::AbstractString,
                                             prefix_abs::AbstractString;
                                             separator,
                                             header::Bool,
                                             missing_value::Real,
                                             quality_control::Bool,
                                             MAF::Real,
                                             center::Bool,
                                             disk_guard_ratio::Float64,
                                             marker_ids_all::Vector{String},
                                             nmarkers_all::Int)
    output_dir = dirname(prefix_abs)
    ncol = nmarkers_all + 1
    etv = Array{DataType}(undef, ncol)
    fill!(etv, Float32)
    etv[1] = String
    data = CSV.read(file, DataFrame, types=etv, delim=separator, header=false, skipto=(header ? 2 : 1))

    obsID = map(id -> _check_genotype_id(string(id)), data[!, 1])
    X = map(Float32, Matrix(data[!, 2:end]))
    nObs, nMarkersAll = size(X)
    if nObs == 0 || nMarkersAll == 0
        error("Genotype data is empty.")
    end
    if nMarkersAll != nmarkers_all
        error("Genotype marker count changed while reading file.")
    end

    missing_value32 = Float32(missing_value)
    maf32 = Float32(MAF)
    keep = trues(nMarkersAll)
    marker_means = Vector{Float32}(undef, nMarkersAll)
    allele_freq = Vector{Float32}(undef, nMarkersAll)
    xpRinvx_all = Vector{Float32}(undef, nMarkersAll)
    missing_masks = Vector{BitVector}(undef, nMarkersAll)

    @showprogress desc="preparing packed genotypes (dense) ..." for j in 1:nMarkersAll
        col = view(X, :, j)
        miss = BitVector(undef, nObs)
        n0 = n1 = n2 = 0

        @inbounds for i in 1:nObs
            v = col[i]
            is_missing = (v == missing_value32)
            miss[i] = is_missing
            is_missing && continue
            if v == 0f0
                n0 += 1
            elseif v == 1f0
                n1 += 1
            elseif v == 2f0
                n2 += 1
            else
                error("Only 0/1/2 genotypes (and missing_value=$missing_value) are supported in storage=:packed.")
            end
        end

        μ, ss_centered, ss_raw = _packed_marker_stats(n0, n1, n2, nObs, marker_ids_all[j])
        marker_means[j] = μ
        allele_freq[j] = μ / 2.0f0
        missing_masks[j] = miss

        xpRinvx_all[j] = center ? ss_centered : ss_raw

        if quality_control
            maf_ok = (maf32 < allele_freq[j] < (1.0f0 - maf32))
            var_ok = (ss_centered != 0.0f0)
            keep[j] = maf_ok && var_ok
        end
    end

    selected = quality_control ? findall(keep) : collect(1:nMarkersAll)
    if isempty(selected)
        error("No markers remain after packed genotype quality control.")
    end

    markerID = marker_ids_all[selected]
    means_kept = marker_means[selected]
    afreq_kept = allele_freq[selected]
    xp_kept = xpRinvx_all[selected]
    nMarkers = length(selected)
    stride_bytes = cld(nObs, 4)
    sum2pq = Float64(sum(2.0f0 .* afreq_kept .* (1.0f0 .- afreq_kept)))

    if quality_control
        printstyled("$(nMarkersAll - nMarkers) loci which are fixed or have minor allele frequency < $MAF are removed.\n", bold=true)
    end

    marker_text_bytes = sum(ncodeunits(id) + 1 for id in markerID)
    obs_text_bytes = sum(ncodeunits(id) + 1 for id in obsID)
    sidecar_bytes = Int128(marker_text_bytes + obs_text_bytes + 8192) + Int128(16) * Int128(nMarkers)
    required_output_bytes = Int128(nMarkers) * Int128(stride_bytes) + sidecar_bytes
    _check_streaming_disk_guard!(output_dir, output_dir, required_output_bytes, Int128(0), disk_guard_ratio)

    packed_row = zeros(UInt8, stride_bytes)
    open(prefix_abs * ".jgb2", "w") do io
        @showprogress desc="writing packed genotypes (dense) ..." for idx in 1:nMarkers
            j = selected[idx]
            miss = missing_masks[j]
            col = view(X, :, j)
            fill!(packed_row, 0x00)

            @inbounds for i in 1:nObs
                code = miss[i] ? UInt8(3) : UInt8(round(Int, col[i]))
                byte_idx = ((i - 1) >>> 2) + 1
                shift = ((i - 1) & 0x03) << 1
                packed_row[byte_idx] |= code << shift
            end
            write(io, packed_row) == stride_bytes || error("Incomplete packed marker write.")
        end
    end

    _write_string_lines(prefix_abs * ".obsid.txt", obsID)
    _write_string_lines(prefix_abs * ".markerid.txt", markerID)
    _write_i32_vector(prefix_abs * ".selected.i32", selected)
    _write_f32_vector(prefix_abs * ".mean.f32", means_kept)
    _write_f32_vector(prefix_abs * ".xpRinvx.f32", xp_kept)
    _write_f32_vector(prefix_abs * ".afreq.f32", afreq_kept)
    return _packed_manifest(prefix_abs, nObs, nMarkers, nMarkersAll, center, sum2pq)
end

function _prepare_streaming_genotypes_lowmem!(file::AbstractString,
                                              prefix_abs::AbstractString;
                                              separator,
                                              header::Bool,
                                              missing_value::Real,
                                              quality_control::Bool,
                                              MAF::Real,
                                              center::Bool,
                                              tmpdir,
                                              cleanup_temp::Bool,
                                              disk_guard_ratio::Float64,
                                              marker_ids_all::Vector{String},
                                              nmarkers_all::Int,
                                              nobs_hint::Int=0)
    output_dir = dirname(prefix_abs)
    temp_root = tmpdir === nothing ? dirname(output_dir) : abspath(string(tmpdir))
    mkpath(temp_root)
    stage_dir = mktempdir(temp_root)
    stage_obs_path = joinpath(stage_dir, "obsid.stage.txt")
    stage_rowmajor_path = joinpath(stage_dir, "rowmajor.stage.jgb2")

    try
        if quality_control
            stats = _scan_streaming_stats!(file, separator, header, nmarkers_all, marker_ids_all,
                                           missing_value, true, MAF, center, stage_obs_path)
        else
            # Every marker is retained, so stats and packed rows can be written together.
            expected_nobs = nobs_hint > 0 ? nobs_hint : _count_genotype_rows(file, header)
            output_payload_bytes = Int128(nmarkers_all) * cld(expected_nobs, 4)
            spool_bytes = Int128(expected_nobs) * cld(nmarkers_all, 4)
            marker_text_bytes = sum(id -> ncodeunits(id) + 1, marker_ids_all)
            sidecar_bytes = Int128(marker_text_bytes) + 16 * Int128(nmarkers_all) + 8192
            _check_streaming_disk_guard!(output_dir, stage_dir,
                                         output_payload_bytes + sidecar_bytes, spool_bytes,
                                         disk_guard_ratio)
            stats = open(stage_rowmajor_path, "w") do packed_io
                _scan_streaming_stats!(file, separator, header, nmarkers_all, marker_ids_all,
                                       missing_value, false, MAF, center, stage_obs_path;
                                       packed_io, expected_nobs)
            end
        end
        nObs = stats.nObs
        selected = stats.selected
        markerID = stats.markerID
        means_kept = stats.means
        afreq_kept = stats.afreq
        xp_kept = stats.xp
        sum2pq = stats.sum2pq
        nMarkers = length(selected)
        stride_bytes = cld(nObs, 4)

        if quality_control
            printstyled("$(nmarkers_all - nMarkers) loci which are fixed or have minor allele frequency < $MAF are removed.\n", bold=true)
        end

        marker_text_bytes = sum(ncodeunits(id) + 1 for id in markerID)
        obs_text_bytes = filesize(stage_obs_path)
        sidecar_bytes = Int128(marker_text_bytes + obs_text_bytes + 8192) + Int128(16) * Int128(nMarkers)
        required_output_bytes = Int128(nMarkers) * Int128(stride_bytes) + sidecar_bytes
        required_temp_bytes = quality_control ? Int128(nObs) * cld(nMarkers, 4) : Int128(0)
        _check_streaming_disk_guard!(output_dir, stage_dir, required_output_bytes, required_temp_bytes, disk_guard_ratio)

        if quality_control
            selected_map = zeros(Int32, nmarkers_all)
            @inbounds for (k, j) in enumerate(selected)
                selected_map[j] = Int32(k)
            end
            _write_row_major_spool!(file, separator, header, nmarkers_all, selected_map, nMarkers, nObs,
                                    missing_value, stage_rowmajor_path)
        end

        # Both paths feed the same staged marker-major generation.
        _transpose_row_major_to_marker_major!(stage_rowmajor_path, prefix_abs * ".jgb2", nObs, nMarkers)

        cp(stage_obs_path, prefix_abs * ".obsid.txt")
        _write_string_lines(prefix_abs * ".markerid.txt", markerID)
        _write_i32_vector(prefix_abs * ".selected.i32", selected)
        _write_f32_vector(prefix_abs * ".mean.f32", means_kept)
        _write_f32_vector(prefix_abs * ".xpRinvx.f32", xp_kept)
        _write_f32_vector(prefix_abs * ".afreq.f32", afreq_kept)
        return _packed_manifest(prefix_abs, nObs, nMarkers, nmarkers_all, center, sum2pq)
    finally
        if cleanup_temp
            if isdir(stage_dir)
                rm(stage_dir; recursive=true, force=true)
            end
        end
    end
end

"""
    prepare_packed_genotypes(file::AbstractString;
                             output_prefix=nothing,
                             separator=',',
                             header=true,
                             missing_value=9.0,
                             quality_control=true,
                             MAF=0.01,
                             center=true,
                             conversion_mode=:lowmem,
                             auto_dense_max_bytes=2^30,
                             tmpdir=nothing,
                             cleanup_temp=true,
                             disk_guard_ratio=0.9)

Pack a text file of 0/1/2 genotypes and missing calls into a reusable two-bit file.
The first column contains individual IDs. Use the same prefix in later analyses.

```julia
prepare_packed_genotypes("genotypes.csv"; output_prefix="cattle")
geno = get_genotypes("cattle"; method="BayesC", storage=:packed)
```

The function returns the absolute prefix for use in scripts. With no
`output_prefix`, JWAS replaces the input extension with `_stream` for
compatibility. The name `prepare_streaming_genotypes` remains an alias.
All conversion modes produce the same file-backed format.

CSV fields may use double quotes. Double a literal quote inside a quoted ID.
Each record must fit on one line, including the individual and marker IDs.
The returned prefix and its `.meta` manifest identify the current generation.
Keep the manifest and its sibling generation directory together. Repacking a
prefix requires room for both generations until the new manifest is published.

Conversion backend selection:
- `conversion_mode=:lowmem` uses out-of-core staged conversion (disk-backed).
- `conversion_mode=:dense` uses in-memory conversion.
- `conversion_mode=:auto` chooses between the two based on `auto_dense_max_bytes`.

Low-memory conversion options:
- `tmpdir`: optional location for temporary conversion files.
- `cleanup_temp`: remove temporary files after successful conversion.
- `disk_guard_ratio`: fail fast when estimated required bytes exceed
  `disk_guard_ratio * available_bytes`.
"""
function prepare_packed_genotypes(file::AbstractString;
                                  output_prefix=nothing,
                                  separator=',',
                                  header=true,
                                  missing_value=9.0,
                                  quality_control=true,
                                  MAF=0.01,
                                  center=true,
                                  conversion_mode=:lowmem,
                                  auto_dense_max_bytes=2^30,
                                  tmpdir=nothing,
                                  cleanup_temp=true,
                                  disk_guard_ratio=0.9)
    output_prefix = output_prefix === nothing ? splitext(file)[1] * "_stream" : string(output_prefix)
    prefix_abs = abspath(output_prefix)

    marker_ids_all, nmarkers_all = _header_marker_ids(file, separator, header)
    if auto_dense_max_bytes < 0
        error("auto_dense_max_bytes must be non-negative.")
    end
    requested_mode = _normalize_conversion_mode(conversion_mode)
    nobs_for_decision = requested_mode == :auto ? _count_genotype_rows(file, header) : 0
    selected_mode = _choose_conversion_mode(requested_mode, nobs_for_decision, nmarkers_all, Int128(auto_dense_max_bytes))

    if requested_mode == :auto
        dense_bytes_est = Int128(nobs_for_decision) * Int128(nmarkers_all) * Int128(sizeof(Float32))
        printstyled("Auto conversion mode selected :$selected_mode (estimated dense bytes=$dense_bytes_est, auto_dense_max_bytes=$(Int128(auto_dense_max_bytes))).\n",
                    bold=false, color=:light_black)
    end

    options = (; separator, header, missing_value, quality_control, MAF, center,
               disk_guard_ratio, marker_ids_all, nmarkers_all)
    _publish_packed_generation!(prefix_abs) do staged
        if selected_mode == :dense
            _prepare_streaming_genotypes_dense!(file, staged; options...)
        else
            _prepare_streaming_genotypes_lowmem!(file, staged; options..., tmpdir, cleanup_temp,
                                                   nobs_hint=nobs_for_decision)
        end
    end

    printstyled("Packed genotype files created with prefix $(prefix_abs).\n", bold=false, color=:green)
    return prefix_abs
end

# One function and help entry for both spellings.
const prepare_streaming_genotypes = prepare_packed_genotypes

function _validate_packed_manifest(meta)
    version = get(meta, "version", "1")
    if version == "1"
        if haskey(meta, "generation") || any(endswith(k, "_sha256") for k in keys(meta))
            error("Inconsistent packed manifest version. Please rebuild the backend.")
        end
        return
    end
    version == "2" || error("Unsupported packed manifest version: $version")
    get(meta, "manifest_sha256", "") == _packed_manifest_digest(meta) ||
        error("Packed manifest checksum mismatch. Please rebuild the backend.")
    directory = dirname(meta["data_path"])
    owner = meta["owner_prefix"]
    dirname(directory) == dirname(owner) && basename(directory) == meta["generation"] &&
        startswith(meta["generation"], basename(owner) * ".jwas-") ||
        error("Packed generation mismatch.")
    for (key, suffix) in _PACKED_FILES
        get(meta, key, "") == joinpath(directory, "packed" * suffix) ||
            error("Inconsistent packed generation for $key. Please rebuild the backend.")
    end
end

# Hash the handle used for decoding. Reopening by name after validation
# would allow a replacement to slip in between the two operations.
function _open_packed_file(meta, key, expected_bytes=nothing)
    path = meta[key]
    io = open(path, "r")
    try
        if expected_bytes !== nothing && stat(io).size != expected_bytes
            error("Packed genotype file size does not match metadata for $path")
        end
        if get(meta, "version", "1") == "2"
            _packed_digest(io) == get(meta, key * "_sha256", "") ||
                error("Packed genotype input checksum mismatch for $path. Please rebuild the backend.")
            seekstart(io)
        end
        return io
    catch
        close(io)
        rethrow()
    end
end

function _read_packed_vector(meta, key, T, n)
    io = _open_packed_file(meta, key, Int128(n) * sizeof(T))
    try
        return read!(io, Vector{T}(undef, n))
    finally
        close(io)
    end
end

function _read_packed_ids(meta, key)
    io = _open_packed_file(meta, key)
    try
        return filter!(!isempty, readlines(io))
    finally
        close(io)
    end
end

"""
    load_streaming_backend(path::AbstractString)

Load a packed genotype backend from a prefix (or `.jgb2` / `.meta` path).
Version 2 verifies the payload and sidecars with a bounded-memory SHA-256 scan.
"""
function load_streaming_backend(path::AbstractString)
    prefix = _resolve_streaming_prefix(abspath(path))
    meta_path = prefix * ".meta"
    isfile(meta_path) || error("Packed genotype manifest not found at $meta_path. Pass the output prefix from prepare_packed_genotypes.")
    meta = _read_streaming_manifest(meta_path)
    try
        return _load_streaming_generation(prefix, meta)
    catch err
        err isa InterruptException && rethrow()
        # A writer may have retired this generation before all files were
        # opened. Retry only on publication, never on unchanged corrupt input.
        latest = _read_streaming_manifest(meta_path)
        latest == meta && rethrow()
        return _load_streaming_generation(prefix, latest)
    end
end

function _load_streaming_generation(prefix, meta)
    _validate_packed_manifest(meta)
    nObs = parse(Int, meta["nObs"])
    nMarkers = parse(Int, meta["nMarkers"])
    stride_bytes = parse(Int, meta["stride_bytes"])
    centered = parse(Int, meta["centered"]) == 1
    sum2pq = parse(Float64, meta["sum2pq"])

    data_path = meta["data_path"]
    obs_path = meta["obs_path"]
    marker_path = meta["marker_path"]
    selected_path = get(meta, "selected_path", "")
    has_nMarkersAll = haskey(meta, "nMarkersAll")
    has_selected_path = !isempty(selected_path)
    if has_nMarkersAll != has_selected_path
        error("Packed genotype metadata is inconsistent. Rebuild the files with prepare_packed_genotypes.")
    end
    if has_selected_path && !isfile(selected_path)
        error("Packed selected-marker metadata is missing. Rebuild the files with prepare_packed_genotypes.")
    end
    has_raw_marker_mapping = has_nMarkersAll && has_selected_path
    nMarkersAll = has_nMarkersAll ? parse(Int, meta["nMarkersAll"]) : nMarkers

    nObs > 0 && 0 < nMarkers <= nMarkersAll && stride_bytes == cld(nObs, 4) ||
        error("Invalid packed genotype dimensions. Please rebuild the backend.")
    marker_means = _read_packed_vector(meta, "mean_path", Float32, nMarkers)
    xpRinvx = _read_packed_vector(meta, "xp_path", Float32, nMarkers)
    allele_freq = _read_packed_vector(meta, "afreq_path", Float32, nMarkers)
    obsID = _read_packed_ids(meta, "obs_path")
    markerID = _read_packed_ids(meta, "marker_path")
    selected_marker_indices = if has_raw_marker_mapping
        Int.(_read_packed_vector(meta, "selected_path", Int32, nMarkers))
    else
        collect(1:nMarkers)
    end

    if length(obsID) != nObs
        error("Number of IDs in $obs_path does not match nObs in manifest.")
    end
    if length(markerID) != nMarkers
        error("Number of markers in $marker_path does not match nMarkers in manifest.")
    end
    if length(selected_marker_indices) != nMarkers
        error("Number of selected raw-marker indices does not match nMarkers in manifest.")
    end
    if any(j -> j < 1 || j > nMarkersAll, selected_marker_indices)
        error("Selected raw-marker indices are out of bounds for the recorded raw marker count.")
    end

    io = _open_packed_file(meta, "data_path", Int128(nMarkers) * stride_bytes)
    backend = Packed2BitBackend(
        prefix,
        data_path,
        io,
        nObs,
        nMarkers,
        nMarkersAll,
        stride_bytes,
        centered,
        marker_means,
        xpRinvx,
        allele_freq,
        sum2pq,
        obsID,
        markerID,
        selected_marker_indices,
        has_raw_marker_mapping,
        zeros(UInt8, stride_bytes)
    )

    finalizer(backend) do b
        close_streaming_backend!(b)
    end

    return backend
end

"""
    decode_marker!(dest, backend, marker_index)

Decode one marker into `dest` with centering and missing-value mean-imputation.
"""
function decode_marker!(dest::AbstractVector, backend::Packed2BitBackend, marker_index::Integer)
    if marker_index < 1 || marker_index > backend.nMarkers
        error("marker_index out of bounds.")
    end
    if length(dest) != backend.nObs
        error("Destination vector length must equal nObs.")
    end

    offset = (marker_index - 1) * backend.stride_bytes
    seek(backend.io, offset)
    read!(backend.io, backend.packed_buffer)

    μ = backend.marker_means[marker_index]
    centered = backend.centered

    @inbounds for i in 1:backend.nObs
        byte_idx = ((i - 1) >>> 2) + 1
        shift = ((i - 1) & 0x03) << 1
        code = (backend.packed_buffer[byte_idx] >> shift) & 0x03
        v = code == 0x03 ? μ : Float32(code)
        dest[i] = centered ? (v - μ) : v
    end

    return dest
end

"""
    streaming_mul_alpha!(out, backend, α)

Compute `out = X*α` from a streaming backend without materializing dense `X`.
"""
function streaming_mul_alpha!(out::AbstractVector, backend::Packed2BitBackend, α::AbstractVector)
    if length(out) != backend.nObs
        error("Output vector length must equal nObs.")
    end
    if length(α) != backend.nMarkers
        error("length(α) must equal nMarkers.")
    end

    fill!(out, zero(eltype(out)))
    marker_buffer = Vector{eltype(out)}(undef, backend.nObs)
    for j in 1:backend.nMarkers
        αj = α[j]
        if αj != zero(αj)
            decode_marker!(marker_buffer, backend, j)
            BLAS.axpy!(αj, marker_buffer, out)
        end
    end
    return out
end
