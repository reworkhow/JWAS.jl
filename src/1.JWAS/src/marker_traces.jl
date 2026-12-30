# Text estimates include a delimiter per value. Use wide arithmetic because a
# trace can contain many more values than fit in a single in-memory matrix.
const MARKER_TRACE_WARNING_BYTES = Int128(1) << 30

function marker_id_bytes(id)
    # Match the escaping used by writedlm with comma separators.
    quoted = any(c -> c in (',', '"', '\n', '\r'), id)
    return Int128(ncodeunits(id)) + 1 + (quoted ? 2 + count(==('"'), id) : 0)
end

# Use the same decision for disk preflight and actual output. Legacy models,
# including those without a probit configuration, keep their original pi file.
function bayesc_trace_options(Mi)
    if Mi.method == "BayesC" && Mi.ntraits == 1 && hasproperty(Mi, :annotations)
        ann = Mi.annotations
        if hasproperty(ann, :probit) && ann.probit isa BayesCProbit
            return (; coefficients=true, pi=!ann.probit.compact)
        end
    end
    return (; coefficients=false, pi=true)
end

function bayesc_trace_header(ann)
    labels = ["intercept"; ["slope$i" for i in 1:(length(ann.coefficients)-1)];
              "slope_variance"; "mean_inclusion"; "selected"]
    return join(labels, ',')
end

function marker_trace_space(mme, draws, sem; format=:text)
    info = mme.MCMCinfo
    binary = format === :binary
    bytes_per_value = binary ? (info.double_precision ? 8 : 4) : (info.double_precision ? 26 : 16)
    sem_extra = Int128(0)
    header_bytes = row_bytes = parameter_row_bytes = parameter_header_bytes = Int128(0)
    for Mi in (mme.M == 0 ? () : mme.M)
        # BayesA is represented as BayesB with fixed pi. Marker variances,
        # pi and annotation coefficients use the parameter output schedule
        # even when the user disables the effect trace.
        if Mi.method == "BayesB"
            parameter_row_bytes += Int128(Mi.nMarkers) * Mi.ntraits^2 * 26
        elseif Mi.method == "BayesC" && Mi.ntraits == 1 && hasproperty(Mi, :annotations) &&
               Mi.annotations !== false && !isnothing(Mi.annotations)
            opts = bayesc_trace_options(Mi)
            opts.pi && (parameter_row_bytes += Int128(Mi.nMarkers) * 26 + 1)
            if opts.coefficients
                parameter_header_bytes += ncodeunits(bayesc_trace_header(Mi.annotations)) + 1
                parameter_row_bytes += (Int128(length(Mi.annotations.coefficients)) + 3) * 26
            end
        end
        draws == 0 && continue
        ntraits = info.RRM === false ? Mi.ntraits : size(info.RRM, 2)
        if Mi.method == "GBLUP"
            # GBLUP_setup replaces marker IDs with 1:nObs after row alignment.
            nmarkers = length(mme.obsID)
            header = Int128(nmarkers) * (ndigits(nmarkers) + (binary ? 4 : 1))
        else
            nmarkers = Mi.nMarkers
            header = binary ? sum(_trace_string_bytes, Mi.markerID) : sum(marker_id_bytes, Mi.markerID)
        end
        # SEM writes indirect and overall effects as Float64 text with a wider delimiter.
        sem && (sem_extra += 2 * Int128(ntraits) * (2 * header + Int128(draws) * nmarkers * 27))
        if binary
            # The encoding is draw-dependent. A dense record is a safe upper bound.
            names = info.RRM === false ? Mi.trait_names : string.(1:ntraits)
            header += TRACE_HEADER_BYTES + _trace_string_bytes(Mi.name)
            header_bytes += sum(_trace_string_bytes, names)
            row_bytes += Int128(ntraits) * TRACE_RECORD_BYTES
        end
        header_bytes += Int128(ntraits) * header
        row_bytes += Int128(ntraits) * nmarkers * bytes_per_value
    end
    space = (; row_bytes, header_bytes, parameter_row_bytes,
             estimated_bytes=header_bytes + draws * row_bytes + sem_extra)
    # Preserve all v3.6 keys and positions when there is no coefficient stream.
    return iszero(parameter_header_bytes) ? space : (; space..., parameter_header_bytes)
end

function trace_available_bytes(path)
    if isdefined(Base.Filesystem, :diskstat)
        return Base.Filesystem.diskstat(path).available
    end
    return first(_df_available_bytes(path))
end

function check_marker_trace_space(required, ratio, path; available=trace_available_bytes(path))
    limit = floor(Int128, available * ratio)
    required <= limit || throw(ArgumentError(
        "Marker traces need an estimated $(format_bytes_human(required)) on '$path'. " *
        "The disk budget is $(format_bytes_human(limit)) (disk_guard_ratio=$ratio). " *
        "Use a larger disk or reduce output. marker_trace_frequency controls effects, " *
        "and output_samples_frequency controls per-marker variance and pi traces."))
    return nothing
end

function plan_marker_traces(mme, requested, frequency, ratio, sem; format=:text, disk_options...)
    format in (:text, :binary) || throw(ArgumentError("marker_trace_format must be :text or :binary."))
    info = mme.MCMCinfo
    frequency > 0 || throw(ArgumentError("marker_trace_frequency must be positive."))
    0 <= ratio <= 1 || throw(ArgumentError("disk_guard_ratio must be between 0 and 1."))
    if sem
        requested === false && error("output_marker_effect_samples=false is not supported with causal_structure because SEM post-processing requires marker-effect MCMC samples.")
        frequency == info.output_samples_frequency ||
            throw(ArgumentError("SEM requires marker_trace_frequency to equal output_samples_frequency for paired draws."))
    end
    enabled = requested !== false && mme.M != 0
    passes = info.chain_length - info.burnin
    draws = enabled ? div(passes, frequency) : 0
    enabled && draws == 0 && throw(ArgumentError("marker_trace_frequency leaves no marker-effect draws. Reduce it or set output_marker_effect_samples=false."))
    space = marker_trace_space(mme, draws, sem; format)
    estimated_bytes = space.estimated_bytes
    parameter_frequency = info.output_samples_frequency
    header = get(space, :parameter_header_bytes, 0)
    parameter_bytes = header + div(passes, parameter_frequency) * space.parameter_row_bytes
    total = estimated_bytes + parameter_bytes
    total > 0 && check_marker_trace_space(total, ratio, abspath(info.output_folder, ".."); disk_options...)
    if estimated_bytes >= MARKER_TRACE_WARNING_BYTES
        @warn "Marker-effect traces will use an estimated $(format_bytes_human(estimated_bytes)) for $draws draws. Continuing with the requested output schedule."
    end
    if parameter_bytes >= MARKER_TRACE_WARNING_BYTES
        streams = header > 0 ? "Variance, pi or annotation" : "Per-marker variance or pi"
        @warn "$streams samples alone may use $(format_bytes_human(parameter_bytes)). These files follow output_samples_frequency even when marker-effect traces are disabled."
    end
    return (; frequency, draws, ratio, format, buffer=UInt8[], space..., parameter_frequency, parameter_bytes)
end

# Check each stream on the first write after setup, then at least once every
# 64 draws or 64 MiB of estimated writes (every draw for larger rows).
function trace_check_due(pass, frequency, row_bytes)
    row_bytes > 0 && pass % frequency == 0 || return false
    interval = clamp(div(64 * 1024^2, row_bytes), 1, 64)
    return (div(pass, frequency) - 1) % interval == 0
end

function check_marker_trace_progress(plan, pass, path; kwargs...)
    if trace_check_due(pass, plan.frequency, plan.row_bytes) ||
       trace_check_due(pass, plan.parameter_frequency, plan.parameter_row_bytes)
        remaining = plan.estimated_bytes - plan.header_bytes + plan.parameter_bytes -
                    get(plan, :parameter_header_bytes, 0) -
                    div(pass - 1, plan.frequency) * plan.row_bytes -
                    div(pass - 1, plan.parameter_frequency) * plan.parameter_row_bytes
        check_marker_trace_space(remaining, plan.ratio, path; kwargs...)
    end
end

function output_marker_trace!(mme, outfile, iter)
    info = mme.MCMCinfo
    plan = info.marker_trace
    pass = iter - info.burnin
    pass > 0 && (plan.draws > 0 || plan.parameter_bytes > 0) || return
    check_marker_trace_progress(plan, pass, info.output_folder)
    plan.draws > 0 && pass % plan.frequency == 0 || return
    for Mi in mme.M
        names = info.RRM === false ? Mi.trait_names : string.(mme.lhsVec)
        for (trait, name) in enumerate(names)
            io = outfile["marker_effects_" * Mi.name * "_" * name]
            if plan.format === :binary
                _write_marker_draw(io, Mi.α[trait], iter, plan.buffer)
            else
                writedlm(io, Mi.α[trait]', ',')
            end
        end
    end
    return nothing
end
