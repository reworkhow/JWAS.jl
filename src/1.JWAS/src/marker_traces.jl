# Text estimates include a delimiter per value. Use wide arithmetic because a
# trace can contain many more values than fit in a single in-memory matrix.
const MARKER_TRACE_OPT_IN_BYTES = Int128(1) << 30

function marker_id_bytes(id)
    # Match the escaping used by writedlm with comma separators.
    quoted = any(c -> c in (',', '"', '\n', '\r'), id)
    return Int128(ncodeunits(id)) + 1 + (quoted ? 2 + count(==('"'), id) : 0)
end

function marker_trace_space(mme, draws, sem)
    info = mme.MCMCinfo
    bytes_per_value = info.double_precision ? 26 : 16
    header_bytes = row_bytes = parameter_row_bytes = Int128(0)
    for Mi in (mme.M == 0 ? () : mme.M)
        # BayesA is represented as BayesB with fixed pi. Its variance file
        # and single-trait annotated BayesC's pi file scale with marker count
        # even when the user disables the effect trace.
        if Mi.method == "BayesB"
            parameter_row_bytes += Int128(Mi.nMarkers) * Mi.ntraits^2 * 26
        elseif Mi.method == "BayesC" && Mi.ntraits == 1 && Mi.annotations !== false
            parameter_row_bytes += Int128(Mi.nMarkers) * 26 + 1
        end
        draws == 0 && continue
        ntraits = info.RRM === false ? Mi.ntraits : size(info.RRM, 2)
        if Mi.method == "GBLUP"
            # GBLUP_setup replaces marker IDs with 1:nObs after row alignment.
            nmarkers = length(mme.obsID)
            header = Int128(nmarkers) * (ndigits(nmarkers) + 1)
        else
            nmarkers = Mi.nMarkers
            header = sum(marker_id_bytes, Mi.markerID)
        end
        header_bytes += ntraits * header
        row_bytes += Int128(ntraits) * nmarkers * bytes_per_value
    end
    # SEM writes indirect and overall effects as Float64 with a wider delimiter.
    extra = sem ? 2 * (2 * header_bytes + draws * div(row_bytes, bytes_per_value) * 27) : Int128(0)
    return (; row_bytes, header_bytes, parameter_row_bytes, estimated_bytes=header_bytes + draws * row_bytes + extra)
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

function plan_marker_traces(mme, requested, frequency, ratio, sem)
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
    space = marker_trace_space(mme, draws, sem)
    estimated_bytes = space.estimated_bytes
    if requested === nothing && estimated_bytes >= MARKER_TRACE_OPT_IN_BYTES
        throw(ArgumentError(
            "Marker-effect traces would use an estimated $(format_bytes_human(estimated_bytes)) for $draws draws. " *
            "At 1 GiB or more, explicitly set output_marker_effect_samples=true to write them, " *
            "set it to false to keep only marker summaries, or increase marker_trace_frequency."))
    end
    parameter_frequency = info.output_samples_frequency
    parameter_bytes = div(passes, parameter_frequency) * space.parameter_row_bytes
    total = estimated_bytes + parameter_bytes
    total > 0 && check_marker_trace_space(total, ratio, abspath(info.output_folder, ".."))
    if parameter_bytes >= MARKER_TRACE_OPT_IN_BYTES
        @warn "Per-marker variance or pi samples alone may use $(format_bytes_human(parameter_bytes)). These files follow output_samples_frequency even when marker-effect traces are disabled."
    end
    return (; frequency, draws, ratio, space..., parameter_frequency, parameter_bytes)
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
            writedlm(outfile["marker_effects_" * Mi.name * "_" * name], Mi.α[trait]', ',')
        end
    end
    return nothing
end
