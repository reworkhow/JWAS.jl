"""Resolve the number of sampler passes and posterior draws before creating output."""
function resolve_mcmc_schedule(mme, chain_length, burnin, output_samples_frequency,
                               fast_blocks, RRM; training_rows=nothing)
    chain_length > 0 || throw(ArgumentError("chain_length must be positive."))
    burnin >= 0 || throw(ArgumentError("burnin must be nonnegative."))

    requested_blocks = fast_blocks
    passes = chain_length
    if fast_blocks !== false
        mme.M != 0 || throw(ArgumentError("fast_blocks requires a genotype term."))
        genotype = first(mme.M)
        block_size = nothing
        if fast_blocks isa AbstractVector{<:Integer}
            # Explicit starts already use outer passes as the chain length.
            fast_blocks = collect(Int, fast_blocks)
            validate_fast_block_starts(fast_blocks, genotype.nMarkers)
        elseif fast_blocks isa Real
            # Single-step imputation aligns genotypes to the training rows.
            nobs = isnothing(training_rows) ? genotype.nObs : training_rows
            width = fast_blocks === true ? isqrt(nobs) : fast_blocks
            isfinite(width) && width >= 1 || error("fast_blocks block size must be at least 1.")
            width < genotype.nMarkers || error("fast_blocks block size must create at least two block starts.")
            block_size = floor(Int, width)
            fast_blocks = collect(1:block_size:genotype.nMarkers)
            # The separate random regression sampler runs the full chain.
            RRM === false && (passes = div(chain_length, block_size))
        else
            error("fast_blocks must be false, true, a positive number, or a vector of block start positions.")
        end
        # All terms share the starts computed for the first panel. Check that
        # later panels neither lose a block nor silently enlarge the final one.
        if length(mme.M) > 1 && any(g -> g.method == "BayesR" && g.ntraits == 2, mme.M)
            for g in mme.M
                tail = g.nMarkers - last(fast_blocks) + 1
                if tail < 1 || (block_size !== nothing && tail > block_size)
                    throw(ArgumentError("Two-trait BayesR requires compatible block starts across genotype terms. Choose explicit starts valid for every panel."))
                end
            end
        end
    end

    blocked = fast_blocks !== false && RRM === false
    unit = blocked ? "outer passes" : "iterations"
    burnin < passes ||
        throw(ArgumentError("The MCMC schedule resolved to $passes $unit with burnin=$burnin. Increase chain_length or reduce burnin to save a draw."))
    # Fast blocks can save a draw only after a complete outer pass.
    if isnothing(output_samples_frequency)
        basis = blocked ? passes - burnin : chain_length
        output_samples_frequency = max(1, div(basis, 1000))
    end
    output_samples_frequency > 0 || error("output_samples_frequency should be an integer > 0.")
    retained_draws = div(passes - burnin, output_samples_frequency)
    retained_draws > 0 ||
        throw(ArgumentError("The MCMC schedule must retain at least one saved draw. Set output_samples_frequency to at most $(passes - burnin) for this chain length and burnin."))
    # Keep the original interpretation for display after the sampler receives
    # only the resolved starts and pass count. Never retain a second starts vector.
    block_summary = if blocked
        kind = requested_blocks === true ? :automatic :
               requested_blocks isa AbstractVector ? :explicit : :fixed
        (; kind, width=block_size, blocks=length(fast_blocks), chain_length,
           passes, burnin, output_samples_frequency, retained_draws)
    end
    return (; passes, retained_draws, output_samples_frequency, fast_blocks, block_summary)
end

function print_block_schedule(io::IO, report, independent)
    println(io, "Fast-block Gibbs sampling")
    if report.kind === :explicit
        @printf(io, "%-30s %20s\n", "Block boundaries", "User-defined starts")
    else
        @printf(io, "%-30s %20s\n", "Block size", "$(report.width) ($(report.kind))")
    end
    @printf(io, "%-30s %20d\n", "Number of blocks", report.blocks)
    @printf(io, "%-30s %20s\n", "Block schedule", independent ? "Independent (approximate)" : "Sequential")
    @printf(io, "%-30s %20d\n", "Requested chain length", report.chain_length)
    @printf(io, "%-30s %20d\n", "Actual MCMC passes", report.passes)
    @printf(io, "%-30s %20d\n", "Burn-in passes", report.burnin)
    @printf(io, "%-30s %20d\n", "Post-burn-in passes", report.passes - report.burnin)
    @printf(io, "%-30s %20d\n", "Output sampling frequency", report.output_samples_frequency)
    @printf(io, "%-30s %20d\n", "Saved posterior draws", report.retained_draws)
    if report.kind === :explicit
        println(io, "Explicit block starts use the requested chain length directly as the number of passes.")
    else
        println(io, "Actual MCMC passes = floor($(report.chain_length) / $(report.width)) = $(report.passes)")
    end
    println(io, "Burn-in and output sampling frequency count actual MCMC passes.\n")
    return nothing
end

function warn_short_block_schedule(report)
    if report !== nothing && report.retained_draws < 10
        draws = report.retained_draws
        noun = draws == 1 ? "draw" : "draws"
        advice = report.output_samples_frequency > 1 ?
            "Consider decreasing output_samples_frequency or increasing chain_length." :
            "Consider increasing chain_length."
        @warn "Only $draws posterior $noun will be retained. $advice"
    end
    return nothing
end
