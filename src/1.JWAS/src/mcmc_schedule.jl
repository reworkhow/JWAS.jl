"""Resolve the number of sampler passes and posterior draws before creating output."""
function resolve_mcmc_schedule(mme, chain_length, burnin, output_samples_frequency,
                               fast_blocks, RRM; training_rows=nothing)
    chain_length > 0 || throw(ArgumentError("chain_length must be positive."))
    burnin >= 0 || throw(ArgumentError("burnin must be nonnegative."))
    output_samples_frequency > 0 || error("output_samples_frequency should be an integer > 0.")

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
    retained_draws = div(passes - burnin, output_samples_frequency)
    retained_draws > 0 ||
        throw(ArgumentError("The MCMC schedule must retain at least one saved draw. Set output_samples_frequency to at most $(passes - burnin) for this chain length and burnin."))
    return (; passes, retained_draws, fast_blocks)
end
