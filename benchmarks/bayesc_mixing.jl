module BayesCMixing

using LinearAlgebra: dot
using Statistics: mean, std, var

"""
    diagnostics(draws[, seconds])

Estimate precision of the posterior mean of a scalar. Each column contains one
independent post-burn-in chain. Supply the total elapsed seconds of the serial
fits. Split each chain in half and discard the middle draw for odd lengths.

Use split R-hat and Geyer's initial monotone sequence on the original scale.
These diagnostics can miss differences in tails and do not prove convergence.
Cap ESS at the number of draws. A constant trace has undefined precision.
See https://mc-stan.org/docs/reference-manual/analysis.html for the estimators.
"""
function diagnostics(draws::AbstractMatrix)
    n = size(draws, 1) ÷ 2
    m = 2 * size(draws, 2)
    n >= 4 && m >= 4 || throw(ArgumentError("Need at least two chains of eight draws each"))
    all(x -> x isa Real && isfinite(x), draws) || throw(ArgumentError("Nonfinite draw"))

    halves = vcat(draws[1:n, :], draws[end-n+1:end, :])
    x = reshape(Float64.(halves), n, m)
    pooled_sd = std(x)
    # Shift by the first draw before centering so constant columns have exact zero variance.
    firsts = x[1:1, :]
    x .-= firsts
    offsets = mean(x; dims=1)
    x .-= offsets
    centers = firsts .+ offsets
    within = sum(abs2, x) / (m * (n - 1))
    if iszero(within)
        return (; ess=NaN, mcse=NaN, rhat=allequal(centers) ? NaN : Inf)
    end
    variance = (n - 1) / n * within + var(centers)

    # Average each chain's sample variance times its lag correlation. Using
    # cross-products directly also handles occasional constant split chains.
    function rho(lag)
        lag == 0 && return 1.0
        cross = 0.0
        for col in eachcol(x)
            cross += dot(view(col, 1:n-lag), view(col, 1+lag:n))
        end
        return 1 - (within - cross / (m * (n - 1))) / variance
    end
    previous = Inf
    tau = -1.0
    for lag in 0:2:n-2
        pair = rho(lag) + rho(lag + 1)
        pair > 0 || break
        previous = min(previous, pair)
        tau += 2 * previous
    end
    ess = n * m / max(1.0, tau)
    return (; ess, mcse=pooled_sd / sqrt(ess), rhat=sqrt(variance / within))
end

function diagnostics(draws::AbstractMatrix, seconds::Real)
    isfinite(seconds) && seconds > 0 || throw(ArgumentError("Invalid total elapsed seconds"))
    (; ess, mcse, rhat) = diagnostics(draws)
    return (; ess, mcse, ess_per_hour=3600 * ess / seconds, rhat)
end

end
