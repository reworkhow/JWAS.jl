module BayesCExact

using DataFrames, LinearAlgebra

"""
Enumerate two-trait BayesC for a tiny centered genotype matrix X. The model has
flat trait intercepts, independent latent marker vectors with covariance G,
joint inclusion probabilities Pi per marker, and residual covariance R.
State labels list the two trait indicators in the supplied marker order.
"""
function posterior(X, Y, G, R, Pi; marker_ids, traits)
    n, p = size(X)
    @assert 1 <= p <= 6  # up to 4^p configurations
    @assert size(Y) == (n, 2) && size(G) == size(R) == (2, 2)
    @assert length(marker_ids) == p && length(traits) == 2
    @assert allunique(marker_ids) && allunique(traits)
    @assert all(t -> any(!ismissing, Y[:, t]), 1:2)
    @assert all(s -> length(s) == 2 && all(x -> x in (0, 1), s), keys(Pi))
    @assert all(>=(0), values(Pi)) && sum(values(Pi)) ≈ 1

    # Stack traits within each individual. Select the observed covariance
    # before whitening, so missing phenotypes are integrated out exactly.
    y = vec(permutedims(Y))
    obs = findall(!ismissing, y)
    I2 = Matrix{Float64}(I, 2, 2)
    L = cholesky(kron(I(n), Float64.(R))[obs, obs]).L
    response = L \ Float64.(y[obs])
    design = L \ kron(hcat(ones(n), X), I2)[obs, :]

    # Retain both latent Gaussian effects per marker even when only one
    # trait is active. This keeps the prior normalizer constant across states.
    prior = zeros(2 + 2p, 2 + 2p)
    prior[3:end, 3:end] = kron(I(p), inv(cholesky(Float64.(G))))
    support = sort([s for s in keys(Pi) if Pi[s] > 0]; by=Tuple)
    count = length(support)^p
    labels, logmass = Vector{String}(undef, count), zeros(count)
    firsts, seconds, flags = (zeros(2 + 2p, count) for _ in 1:3)
    for (i, state) in enumerate(Iterators.product(ntuple(_ -> support, p)...))
        labels[i] = join((join(Int.(s)) for s in state), "|")
        mask = vcat(true, true, Bool[b for pair in state for b in pair])
        A = design .* mask'
        # Joint Gaussian integral over intercepts and all markers at once.
        Q = cholesky(Symmetric(A' * A + prior))
        h = A' * response
        m = Q \ h
        logmass[i] = sum(s -> log(Pi[s]), state) + (dot(h, m) - logdet(Q)) / 2
        firsts[:, i] = mask .* m
        seconds[:, i] = mask .* (diag(inv(Q)) .+ m.^2)
        flags[:, i] = mask
    end
    weights = exp.(logmass .- maximum(logmass))
    weights ./= sum(weights)
    μ, second, pip = firsts * weights, seconds * weights, flags * weights
    names = string.(collect(traits))
    markers = DataFrame(Trait=repeat(names, p),
                        Marker_ID=repeat(string.(collect(marker_ids)); inner=2),
                        mean=μ[3:end], second=second[3:end], pip=pip[3:end])
    intercepts = DataFrame(Trait=names, mean=μ[1:2], second=second[1:2])
    states = DataFrame(State=labels, probability=weights)
    return (; markers, intercepts, states)
end

end
