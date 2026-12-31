"""
    BayesCProbit(; sampler=:auto, intercept_mean=0.0, intercept_sd=1.0,
                   slope_sd=nothing, sweeps=1, compact=true)

Opt-in single-trait annotated BayesC model for `get_genotypes(...; annotation_sampler=...)`.
All kernels put a proper Normal prior on the intercept. With the defaults, the
inclusion probability at zero annotations is uniform before observing the data.
A numeric `slope_sd` fixes the common Normal slope SD. Otherwise sample the
shared slope variance under the inverse-gamma(1, 1) prior. `:slice` integrates out the liabilities and requires
binary annotations. `:mean` uses a slice step for the mean inclusion
probability and a Hamiltonian slope update at fixed mean inclusion, with
the same binary design and priors as `:slice`. `:liability` uses truncated normal augmentation. The default
`:auto` selects `:slice` unless `runMCMC` explicitly enables `better_mixing`. Each
outer pass performs `sweeps` conditional updates given the same marker states.
Save the coefficient trace directly. Use `compact=false` to also save the
per-marker probability trace. Without an explicit configuration, `better_mixing=true`
uses `BayesCProbit()` for that run. Ordinary calls retain the legacy model.
"""
struct BayesCProbit
    sampler::Symbol
    intercept_mean::Float64
    intercept_sd::Float64
    slope_sd::Union{Nothing,Float64}
    sweeps::Int
    compact::Bool
    function BayesCProbit(; sampler::Symbol=:auto, intercept_mean::Real=0.0,
                          intercept_sd::Real=1.0, slope_sd::Union{Nothing,Real}=nothing,
                          sweeps::Int=1, compact::Bool=true)
        sampler in (:auto, :slice, :mean, :liability) || throw(ArgumentError("Use :auto, :slice, :mean or :liability."))
        isfinite(Float64(intercept_mean)) || throw(ArgumentError("A finite intercept mean is required."))
        for s in (intercept_sd, slope_sd)
            isnothing(s) && continue
            v = abs2(Float64(s))
            s > 0 && isfinite(v) && isfinite(inv(v)) ||
                throw(ArgumentError("Prior standard deviations must be finite and positive."))
        end
        sweeps > 0 || throw(ArgumentError("sweeps must be positive."))
        new(sampler, intercept_mean, intercept_sd, slope_sd, sweeps, compact)
    end
end

# Each unique binary row has one fixed count and one changing
# inclusion count. The group index preserves the original marker order.
struct ProbitGroups
    group::Vector{Int}
    columns::Vector{Vector{Int}}
    total::Vector{Int}
    selected::Vector{Int}
    eta::Vector{Float64}
    exclusion::Vector{Float64}
    moves::Vector{Int}  # proposed and accepted joint slope updates
end

function _binary_features(X::HybridAnnotationDesign, i)
    B = X.binary
    isempty(B.rowptr) && return Int[]
    return Int[B.features[k] for k in B.rowptr[i]:B.rowptr[i+1]-1]
end
_binary_features(X::AbstractMatrix, i) = Int[j for j in 2:size(X,2) if isone(X[i,j])]

_binary_probit_design(X::HybridAnnotationDesign) = isempty(X.sparse_features) && isempty(X.dense_features)
_binary_probit_design(X::AbstractMatrix) =
    all(x -> iszero(x) || isone(x), X) && all(isone, view(X,:,1))

function ProbitGroups(X::AbstractMatrix)
    _binary_probit_design(X) || throw(ArgumentError("The grouped sampler requires binary annotations. Use sampler=:liability for other designs."))
    group = Vector{Int}(undef, size(X,1))
    columns = [Int[] for _ in axes(X,2)]
    profiles = Dict{Vector{Int},Int}()
    total = Int[]
    for i in axes(X,1)
        keys = _binary_features(X,i)
        g = get!(profiles, keys) do
            push!(total, 0)
            index = length(total)
            push!(columns[1], index)
            for j in keys
                push!(columns[j], index)
            end
            index
        end
        group[i] = g
        total[g] += 1
    end
    n = length(total)
    ProbitGroups(group, columns, total, zeros(Int,n), zeros(n), zeros(n), zeros(Int,2))
end
