"""
Helpers for marker-annotation setup.

Annotation handling in JWAS intentionally has two phases:

1. `get_genotypes` validates and stores the raw annotation design information and
   the user-supplied starting `Pi` without assuming how many traits the genotype
   term will affect.
2. `build_model` finalizes any annotation state that depends on the model, such
   as the number of traits and the joint inclusion states used by multi-trait
   BayesC.

This keeps the user-facing API consistent across single-trait and multi-trait
annotated methods: the same annotation matrix and starting `Pi` always go into
`get_genotypes`, while only model-dependent internal state is deferred.
"""

const DEFAULT_MARKER_INCLUSION = 0.05
const DEFAULT_TRAIT_SHARING = 0.75
bayesr_default_pi() = Float64[1 - DEFAULT_MARKER_INCLUSION, 0.03, 0.015, 0.005]

const ANNOTATED_BAYESC_MT_STATES = ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0))

# Multi-trait BayesR keeps the single-trait BayesR class convention
# internally: class 1 means zero effect, while classes 2, 3, and 4 are
# the nonzero BayesR magnitude classes.
# This is the BayesR analogue of BayesC's 0/1 inclusion indicator:
# BayesC 0 maps to BayesR class 1, and BayesC 1 maps to BayesR
# classes 2, 3, or 4 depending on the nonzero effect magnitude.
# Therefore (1, 1) is 00, (2:4, 1) is trait-1-only,
# (1, 2:4) is trait-2-only, and (2:4, 2:4) is shared.
const ANNOTATED_BAYESR_MT_STATES = let
    states = Vector{Tuple{Int,Int}}()
    push!(states, (1, 1))
    for k in 2:4
        push!(states, (k, 1))
    end
    for k in 2:4
        push!(states, (1, k))
    end
    for k in 2:4, l in 2:4
        push!(states, (k, l))
    end
    Tuple(states)
end

# With probability inclusion/sharing, draw independent Bernoulli(sharing)
# indicators. Otherwise all traits are off. Every pair then has the same
# marginal inclusion and conditional sharing, even in a larger joint model.
function default_bayesc_joint_pi(ntraits)
    sharing = DEFAULT_TRAIT_SHARING
    weight = DEFAULT_MARKER_INCLUSION / sharing
    pi = Dict{Vector{Float64},Float64}()
    for mask in 0:(2^ntraits - 1)
        state = digits(mask; base=2, pad=ntraits)
        k = count_ones(mask)
        mass = weight * sharing^k * (1 - sharing)^(ntraits - k)
        pi[Float64.(state)] = iszero(mask) ? 1 - weight + mass : mass
    end
    return pi
end

# Resolve omitted probabilities only when the number of traits is known.
function initial_marker_pi(method, ntraits, pi)
    if method == "BayesR" && (pi === nothing || pi == 0.0)
        return ntraits == 2 ? annotated_bayesr_mt_default_row() : bayesr_default_pi()
    elseif method == "BayesC" && pi === nothing
        return ntraits == 1 ? 1 - DEFAULT_MARKER_INCLUSION : default_bayesc_joint_pi(ntraits)
    end
    return pi === nothing ? 0.0 : deepcopy(pi)
end

function annotated_bayesc_mt_default_row()
    return annotated_bayesc_mt_row_from_dict(default_bayesc_joint_pi(2))
end

function pattern_branch_probabilities(row)
    _, p10, p01, p11 = row
    single = p10 + p01
    active = single + p11
    # The final split is unused if both singleton probabilities are zero.
    return (active, p11 / active, iszero(single) ? 0.5 : p10 / single)
end

function bayesr_mt_default_branches()
    patterns = pattern_branch_probabilities(annotated_bayesc_mt_default_row())
    _, larger, large = bayesr_annotation_probabilities(bayesr_default_pi())
    return (patterns..., larger, large, larger, large)
end

function bayesr_mt_start_branches(row)
    # The first three splits use the 00, 10, 01, 11 inclusion patterns.
    # Each magnitude regression pools over all classes of the other trait.
    patterns = zeros(4)
    trait1, trait2 = zeros(4), zeros(4)
    for ((a, b), p) in zip(ANNOTATED_BAYESR_MT_STATES, row)
        patterns[1 + (a > 1) + 2 * (b > 1)] += p
        trait1[a] += p
        trait2[b] += p
    end

    defaults = bayesr_mt_default_branches()
    # Only undefined conditional probabilities use their default split.
    all(iszero, view(patterns, 2:4)) && return (0.0, defaults[2:end]...)
    function magnitude_splits(mass)
        larger = mass[3] + mass[4]
        active = mass[2] + larger
        return (iszero(active) ? defaults[4] : larger / active,
                iszero(larger) ? defaults[5] : mass[4] / larger)
    end
    return (pattern_branch_probabilities(patterns)..., magnitude_splits(trait1)...,
            magnitude_splits(trait2)...)
end

function probit_intercepts(branches)
    return quantile.(Normal(), clamp.(branches, eps(Float64), 1 - eps(Float64)))
end

# Rebuild just one row, including the sampler's clipping of endpoint probabilities.
function initial_probit_row(branches, nclasses, rebuild!)
    row = Matrix{Float64}(undef, 1, nclasses)
    rebuild!(row, reshape(collect(probit_intercepts(branches)), 1, :))
    return vec(row)
end

annotated_bayesr_mt_default_row() = initial_probit_row(
    bayesr_mt_default_branches(), length(ANNOTATED_BAYESR_MT_STATES), rebuild_bayesr_mt_probabilities!)

function nested_marker_annotations(design, branches, row; shuffle_annotations)
    nmarkers, nfeatures = size(design)
    coeffs = zeros(Float64, nfeatures, length(branches))
    coeffs[1, :] .= probit_intercepts(branches)
    ann = MarkerAnnotations(design; shuffle_annotations, nsteps=length(branches),
                            nclasses=length(row), coefficients=coeffs,
                            snp_pi=repeat(reshape(row, 1, :), nmarkers, 1))
    ann.mu .= view(coeffs, 1:1, :)
    return ann
end

"""
    finalize_marker_annotation_setup!(genotypei)

Finalize any annotation state that depends on the model rather than the raw
genotype input.

`get_genotypes` handles annotation validation and stores the raw design
information. This finalizer is called from `build_model` after `genotypei.ntraits`
is known. At that point JWAS can choose the method- and trait-specific
annotation structure:

- single-trait BayesC uses one binary inclusion step
- multi-trait BayesC uses a 3-step tree over 00, 10, 01, and 11 states
- multi-trait BayesR uses a 7-step tree over active patterns and BayesR
  magnitude classes

Single-trait BayesR also needs its own copy of the ordered four-class state.
"""
function finalize_marker_annotation_setup!(genotypei::Genotypes)
    if genotypei.annotations === false
        return nothing
    end

    if genotypei.method == "BayesC"
        if !isnothing(_probit_config(genotypei.annotations)) && genotypei.ntraits != 1
            throw(ArgumentError("BayesCProbit supports single-trait models only."))
        end
        if genotypei.ntraits == 1
            initialize_bayesc_single_trait_annotations!(genotypei)
        elseif genotypei.ntraits > 1
            initialize_bayesc_mt_annotations!(genotypei)
        end
    elseif genotypei.method == "BayesR"
        if genotypei.ntraits == 1
            genotypei.π = initial_marker_pi("BayesR", 1, genotypei.annotation_start_pi)
            length(genotypei.π) == 4 || throw(ArgumentError(
                "Single-trait annotated BayesR requires a length 4 Pi. Use the 16-state Pi with two traits."))
            genotypei.annotations = bayesr_single_trait_annotations(
                genotypei.annotations.design_matrix, genotypei.π;
                shuffle_annotations=genotypei.annotations.shuffle_annotations)
        else
            initialize_bayesr_mt_annotations!(genotypei)
        end
    end
    return nothing
end

function initialize_bayesc_single_trait_annotations!(genotypei::Genotypes)
    if genotypei.annotations === false || genotypei.method != "BayesC" || genotypei.ntraits != 1
        return nothing
    end

    raw_pi = genotypei.annotation_start_pi
    raw_pi isa AbstractDict && error("Annotated BayesC genotypes initialized with a joint Pi dictionary cannot be rebuilt for a single-trait model. Use a fresh get_genotypes call with scalar/vector Pi for single-trait analysis.")

    start_pi = if raw_pi isa AbstractVector
        length(raw_pi) == genotypei.nMarkers || error("Annotated BayesC starting Pi vector length $(length(raw_pi)) must match the number of markers ($(genotypei.nMarkers)).")
        collect(Float64, raw_pi)
    else
        fill(Float64(raw_pi), genotypei.nMarkers)
    end

    design_matrix = genotypei.annotations.design_matrix
    genotypei.annotations = MarkerAnnotations(design_matrix; shuffle_annotations=genotypei.annotations.shuffle_annotations,
                                                probit=_probit_config(genotypei.annotations))
    initialize_bayesc_single_trait_annotation_coefficients!(genotypei.annotations, start_pi)
    genotypei.π = start_pi
    return nothing
end

function initialize_bayesc_mt_annotations!(genotypei::Genotypes)
    if genotypei.annotations === false || genotypei.method != "BayesC" || genotypei.ntraits == 1
        return nothing
    end
    genotypei.ntraits == 2 || error("Annotated multi-trait BayesC currently supports exactly 2 traits.")

    raw_pi = genotypei.annotation_start_pi
    start_row = if genotypei.pi_omitted
        annotated_bayesc_mt_default_row()
    elseif raw_pi isa AbstractDict
        annotated_bayesc_mt_row_from_dict(raw_pi)
    elseif raw_pi == 0.0 || (raw_pi isa AbstractVector{<:Real} &&
                              length(raw_pi) == genotypei.nMarkers && all(iszero, raw_pi))
        # Explicit zero exclusion requests the legacy all-active start.
        Float64[0, 0, 0, 1]
    else
        error("Annotated multi-trait BayesC requires Pi=0.0 or a joint Pi dictionary.")
    end
    branches = pattern_branch_probabilities(start_row)
    row = initial_probit_row(branches, 4, rebuild_bayesc_mt_tree_probabilities!)
    ann = genotypei.annotations
    genotypei.annotations = nested_marker_annotations(
        ann.design_matrix, branches, row; shuffle_annotations=ann.shuffle_annotations)
    genotypei.π = annotated_bayesc_mt_pi_dict(row)
    return nothing
end

function initialize_bayesr_mt_annotations!(genotypei::Genotypes)
    genotypei.ntraits == 2 || error("Annotated multi-trait BayesR currently supports exactly 2 traits.")
    ann = genotypei.annotations
    raw_pi = genotypei.annotation_start_pi
    if raw_pi isa AbstractVector && length(raw_pi) == length(ANNOTATED_BAYESR_MT_STATES)
        # A general joint distribution has more degrees of freedom than the
        # tree. Keep the exact row until the first annotation update.
        genotypei.π = collect(Float64, raw_pi)
        branches = bayesr_mt_start_branches(genotypei.π)
    else
        if !genotypei.pi_omitted && raw_pi isa AbstractVector
            @warn "A four-element BayesR Pi applies only to single-trait fits. Using the default two-trait annotated probabilities. Omit Pi or supply a 16-element joint vector."
        end
        genotypei.π = annotated_bayesr_mt_default_row()
        branches = bayesr_mt_default_branches()
    end
    genotypei.annotations = nested_marker_annotations(
        ann.design_matrix, branches, genotypei.π;
        shuffle_annotations=ann.shuffle_annotations)
    return nothing
end

function annotated_bayesc_mt_state_keys()
    return [Float64[state...] for state in ANNOTATED_BAYESC_MT_STATES]
end

function annotated_bayesr_mt_state_keys()
    return [Int[state...] for state in ANNOTATED_BAYESR_MT_STATES]
end

@inline is_bayesc_indicator(x) = x isa Real && (isequal(x, 0) || isequal(x, 1))

@inline function annotated_bayesc_mt_state_index(state)
    state isa AbstractVector && length(state) == 2 ||
        throw(ArgumentError("Annotated BayesC Pi state labels must be vectors of two indicators."))
    d1, d2 = state
    is_bayesc_indicator(d1) && is_bayesc_indicator(d2) ||
        throw(ArgumentError("Annotated BayesC Pi state $state must contain only 0 or 1."))
    # The first trait changes fastest in the order 00, 10, 01, 11.
    return 1 + Int(d1) + 2 * Int(d2)
end

function annotated_bayesr_mt_state_index(state::Union{AbstractVector{<:Integer},NTuple{2,Int}})
    length(state) == 2 || error("Annotated multi-trait BayesR expects 2-trait class labels.")
    key = (Int(state[1]), Int(state[2]))
    for (idx, candidate) in enumerate(ANNOTATED_BAYESR_MT_STATES)
        key == candidate && return idx
    end
    error("Annotated multi-trait BayesR expects JWAS BayesR class labels in 1:4.")
end

"""
    annotated_bayesr_mt_pattern(state)

Map a 2-trait BayesR class state back to the BayesC-style active pattern:
class 1 becomes BayesC-style 0, and classes 2:4 become BayesC-style 1.
"""
function annotated_bayesr_mt_pattern(state::AbstractVector{<:Integer})
    length(state) == 2 || error("Annotated multi-trait BayesR expects 2-trait class labels.")
    return [state[1] > 1 ? 1.0 : 0.0, state[2] > 1 ? 1.0 : 0.0]
end

function annotated_bayesc_mt_row_from_dict(pi::AbstractDict)
    # Keep the original precision until all supplied probabilities have been checked.
    row = Real[0, 0, 0, 0]
    seen = falses(4)
    for (state, prob) in pi
        index = annotated_bayesc_mt_state_index(state)
        seen[index] && throw(ArgumentError("Duplicate annotated BayesC Pi state $state."))
        prob isa Real || throw(ArgumentError("Annotated BayesC Pi probability for $state must be a real number."))
        seen[index] = true
        row[index] = prob
    end
    validate_bayesc_mt_start_row(row)
    return Float64.(row)
end

function annotated_bayesc_mt_pi_dict(row::AbstractVector{<:Real})
    length(row) == 4 || error("Annotated multi-trait BayesC v1 expects four joint prior probabilities.")
    probs = Float64.(row)
    keys = annotated_bayesc_mt_state_keys()
    return Dict(keys[i] => probs[i] for i in eachindex(keys))
end

function validate_bayesc_mt_start_row(start_row::AbstractVector{<:Real})
    length(start_row) == 4 || error("Annotated multi-trait BayesC v1 expects four joint prior probabilities.")
    all(p -> isfinite(p) && 0 <= p <= 1, start_row) ||
        throw(ArgumentError("Annotated BayesC Pi probabilities must be finite and in [0, 1]."))
    isapprox(sum(Float64, start_row), 1.0; atol=1e-8) ||
        throw(ArgumentError("Annotated BayesC Pi probabilities must sum to one."))
    trait1_mass = Float64(start_row[2]) + Float64(start_row[4])
    trait2_mass = Float64(start_row[3]) + Float64(start_row[4])
    shared_mass = Float64(start_row[4])

    if iszero(trait1_mass) || iszero(trait2_mass) || iszero(shared_mass)
        error("Annotated two-trait BayesC requires positive inclusion probabilities for each trait and the shared state.\n" *
              "Starting Pi gives trait 1 = $trait1_mass, trait 2 = $trait2_mass, shared state 11 = $shared_mass.\n" *
              "Omit Pi to use the defaults, or assign positive probability to [1, 1] and adjust the other entries so all probabilities sum to one.")
    end
    return nothing
end

function initialize_bayesc_single_trait_annotation_coefficients!(ann::Union{MarkerAnnotations,ProbitAnnotations}, start_pi::AbstractVector{<:Real})
    start_inclusion = clamp(mean(1 .- Float64.(start_pi)), eps(Float64), 1 - eps(Float64))
    ann.coefficients .= 0.0
    ann.coefficients[1] = quantile(Normal(), start_inclusion)
    fill!(ann.mu, ann.coefficients[1])
    return nothing
end
