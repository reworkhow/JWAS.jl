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
        if genotypei.ntraits == 1
            initialize_bayesc_single_trait_annotations!(genotypei)
        elseif genotypei.ntraits > 1
            initialize_bayesc_mt_annotations!(genotypei)
        end
    elseif genotypei.method == "BayesR"
        if genotypei.ntraits == 1
            genotypei.annotations = bayesr_single_trait_annotations(
                genotypei.annotations.design_matrix, genotypei.annotation_start_pi;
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
    genotypei.annotations = MarkerAnnotations(design_matrix; shuffle_annotations=genotypei.annotations.shuffle_annotations)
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
    start_row = if raw_pi isa AbstractDict
        annotated_bayesc_mt_row_from_dict(raw_pi)
    elseif raw_pi == 0.0
        # Preserve the legacy multi-trait BayesC default: before seeing data,
        # all markers start in the all-traits-active state when Pi is omitted.
        annotated_bayesc_mt_default_row()
    elseif raw_pi isa AbstractVector{<:Real} &&
           length(raw_pi) == genotypei.nMarkers &&
           all(iszero, Float64.(raw_pi))
        annotated_bayesc_mt_default_row()
    else
        error("Annotated multi-trait BayesC requires Pi=0.0 or a joint Pi dictionary.")
    end
    # The three probits model any effect, sharing given an effect, and trait 1
    # given a single-trait effect. The last split is unused if both singles
    # have zero mass, so start its intercept at zero.
    _, p10, p01, p11 = start_row
    single = p10 + p01
    active = single + p11
    branches = (active, p11 / active, iszero(single) ? 0.5 : p10 / single)
    design_matrix = genotypei.annotations.design_matrix
    coeffs = zeros(Float64, size(design_matrix, 2), 3)
    intercepts = view(coeffs, 1:1, :)
    coeffs[1, :] .= quantile.(Normal(), clamp.(branches, eps(Float64), 1 - eps(Float64)))

    # All slopes start at zero. Reconstruct the common row just once using
    # the sampler's probability bounds, including at exact zero or one.
    initial_pi = Matrix{Float64}(undef, 1, 4)
    rebuild_bayesc_mt_tree_priors!(initial_pi, intercepts)
    genotypei.annotations = MarkerAnnotations(
        design_matrix;
        shuffle_annotations=genotypei.annotations.shuffle_annotations,
        nsteps=3,
        nclasses=4,
        coefficients=coeffs,
        snp_pi=repeat(initial_pi, genotypei.nMarkers, 1),
    )
    genotypei.annotations.mu .= intercepts
    genotypei.π = annotated_bayesc_mt_pi_dict(vec(initial_pi))
    return nothing
end

function initialize_bayesr_mt_annotations!(genotypei::Genotypes)
    if genotypei.annotations === false || genotypei.method != "BayesR" || genotypei.ntraits == 1
        return nothing
    end
    genotypei.ntraits == 2 || error("Annotated multi-trait BayesR currently supports exactly 2 traits.")

    start_row = annotated_bayesr_mt_default_row()
    design_matrix = genotypei.annotations.design_matrix
    coeffs = zeros(Float64, size(design_matrix, 2), 7)
    genotypei.annotations = MarkerAnnotations(
        design_matrix;
        shuffle_annotations=genotypei.annotations.shuffle_annotations,
        nsteps=7,
        nclasses=length(ANNOTATED_BAYESR_MT_STATES),
        coefficients=coeffs,
        snp_pi=repeat(reshape(start_row, 1, :), genotypei.nMarkers, 1),
    )
    genotypei.π = copy(start_row)
    return nothing
end

# Default startup row for annotated 2-trait BayesC, in the
# ANNOTATED_BAYESC_MT_STATES order: 00, 10, 01, 11. This keeps the
# legacy multi-trait BayesC default that all markers start in state 11
# when Pi is omitted.
annotated_bayesc_mt_default_row() = Float64[0.0, 0.0, 0.0, 1.0]

function annotated_bayesc_mt_state_keys()
    return [Float64[state...] for state in ANNOTATED_BAYESC_MT_STATES]
end

function annotated_bayesr_mt_state_keys()
    return [Int[state...] for state in ANNOTATED_BAYESR_MT_STATES]
end

annotated_bayesr_mt_default_row() = fill(1.0 / length(ANNOTATED_BAYESR_MT_STATES), length(ANNOTATED_BAYESR_MT_STATES))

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

    trait1_mass > 0.0 || error("Annotated multi-trait BayesC requires positive startup prior mass in states {10,11} for trait 1.")
    trait2_mass > 0.0 || error("Annotated multi-trait BayesC requires positive startup prior mass in states {01,11} for trait 2.")
    shared_mass > 0.0 || error("Annotated multi-trait BayesC requires positive startup prior mass in shared state 11.")
    return nothing
end

function initialize_bayesc_single_trait_annotation_coefficients!(ann::MarkerAnnotations, start_pi::AbstractVector{<:Real})
    start_inclusion = clamp(mean(1 .- Float64.(start_pi)), eps(Float64), 1 - eps(Float64))
    ann.coefficients .= 0.0
    ann.coefficients[1] = quantile(Normal(), start_inclusion)
    fill!(ann.mu, ann.coefficients[1])
    return nothing
end
