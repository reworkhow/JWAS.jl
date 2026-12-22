# The two binary indices serve different traversals. Gibbs updates need the
# markers carrying a feature. Prediction needs the coefficients for a marker.
# Both omit unit values. Row entries are original coefficient indices.
struct BinaryAnnotationIndex{I<:Integer,F<:Integer} <: AbstractMatrix{Bool}
    nrows::Int
    colptr::Vector{I}
    rows::Vector{I}
    rowptr::Vector{I}
    features::Vector{F}
end

Base.size(B::BinaryAnnotationIndex) = (B.nrows, length(B.colptr) - 1)

function Base.getindex(B::BinaryAnnotationIndex, i::Int, j::Int)
    @boundscheck checkbounds(B, i, j)
    rows = view(B.rows, B.colptr[j]:B.colptr[j+1]-1)
    k = searchsortedfirst(rows, i)
    return k <= length(rows) && rows[k] == i
end

"""Read-only marker design in input order, with an implicit first column of ones."""
struct HybridAnnotationDesign{I<:Integer,F<:Integer} <: AbstractMatrix{Float64}
    binary::BinaryAnnotationIndex{I,F}
    sparse_numeric::SparseMatrixCSC{Float64,I}
    dense_numeric::Matrix{Float64}
    locations::Vector{Tuple{Symbol,Int}}
    sparse_features::Vector{Int}
    dense_features::Vector{Int}
end

Base.size(X::HybridAnnotationDesign) = (size(X.dense_numeric, 1), length(X.locations) + 1)

function Base.getindex(X::HybridAnnotationDesign, i::Int, k::Int)
    @boundscheck checkbounds(X, i, k)
    k == 1 && return 1.0
    kind, j = X.locations[k-1]
    kind === :binary && return Float64(X.binary[i, j])
    kind === :sparse && return X.sparse_numeric[i, j]
    return X.dense_numeric[i, j]
end

function annotation_groups(A)
    n, p = size(A)
    binary, weighted, dense = Int[], Int[], Int[]
    counts = zeros(Int, p)
    locations = Vector{Tuple{Symbol,Int}}(undef, p)
    for j in 1:p
        _, values = _annotation_entries(A, j)
        counts[j] = count(!iszero, values)
        if all(x -> iszero(x) || isone(x), values)
            push!(binary, j)
            locations[j] = (:binary, length(binary))
        elseif counts[j] <= n ÷ 4
            push!(weighted, j)
            locations[j] = (:sparse, length(weighted))
        else
            push!(dense, j)
            locations[j] = (:dense, length(dense))
        end
    end
    return binary, weighted, dense, counts, locations
end

function annotation_sparse_columns(A, columns, counts, ::Type{I}, binary::Bool) where I
    ptr = Vector{I}(undef, length(columns) + 1)
    ptr[1] = 1
    for (k, j) in enumerate(columns)
        ptr[k+1] = ptr[k] + counts[j]
    end
    rows = Vector{I}(undef, ptr[end] - 1)
    weights = Vector{Float64}(undef, binary ? 0 : length(rows))
    pos = 1
    for j in columns
        indices, values = _annotation_entries(A, j)
        for k in eachindex(values)
            x = values[k]
            iszero(x) && continue
            rows[pos] = indices[k]
            binary || (weights[pos] = x)
            pos += 1
        end
    end
    return ptr, rows, weights
end

function binary_annotation_index(A, columns, counts, ::Type{I}, ::Type{F}) where {I,F}
    n = size(A, 1)
    ptr, rows, _ = annotation_sparse_columns(A, columns, counts, I, true)
    rowptr = zeros(I, isempty(columns) ? 0 : n + 1)
    features = Vector{F}(undef, length(rows))
    if !isempty(columns)
        # Start with end offsets, then fill each row backwards. This leaves
        # start offsets in rowptr without a second marker-length work array.
        rowptr[1] = 1
        for i in rows
            rowptr[i] += 1
        end
        cumsum!(rowptr, rowptr)
        for j in reverse(eachindex(columns))
            for k in ptr[j]:ptr[j+1]-1
                i = rows[k]
                rowptr[i] -= 1
                features[rowptr[i]] = columns[j] + 1
            end
        end
    end
    return BinaryAnnotationIndex(n, ptr, rows, rowptr, features)
end

function HybridAnnotationDesign(A::AbstractMatrix)
    n, p = size(A)
    binary, weighted, dense, counts, locations = annotation_groups(A)
    I = max(n, sum(counts[binary]) + 1, sum(counts[weighted]) + 1) <= typemax(Int32) ? Int32 : Int
    F = p + 1 <= typemax(UInt8) ? UInt8 : p + 1 <= typemax(UInt16) ? UInt16 : Int
    B = binary_annotation_index(A, binary, counts, I, F)
    ptr, rows, values = annotation_sparse_columns(A, weighted, counts, I, false)
    S = SparseMatrixCSC(n, length(weighted), ptr, rows, values)
    D = Matrix{Float64}(undef, n, length(dense))
    for (k, j) in enumerate(dense)
        copyto!(view(D, :, k), view(A, :, j))
    end
    return HybridAnnotationDesign(B, S, D, locations, weighted .+ 1, dense .+ 1)
end

function dense_annotation_design(A)
    X = Matrix{Float64}(undef, size(A, 1), size(A, 2) + 1)
    X[:, 1] .= 1.0
    copyto!(view(X, :, 2:size(X, 2)), A)
    return X
end

# Per-chain scratch space, allocated on first use and shared by all steps.
struct AnnotationWorkspace
    residual::Vector{Float64}
    column::Vector{Float64}
    positions::Vector{Int}
    dense_coefficients::Vector{Float64}
end

AnnotationWorkspace() = AnnotationWorkspace(Float64[], Float64[], Int[], Float64[])

annotation_predict!(mu, X, coeffs, work) = mul!(mu, X, coeffs)

function annotation_predict!(mu, X::HybridAnnotationDesign, coeffs, work)
    B = X.binary
    if isempty(B.rowptr)
        fill!(mu, coeffs[1])
    else
        @inbounds for i in eachindex(mu)
            value = coeffs[1]
            for k in B.rowptr[i]:B.rowptr[i+1]-1
                value += coeffs[B.features[k]]
            end
            mu[i] = value
        end
    end
    S = X.sparse_numeric
    @inbounds for (j, feature) in enumerate(X.sparse_features)
        b = coeffs[feature]
        for k in nzrange(S, j)
            mu[rowvals(S)[k]] += nonzeros(S)[k] * b
        end
    end
    if !isempty(X.dense_features)
        b = resize!(work.dense_coefficients, length(X.dense_features))
        @inbounds for (j, feature) in enumerate(X.dense_features)
            b[j] = coeffs[feature]
        end
        mul!(mu, X.dense_numeric, b, 1.0, 1.0)
    end
    return mu
end
