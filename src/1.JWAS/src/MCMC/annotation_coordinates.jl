# All storage paths draw from the same conditional and consume one normal
# variate per slope, even for columns with no active nonzero entries.
@inline function draw_annotation_slope!(coeffs, k, diag, rhs, prior_var)
    old = coeffs[k]
    inv_lhs = 1.0 / (diag + 1.0 / prior_var)
    ahat = inv_lhs * (rhs + diag * old)
    coeffs[k] = randn() * sqrt(inv_lhs) + ahat
    return old - coeffs[k]
end

function dense_annotation_slope!(coeffs, k, residual, prior_var, x, active, work)
    if active !== nothing
        # Keep BLAS dot products on a contiguous column. Reuse the same
        # vector for every dense feature of every conditional regression.
        column = resize!(work.column, length(active))
        @inbounds for i in eachindex(active)
            column[i] = x[active[i]]
        end
    else
        column = x
    end
    change = draw_annotation_slope!(coeffs, k, dot(column, column), dot(column, residual), prior_var)
    residual .+= column .* change
    return nothing
end

# For a subset, map a global marker index to its compact residual index.
# Zero denotes an inactive marker. Full regressions use the row directly.
@inline annotation_row(::Nothing, i) = i
@inline annotation_row(positions, i) = @inbounds positions[i]
@inline annotation_value(::Nothing, i) = 1.0
@inline annotation_value(weights, i) = @inbounds weights[i]

function sparse_annotation_slope!(coeffs, k, residual, prior_var, entries, rows, weights, positions)
    diag = rhs = 0.0
    @inbounds @simd for t in entries
        i = annotation_row(positions, rows[t])
        if i != 0
            x = annotation_value(weights, t)
            diag += x * x
            rhs += x * residual[i]
        end
    end
    change = draw_annotation_slope!(coeffs, k, diag, rhs, prior_var)
    @inbounds for t in entries
        i = annotation_row(positions, rows[t])
        if i != 0
            residual[i] += annotation_value(weights, t) * change
        end
    end
    return nothing
end

function annotation_slopes!(coeffs, X, residual, prior_var, order, active, work)
    for k in order
        dense_annotation_slope!(coeffs, k, residual, prior_var, view(X, :, k), active, work)
    end
    return nothing
end

function annotation_slopes!(coeffs, X::HybridAnnotationDesign, residual, prior_var, order, active, work)
    B, S = X.binary, X.sparse_numeric
    positions = nothing
    if active !== nothing && (size(B, 2) > 0 || size(S, 2) > 0)
        positions = resize!(work.positions, size(X, 1))
        fill!(positions, 0)
        for i in eachindex(active)
            positions[active[i]] = i
        end
    end
    for k in order
        kind, j = X.locations[k-1]
        if kind === :binary
            entries = B.colptr[j]:B.colptr[j+1]-1
            sparse_annotation_slope!(coeffs, k, residual, prior_var, entries, B.rows, nothing, positions)
        elseif kind === :sparse
            sparse_annotation_slope!(coeffs, k, residual, prior_var, nzrange(S, j), rowvals(S), nonzeros(S), positions)
        else
            dense_annotation_slope!(coeffs, k, residual, prior_var, view(X.dense_numeric, :, j), active, work)
        end
    end
    return nothing
end
