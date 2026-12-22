# Include only stored entries in the scan of a CSC column. Implicit zeros
# still count when deciding whether a column is constant.
_annotation_entries(A, j) = axes(A, 1), view(A, :, j)

function _annotation_entries(A::SparseMatrixCSC, j)
    stored = nzrange(A, j)
    return view(rowvals(A), stored), view(nonzeros(A), stored)
end

function _annotation_design_block!(dest, annotations, rows)
    dest[:, 1] .= 1.0
    # For long contiguous CSC slices, copy the stored entries in one pass.
    block = annotations isa SparseMatrixCSC && rows isa UnitRange ?
            annotations[rows, :] : view(annotations, rows, :)
    copyto!(view(dest, :, 2:size(dest, 2)), block)
    return dest
end

# A balanced tree of small QR factorizations limits roundoff on very tall
# designs. Keep only the triangular factor from each child in the workspace.
function _annotation_qr!(work, annotations, rows, blocksize)
    p = size(work, 2)
    if length(rows) <= blocksize
        block = view(work, 1:length(rows), :)
        _annotation_design_block!(block, annotations, rows)
    else
        mid = (first(rows) + last(rows)) ÷ 2
        _annotation_qr!(work, annotations, first(rows):mid, blocksize)
        _annotation_qr!(view(work, p+1:size(work, 1), :), annotations, mid+1:last(rows), blocksize)
        block = view(work, 1:2p, :)
    end
    qr!(block)
    return triu!(view(work, 1:p, :))
end

function _annotation_full_rank(annotations)
    n, k = size(annotations)
    p = k + 1
    blocksize = max(128, 2p)
    depth = ceil(Int, log2(cld(n, blocksize)))
    work = Matrix{Float64}(undef, min(n, blocksize + p * depth), p)
    # QR preserves singular values and the final p × p factor uses the
    # same default rank tolerance as the original n × p design.
    return rank(_annotation_qr!(work, annotations, 1:n, blocksize)) == p
end

function validate_annotation_design(annotations::AbstractMatrix)
    n, k = size(annotations)
    k == 0 && return nothing
    p = k + 1
    constant_cols = Int[]
    rows = Int[]
    bound = 1.0  # the intercept
    for j in 1:k
        indices, values = _annotation_entries(annotations, j)
        lo, hi = Inf, -Inf
        imin = imax = 0
        @inbounds for i in eachindex(values)
            x = Float64(values[i])
            isfinite(x) || error("annotations must contain only finite values (column $j).")
            if x < lo
                lo, imin = x, indices[i]
            end
            if x > hi
                hi, imax = x, indices[i]
            end
        end
        if length(values) < n
            lo, hi = min(lo, 0.0), max(hi, 0.0)
        end
        lo == hi && push!(constant_cols, j)
        bound = hypot(bound, max(abs(lo), abs(hi)))
        # Include rare nonzero features that evenly spaced rows could miss.
        isempty(values) || push!(rows, imin, imax)
    end
    if !isempty(constant_cols)
        error("annotations contain constant column(s) $(constant_cols). Remove constant columns because JWAS automatically adds an intercept.")
    end

    if n >= p
        append!(rows, round.(Int, range(1, stop=n, length=min(2p, n))))
        unique!(sort!(rows))
        sample = Matrix{Float64}(undef, length(rows), p)
        _annotation_design_block!(sample, annotations, rows)
        s = svdvals!(sample)
        # Adding rows can only increase the smallest singular value. The
        # column maxima bound the full design's Frobenius norm, so a well
        # conditioned subset can certify full rank at Julia's rank tolerance.
        if length(rows) == n
            last(s) > p * eps(Float64) * first(s) && return nothing
        elseif last(s) > 4p * eps(Float64) * sqrt(n) * bound || _annotation_full_rank(annotations)
            return nothing
        end
    end
    error("annotations are collinear after adding the intercept. Remove duplicate or perfectly collinear annotation columns.")
end
