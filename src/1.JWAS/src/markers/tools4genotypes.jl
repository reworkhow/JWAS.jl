"""
    get_column_ref(X::Vector{T})

    To obtain a vector of views (alias/pointer) for each column of the input matrix WITHOUT COPYING the underlying data. 
    input:  a matrix X
    output: a vector containing views of each column of the input matrix X
"""
function get_column_ref(X::AbstractArray{T,2}) where T <: Any
      return [view(X, :, i) for i in 1:size(X, 2)] # Create a vector of views for each column of the matrix X
end

"""
    This function centers columns of the input matrix X by subtracting their means along each column. The function operates in-place by modifying the original matrix X.

    Input:
    - X::AbstractMatrix: a matrix to be centered

    Output:
    - col_means::Vector: a vector of mean values for each column in the original matrix, computed before centering.
"""
function center!(X::AbstractArray{T,2}) where T <: Any
    col_means = mean(X, dims=1) # Calculate the means in each column
    X .-= col_means  # Subtract column means from X, 
                     # Note: in-place, using broadcasting, i.e. X[i,j] -= col_means[j]
    return col_means # Return a row vector of column means (size 1 by ncol)
end

function getXpRinvX(X, Rinv; use_views::Bool=false)
    XpRinvX = use_views ? [dot(view(X,:,i).*Rinv,view(X,:,i)) for i=1:size(X,2)] : [((X[:,i].*Rinv)'X[:,i]) for i=1:size(X,2)]
    return XpRinvX
end

function getXpRinvX(X; use_views::Bool=false)
    XpRinvX = use_views ? [dot(view(X,:,i),view(X,:,i)) for i=1:size(X,2)] : [dot(X[:,i],X[:,i]) for i=1:size(X,2)]
    return XpRinvX
end

"""
    is_unit_weights(Rinv)

Return `true` if all residual weights are exactly one.
"""
function is_unit_weights(Rinv::AbstractVector)
    oneval = one(eltype(Rinv))
    @inbounds for i in eachindex(Rinv)
        if Rinv[i] != oneval
            return false
        end
    end
    return true
end

"""
    block_rhs!(rhs, Xblock, y, Rinv, unit_weights)

Compute block RHS `Xblock' * Diagonal(Rinv) * y` in-place without storing
`Xblock' * Diagonal(Rinv)` as a persistent matrix.
"""
function block_rhs!(rhs::AbstractVector,
                    Xblock::AbstractMatrix,
                    y::AbstractVector,
                    Rinv::AbstractVector,
                    unit_weights::Bool)
    if unit_weights
        mul!(rhs,transpose(Xblock),y)
        return rhs
    end

    @inbounds for j in 1:size(Xblock,2)
        xj = view(Xblock,:,j)
        acc = zero(eltype(rhs))
        @simd for i in eachindex(y)
            acc += xj[i]*Rinv[i]*y[i]
        end
        rhs[j] = acc
    end
    return rhs
end

function get_column_blocks_ref(X,fast_blocks=false; use_views::Bool=false)
    block_type = typeof(view(X,:,1:1))
    xArray = use_views ? Vector{block_type}(undef,length(fast_blocks)) : Vector{typeof(X)}(undef,length(fast_blocks))
    @showprogress desc="building prerequisite matrices ..." for i in 1:length(fast_blocks)
        pos_start = fast_blocks[i]
        pos_end   = (i != length(fast_blocks)) ? (fast_blocks[i+1]-1) : size(X,2)
        xArray[i] = view(X,:,pos_start:pos_end)
    end
    return xArray
end

"""
    estimate_marker_memory(nObs, nMarkers;
                           element_bytes,
                           ntraits=1,
                           has_nonunit_weights=false,
                           block_starts=false,
                           storage_mode=:dense)

Estimate major marker-path memory components in bytes.
"""
function estimate_marker_memory(nObs::Integer,nMarkers::Integer;
                                element_bytes::Integer,
                                ntraits::Integer=1,
                                has_nonunit_weights::Bool=false,
                                block_starts=false,
                                storage_mode::Symbol=:dense)
    if nObs < 0 || nMarkers < 0
        error("nObs and nMarkers must be non-negative.")
    end
    if element_bytes <= 0
        error("element_bytes must be a positive integer.")
    end
    ntraits > 0 || throw(ArgumentError("ntraits must be positive."))

    if !(storage_mode in (:dense, :packed, :stream))
        error("storage_mode must be :dense or :packed (alias :stream).")
    end

    # Use wider integers so large N*P products do not overflow on 64-bit Int.
    nObs128        = Int128(nObs)
    nMarkers128    = Int128(nMarkers)
    bytes_per_val  = Int128(element_bytes)

    bytes_X = Int128(0)
    bytes_xRinv = Int128(0)
    bytes_XRinv = Int128(0)
    bytes_XpRinvX = Int128(0)
    bytes_xpRinvx = Int128(0)
    bytes_decode_buffer = Int128(0)
    bytes_packed_row_buffer = Int128(0)
    bytes_marker_means = Int128(0)

    if storage_mode == :dense
        nvals_x        = nObs128*nMarkers128
        bytes_X        = nvals_x*bytes_per_val
        bytes_xpRinvx  = nMarkers128*bytes_per_val
        bytes_xRinv    = has_nonunit_weights ? bytes_X : Int128(0)

        is_block_mode  = block_starts != false
        # XRinvArray is no longer persisted in block mode; block RHS is computed on demand.
        block_sq_sum   = Int128(0)
        if is_block_mode
            starts = collect(Int,block_starts)
            nblocks = length(starts)
            for i in 1:nblocks
                block_start = starts[i]
                block_end   = (i == nblocks) ? nMarkers : (starts[i+1]-1)
                block_size  = max(0,block_end-block_start+1)
                # XpRinvX stores per-block Gram matrices, so memory scales with sum(s_i^2).
                block_sq_sum += Int128(block_size)*Int128(block_size)
            end
        end
        bytes_XpRinvX  = block_sq_sum*bytes_per_val
    else
        # Packed base storage is O(N+P). The caller adds device-specific workspace.
        bytes_decode_buffer = nObs128*bytes_per_val
        bytes_packed_row_buffer = Int128(cld(nObs,4))
        bytes_marker_means = nMarkers128*bytes_per_val
        bytes_xpRinvx = nMarkers128*bytes_per_val
    end
    # Both the posterior mean and the central moment use Float64 at either sampler precision.
    bytes_marker_moments = 2 * sizeof(Float64) * nMarkers128 * ntraits
    bytes_total    = bytes_X + bytes_xRinv + bytes_XRinv + bytes_XpRinvX + bytes_xpRinvx +
                     bytes_decode_buffer + bytes_packed_row_buffer + bytes_marker_means + bytes_marker_moments

    return (
        bytes_X = bytes_X,
        bytes_xRinvArray = bytes_xRinv,
        bytes_XRinvArray = bytes_XRinv,
        bytes_XpRinvX = bytes_XpRinvX,
        bytes_xpRinvx = bytes_xpRinvx,
        bytes_decode_buffer = bytes_decode_buffer,
        bytes_packed_row_buffer = bytes_packed_row_buffer,
        bytes_marker_means = bytes_marker_means,
        bytes_marker_moments = bytes_marker_moments,
        bytes_total = bytes_total
    )
end

"""
    format_bytes_human(bytes)

Format byte counts into a compact human-readable string.
"""
function format_bytes_human(bytes::Integer)
    if bytes < 0
        error("bytes must be non-negative.")
    end
    units = ("B","KiB","MiB","GiB","TiB","PiB","EiB")
    value = Float64(bytes)
    unit_index = 1
    while value >= 1024 && unit_index < length(units)
        value /= 1024
        unit_index += 1
    end
    return @sprintf("%.2f %s",value,units[unit_index])
end

"""
    check_marker_memory_guard!(; mode, ratio, estimated_bytes, total_memory_bytes, context_string)

Apply guard policy for estimated marker memory usage.
"""
function check_marker_memory_guard!(; mode::Symbol=:error,
                                     ratio::Real=0.8,
                                     estimated_bytes::Integer,
                                     total_memory_bytes::Integer,
                                     context_string::AbstractString="")
    if !(mode in (:error,:warn,:off))
        error("memory_guard must be one of :error, :warn, or :off.")
    end
    if !(0 < ratio <= 1)
        error("memory_guard_ratio must satisfy 0 < memory_guard_ratio <= 1.")
    end
    if estimated_bytes < 0 || total_memory_bytes <= 0
        error("estimated_bytes must be >= 0 and total_memory_bytes must be > 0.")
    end

    if mode == :off
        return :skipped
    end

    # Guard compares estimated marker memory against a configurable RAM fraction.
    threshold = Int128(floor(Float64(total_memory_bytes)*Float64(ratio)))
    estimated = Int128(estimated_bytes)
    if estimated <= threshold
        return :ok
    end

    msg = "Estimated marker memory usage exceeds configured guard threshold.\n"*
          "context: $(context_string)\n"*
          "estimated: $(format_bytes_human(estimated))\n"*
          "threshold ($(ratio*100)% of RAM): $(format_bytes_human(threshold))\n"*
          "system RAM: $(format_bytes_human(total_memory_bytes))\n"*
          "Set memory_guard=:warn or :off to override, or reduce model/data size."

    if mode == :warn
        @warn msg
        return :warned
    end
    error(msg)
end

mutable struct GibbsMats
    X::AbstractMatrix{<:AbstractFloat}
    nrows::Int64
    ncols::Int64
    xArray     #do not declare type because it is a vector of views
    xRinvArray #do not declare type because it is a vector of views
    xpRinvx::Union{Array{Float64,1},Array{Float32,1}}
    XArray
    XRinvArray
    XpRinvX
    function GibbsMats(X::AbstractMatrix{<:AbstractFloat},Rinv;fast_blocks=false,use_views::Bool=false)
        #single-locus, adjusting y, approach
        nrows,ncols = size(X)
        xArray      = get_column_ref(X)
        unit_weights = is_unit_weights(Rinv)
        xpRinvx     = unit_weights ? getXpRinvX(X;use_views) : getXpRinvX(X,Rinv;use_views)
        if unit_weights
            xRinvArray = xArray  #avoid using extra memory for xRinvArray
        else
            xRinvArray = [x.*Rinv for x in xArray]
        end
        #block, adjusting rhs and/or y, approach
        if fast_blocks != false
            XArray = get_column_blocks_ref(X,fast_blocks;use_views)
            XRinvArray = false # Save memory by not persisting X'Rinv; block RHS is computed on demand.
            if unit_weights
                XpRinvX = @showprogress desc="building prerequisite matrices ..." [Xblock' * Xblock for Xblock in XArray]
            else
                Rdiag = Diagonal(Rinv)
                XpRinvX = @showprogress desc="building prerequisite matrices ..." [Xblock' * Rdiag * Xblock for Xblock in XArray]
            end
        else
            XArray = XRinvArray = XpRinvX = false
        end
        new(X,nrows,ncols,
            xArray,xRinvArray,xpRinvx,
            XArray,XRinvArray,XpRinvX)
    end
end

################################################################################
#align genotypes with phenotyps given IDs #MAY USE TOO MUCH MEMORY
################################################################################
#input: mme.M.genotypes (1) complete genomic data  -> all genotyped individuals
#                       (2)* incomplete genomic data -> all pedigree individuals
#output:mme.M.genotypes (1) subset
#
# mme.M.genotypes is modified to same IDs in phenotypes for coding convenience
#
#Note that Aligning genotypes with phenotypes and output_ID in single-step analysis
#(incomplete genomic data) has been moved to SSBR.jl file.
function genotype_row_indices(desired_ids::AbstractVector, genotype_ids::AbstractVector)
    index_by_id = Dict(id => index for (index, id) in enumerate(genotype_ids))
    rows = Vector{Int}(undef, length(desired_ids))
    for (row, id) in enumerate(desired_ids)
        haskey(index_by_id, id) || error("$id is not found!")
        rows[row] = index_by_id[id]
    end
    return rows
end

"""Resolve an ordered contiguous row range without materializing genotype data."""
function contiguous_genotype_rows(desired_ids::AbstractVector, genotype_ids::AbstractVector)
    length(unique(genotype_ids)) == length(genotype_ids) ||
        error("shared_genotypes=true requires unique genotype IDs.")
    isempty(desired_ids) && error("shared_genotypes=true requires a nonempty row selection.")
    rows = genotype_row_indices(desired_ids, genotype_ids)
    first_row = first(rows)
    all(i -> rows[i] == first_row + i - 1, eachindex(rows)) ||
        error("shared_genotypes=true requires contiguous rows in genotype order, without repeats. Decode training animals first, then test animals; keep phenotype and prediction IDs in that order.")
    first_row:last(rows)
end

"""Infer the default run precision from genotype element types without reading data."""
function infer_run_double_precision(mme::MME)
    (mme.M == 0 || isempty(mme.M)) && return false
    genotype_type = nothing
    for Mi in mme.M
        current_type = eltype(Mi.genotypes)
        current_type in (Float32, Float64) ||
            error("Cannot infer run precision: unsupported genotype precision $current_type. Expected Float32 or Float64 genotype storage.")
        if genotype_type === nothing
            genotype_type = current_type
        elseif current_type !== genotype_type
            error("Cannot infer run precision from mixed genotype precision (Float32 and Float64). Set double_precision=true or false explicitly; true can allocate Float64 genotype buffers.")
        end
    end
    genotype_type === Float64
end

function validate_shared_genotypes(mme::MME; single_step_analysis=false, RRM=false,
                                   double_precision=false)
    mme.M != 0 && length(mme.M) == 1 ||
        error("shared_genotypes=true currently requires exactly one genotype term.")
    single_step_analysis == false && RRM == false ||
        error("shared_genotypes=true does not support single-step or random regression models.")
    Mi = only(mme.M)
    length(unique(Mi.obsID)) == length(Mi.obsID) ||
        error("shared_genotypes=true requires unique genotype IDs.")
    Mi.storage_mode == :dense && !Mi.isGRM && Mi.method == "BayesC" ||
        error("shared_genotypes=true requires dense marker genotypes for BayesC.")
    expected_type = double_precision ? Float64 : Float32
    Mi.genotypes isa Matrix{expected_type} ||
        error("shared_genotypes=true requires an initial Matrix{$expected_type}; match import precision to runMCMC to avoid conversion copies.")
    nothing
end

function dense_genotype_parent(matrix::AbstractMatrix)
    root = matrix
    while root isa SubArray
        root = parent(root)
    end
    root isa Matrix || error("Genotype storage report expects dense Matrix parents.")
    root
end

function retained_dense_genotype_parents(genotype_terms)
    parents = IdDict{Any,Nothing}()
    function register(matrix)
        matrix isa AbstractMatrix || return
        parents[dense_genotype_parent(matrix)] = nothing
    end
    for Mi in genotype_terms
        Mi.storage_mode == :dense || continue
        register(Mi.genotypes)
        register(Mi.output_genotypes)
        if Mi.MArray !== false
            for block in Mi.MArray
                register(block)
            end
        end
    end
    parents
end

"""Estimate retained genotype parents plus new buffers for precision conversion.

This is a known-buffer estimate, not a bound on total process memory. Existing
caller buffers outside the genotype terms and other model allocations are excluded.
"""
function estimate_genotype_precision_conversion(genotype_terms; target_type=Float64)
    parents = retained_dense_genotype_parents(genotype_terms)
    retained_bytes = sum(matrix -> Int128(sizeof(matrix)), keys(parents); init=Int128(0))
    destination_bytes = Int128(0)
    for Mi in genotype_terms
        if Mi.storage_mode == :dense && eltype(Mi.genotypes) !== target_type
            destination_bytes += Int128(length(Mi.genotypes)) * sizeof(target_type)
        end
    end
    (; retained_bytes, destination_bytes, peak_bytes=retained_bytes + destination_bytes)
end

"""Count actual unique dense parent buffers retained by a genotype term."""
function genotype_storage_report(Mi::Genotypes)
    parents = retained_dense_genotype_parents((Mi,))
    blocks = Mi.MArray === false ? () : Mi.MArray
    shared_output = Mi.output_genotypes isa AbstractMatrix &&
                    dense_genotype_parent(Mi.genotypes) === dense_genotype_parent(Mi.output_genotypes)
    all_blocks_shared = all(block -> dense_genotype_parent(block) === dense_genotype_parent(Mi.genotypes), blocks)
    gram_bytes = Mi.MpRinvM === false ? 0 : sum(sizeof, Mi.MpRinvM; init=0)
    (; backing_matrix_count=length(parents),
       backing_matrix_bytes=sum(sizeof, keys(parents); init=0),
       training_rows=size(Mi.genotypes,1), markers=Mi.nMarkers,
       training_is_view=Mi.genotypes isa SubArray,
       output_shares_training_parent=shared_output,
       block_count=length(blocks), all_blocks_share_training=all_blocks_shared,
       block_gram_bytes=gram_bytes)
end

function align_genotypes(mme::MME,output_heritability=false,single_step_analysis=false;
                         shared_genotypes::Bool=false)
    if single_step_analysis==false
        if mme.output_ID != 0
            for Mi in mme.M
                if mme.output_ID != Mi.obsID
                    if shared_genotypes
                        output_rows = contiguous_genotype_rows(mme.output_ID, Mi.obsID)
                        Mi.output_genotypes = view(Mi.genotypes, output_rows, :)
                    else
                        Zo = map(Float32,mkmat_incidence_factor(mme.output_ID,Mi.obsID))
                        Mi.output_genotypes = Zo*Mi.genotypes
                    end
                else
                    Mi.output_genotypes =  Mi.genotypes #reference, not copy
                end
                if Mi.isGRM #relationship matrix is provided
                    Z  = map(Float32,mkmat_incidence_factor(mme.obsID,Mi.obsID))
                    Mi.output_genotypes = Mi.output_genotypes*Z'
                end
            end
        end
        #***************************************************************************
        #Align genotypes with phenotypes
        #Change mme.M.genotypes to phenotyped individuals to accommodate
        #individuals with repeated records or individuals without records
        #
        #**********CENTERING?*******************************************************
        if mme.obsID != mme.M[1].obsID
            for Mi in mme.M
                if shared_genotypes
                    phenotype_rows = contiguous_genotype_rows(mme.obsID, Mi.obsID)
                    genotypes = view(Mi.genotypes, phenotype_rows, :)
                else
                    Z = map(Float32,mkmat_incidence_factor(mme.obsID,Mi.obsID))
                    genotypes = Z*Mi.genotypes
                    if Mi.isGRM #relationship matrix is provided
                        genotypes = genotypes*Z'
                    end
                end
                Mi.genotypes = genotypes
                Mi.obsID     = mme.obsID
                Mi.nObs      = length(mme.obsID)
            end
        end
    end
end

"""
mkmat_incidence_factor(yID::Vector, uID::Vector)
    create an incidence matrix Z to reorder uID to yID by yID = Z*uID.
    input: 
        - yID: a vector containing the desired order of IDs
        - uID: a vector containing the original order of IDs
    output: 
        - Z: a sparse matrix representing the incidence relationship between yID and uID (yID = Z*uID)
"""
function mkmat_incidence_factor(yID::Vector, uID::Vector)
    Z = spzeros(length(yID), length(uID)) # initialize a sparse matrix Z with the dimensions of yID and uID
    uIDdict = Dict(id => index for (index, id) in enumerate(uID))  # create a uID dictionary to map uID elements to their indices
    
    # iterate over yID elements to populate Z matrix
    for (rowi, id) in enumerate(yID)
        if haskey(uIDdict, id) # check if the current yID element exists in uID dictionary
            index = uIDdict[id]
        else
            error("$id is not found!") # error if the id is not found in the uID dictionary
        end
        Z[rowi, index] = 1 # set the corresponding element in the Z matrix to 1
    end
    return Z
end

################################################################################
#Set Marker Effcets Hyperparameters: Variances and Pi
################################################################################
function set_marker_hyperparameters_variances_and_pi(mme::MME)
    if mme.M != 0
        T = mme.MCMCinfo.double_precision ? Float64 : Float32
        for Mi in mme.M
            dimension = mme.MCMCinfo.RRM !== false ? size(mme.MCMCinfo.RRM, 2) :
                        (Mi.ntraits == 1 ? 0 : Mi.ntraits)
            name = "Marker G for $(Mi.name)"
            Mi.G.constraint && Mi.ntraits == 1 &&
                throw(ArgumentError("$name constraint=true requires multiple traits."))
            Mi.G.df = variance_df(Mi.genetic_variance.df, dimension, name, Mi.G.estimate_variance;
                                  constraint=Mi.G.constraint)
            # Random regression uses coefficient indicators, not trait indicators.
            if mme.MCMCinfo.RRM !== false && Mi.method == "BayesC" && Mi.pi_omitted
                Mi.π = 0.0
            end
            #(1) Explicit zero exclusion and legacy multi-trait methods
            if (mme.nModels !=1 || mme.MCMCinfo.RRM != false) && Mi.π==0.0 && !(Mi.method in ["RR-BLUP","BayesL","BayesR"])
                println()
                printstyled("Pi (Π) is generated assuming all markers have effects on all traits.\n",bold=false)
                mykey=Array{Float64}(undef,0)
                ntraits=mme.nModels
                if mme.MCMCinfo.RRM != false
                    ntraits = size(mme.MCMCinfo.RRM,2)
                end
                Pi=Dict{Array{Float64,1},Float64}()
                #for i in [ bin(n,ntraits) for n in 0:2^ntraits-1 ] `bin(n, pad)` is deprecated, use `string(n, base=2, pad=pad)
                for i in [ string(n,base=2,pad=ntraits) for n in 0:2^ntraits-1 ]
                    Pi[parse.(Float64, split(i,""))]=0.0
                end
                Pi[ones(ntraits)]=1.0
                Mi.π = Pi
            end
            if Mi.method == "BayesR" && Mi.π == 0.0
                Mi.π = Mi.ntraits == 2 ? annotated_bayesr_mt_default_row() : bayesr_default_pi()
            end
            #(2) marker effect variances
            if Mi.G.val === false
                Mi.genetic_variance.val = checked_covariance(Mi.genetic_variance.val, dimension,
                                                            "Genomic G for $(Mi.name)")
                if Mi.method!="GBLUP"
                    if Mi.method in ["BayesC", "BayesR"] && Mi.annotations !== false && Mi.ntraits == 2
                        genetic2marker(Mi, Mi.annotations.snp_pi)
                    else
                        genetic2marker(Mi,Mi.π)
                    end
                    println()
                    if mme.nModels != 1 || mme.MCMCinfo.RRM != false
                      println("The prior for marker effects covariance matrix is calculated from genetic covariance matrix and Π.")
                      println("The mean of the prior for the marker effects covariance matrix is:")
                      if mme.MCMCinfo.printout_model_info==true
                          Base.print_matrix(stdout,round.(Mi.G.val,digits=6))
                      end
                    else
                      if Mi.method == "BayesR"
                        println("The prior for the BayesR shared marker variance is calculated from the genetic variance and π.")
                        print("The mean of the prior for the shared marker variance is: ")
                      else
                        println("The prior for marker effects variance is calculated from the genetic variance and π.")
                        print("The mean of the prior for the marker effects variance is: ")
                      end
                      print(round.(Mi.G.val,digits=6))
                    end
                    print("\n\n\n")
                elseif Mi.method == "GBLUP"
                    Mi.G.val  = Mi.genetic_variance.val
                end
            end
            # Apply the same validation to explicit and derived marker priors.
            prepare_variance!(Mi.G, dimension, name, T)
            if dimension == 0 && Mi.method in ["BayesA","BayesB","BayesC"] && !(Mi.π isa AbstractVector)
                Mi.π = fill(Float64(Mi.π), Mi.nMarkers)
            end
        end
    end
end

# If genomic G = D .* marker G, the genomic correlation is the marker
# correlation times D[i,j] / sqrt(D[i,i] * D[j,j]). A common sum(2pq)
# cancels in this ratio. The subsequent full covariance check is still
# needed because valid pairwise correlations do not guarantee a PD matrix.
function check_marker_correlation(M::Genotypes, D, i, j)
    G = M.genetic_variance.val
    iszero(G[i, j]) && return nothing
    # Take square roots separately to avoid overflowing the variance product.
    scale(x, y) = x == y ? x : sqrt(x) * sqrt(y)
    limit = D[i, j] / scale(D[i, i], D[j, j])
    requested = G[i, j] / scale(G[i, i], G[j, j])
    # A singular boundary can move several ulps when we sum SNP weights.
    # Keep this tolerance relative so narrow feasible intervals stay usable.
    at_boundary = isapprox(abs(requested), limit; rtol=8 * eps(Float64))
    abs(requested) < limit && !at_boundary && return nothing

    names = M.trait_names
    traits = names isa AbstractVector && length(names) >= j ?
        "$(names[i]) and $(names[j])" : "$i and $j"
    # Keep narrow intervals and differences close to the boundary visible.
    precise = limit < 1e-4 || abs(abs(requested) - limit) < 1e-4
    fmt(x) = precise ? @sprintf("%.12g", x) : @sprintf("%.4f", x)
    note = M.estimatePi ?
        "This restriction applies to prior initialization. When Pi is estimated, the starting interval does not cap posterior genetic correlations." :
        "This interval depends on the fixed mixture probabilities."
    throw(ArgumentError("""
        Incompatible genetic covariance matrix and starting mixture probabilities for multi-trait $(M.method).

          Traits                         $traits
          Provided genetic correlation   $(fmt(requested))
          Allowable genetic correlation  -$(fmt(limit)) < r < $(fmt(limit))
          Implied marker correlation     $(fmt(requested / limit))

        Marker G for $(M.name) is not positive definite with the supplied genetic covariance and starting Pi.

        Possible solutions
          1. Omit G to use default genetic variance estimates and zero initial genetic covariance.
          2. Provide a genetic covariance matrix with a correlation inside the allowable range.
          3. Specify different starting mixture probabilities (Pi) compatible with the genetic covariance.
          4. Supply a marker-effect covariance matrix directly using G_is_marker_variance=true.

        $note"""))
end

function genetic2marker(M::Genotypes, Pi::AbstractDict)
    target = M.genetic_variance.val
    ntraits = size(target, 1)
    isfinite(M.sum2pq) && M.sum2pq > 0 ||
        throw(ArgumentError("Deriving marker covariance for $(M.name) requires a positive, finite sum of 2pq."))

    # The diagonal gives marginal inclusion and each off-diagonal gives joint inclusion.
    inclusion = zeros(ntraits, ntraits)
    for (state, probability) in Pi
        for i in 1:ntraits
            state[i] == 1 || continue
            for j in i:ntraits
                state[j] == 1 && (inclusion[i, j] += probability)
            end
        end
    end
    marker = zeros(ntraits, ntraits)
    for i in 1:ntraits
        inclusion[i, i] > 0 ||
            throw(ArgumentError("Deriving marker variance for $(M.name) requires positive marginal inclusion in Pi for trait $i."))
        marker[i, i] = target[i, i] / (M.sum2pq * inclusion[i, i])
    end
    for i in 1:ntraits, j in (i + 1):ntraits
        if iszero(inclusion[i, j])
            iszero(target[i, j]) ||
                throw(ArgumentError("Nonzero genomic covariance for $(M.name) traits $i and $j is incompatible with zero joint inclusion in Pi."))
            # This covariance is unidentified. Initialize it at zero without constraining later draws.
            continue
        end
        if M.method == "BayesC" && M.ntraits == ntraits
            check_marker_correlation(M, inclusion, i, j)
        end
        marker[i, j] = marker[j, i] = target[i, j] / (M.sum2pq * inclusion[i, j])
    end
    M.G.val = marker
end

function genetic2marker(M::Genotypes, snp_pi::AbstractMatrix{<:Real})
    if M.method == "BayesC" && M.ntraits == 2
        size(snp_pi, 1) == M.nMarkers || error("Annotated multi-trait BayesC snp_pi row count must match nMarkers.")
        size(snp_pi, 2) == 4 || error("Annotated multi-trait BayesC snp_pi must have 4 columns for states 00, 10, 01, 11.")
        allele_freq = vec(Float64.(M.alleleFreq))
        twopq = 2.0 .* allele_freq .* (1.0 .- allele_freq)
        denom = zeros(Float64, 2, 2)
        denom[1, 1] = sum(twopq .* (Float64.(snp_pi[:, 2]) .+ Float64.(snp_pi[:, 4])))
        denom[2, 2] = sum(twopq .* (Float64.(snp_pi[:, 3]) .+ Float64.(snp_pi[:, 4])))
        denom[1, 2] = denom[2, 1] = sum(twopq .* Float64.(snp_pi[:, 4]))
        all(denom .> 0) || error("Annotated multi-trait BayesC implied covariance denominator must be positive.")
        check_marker_correlation(M, denom, 1, 2)
        M.G.val = M.genetic_variance.val ./ denom
        return nothing
    end

    if M.method == "BayesR" && M.ntraits == 2
        states = annotated_bayesr_mt_state_keys()
        size(snp_pi, 1) == M.nMarkers || error("Annotated multi-trait BayesR snp_pi row count must match nMarkers.")
        size(snp_pi, 2) == length(states) || error("Annotated multi-trait BayesR snp_pi must have $(length(states)) columns.")
        allele_freq = vec(Float64.(M.alleleFreq))
        twopq = 2.0 .* allele_freq .* (1.0 .- allele_freq)
        denom = zeros(Float64, 2, 2)

        for (state_idx, state) in enumerate(states)
            scale1 = sqrt(BAYESR_GAMMA[state[1]])
            scale2 = sqrt(BAYESR_GAMMA[state[2]])
            probs = Float64.(snp_pi[:, state_idx])
            denom[1, 1] += sum(twopq .* probs .* scale1^2)
            denom[2, 2] += sum(twopq .* probs .* scale2^2)
            denom[1, 2] += sum(twopq .* probs .* scale1 .* scale2)
        end
        denom[2, 1] = denom[1, 2]
        return set_bayesr_marker_covariance!(M, denom)
    end

    error("Matrix-valued Pi is supported here only for annotated 2-trait BayesC/BayesR.")
end

function set_bayesr_marker_covariance!(M::Genotypes, denom)
    all(denom .> 0) || error(
        "Multi-trait BayesR implied covariance denominator must be positive. " *
        "Deriving marker covariance requires positive starting Pi mass on class pairs active " *
        "in both traits at polymorphic markers. Supply compatible Pi or provide a marker-effect " *
        "covariance matrix directly using G_is_marker_variance=true.")
    check_marker_correlation(M, denom, 1, 2)
    M.G.val = M.genetic_variance.val ./ denom
    return nothing
end

function genetic2marker(M::Genotypes,π::Float64)
    M.G.val = M.genetic_variance.val/((1-π)*M.sum2pq)
end

function genetic2marker(M::Genotypes, π::AbstractVector{<:Real})
    if M.method == "BayesR"
        if M.ntraits == 2
            # Same weighted moments as the marker-specific conversion. A
            # shared mixture lets us sum the allele-frequency weights once.
            bayesr_mt_validate_priors(π, M.nMarkers)
            denom = zeros(2, 2)
            for (prob, (a, b)) in zip(π, ANNOTATED_BAYESR_MT_STATES)
                denom[1, 1] += prob * BAYESR_GAMMA[a]
                denom[2, 2] += prob * BAYESR_GAMMA[b]
                denom[1, 2] += prob * sqrt(BAYESR_GAMMA[a] * BAYESR_GAMMA[b])
            end
            denom[2, 1] = denom[1, 2]
            denom .*= M.sum2pq
            return set_bayesr_marker_covariance!(M, denom)
        end
        length(π) == length(BAYESR_GAMMA) || error("BayesR Pi must have length 4.")
        denom = M.sum2pq * sum(BAYESR_GAMMA .* π)
        denom > 0 || error("BayesR implied variance denominator must be positive.")
        M.G.val = M.genetic_variance.val / denom
        return nothing
    elseif M.method == "BayesC"
        length(π) == M.nMarkers || error("BayesC marker-level Pi must have length $(M.nMarkers).")
        allele_freq = vec(Float64.(M.alleleFreq))
        include_prob = 1 .- clamp.(Float64.(π), 0.0, 1.0)
        denom = sum((2.0 .* allele_freq .* (1.0 .- allele_freq)) .* include_prob)
        denom > 0 || error("BayesC implied variance denominator must be positive.")
        M.G.val = M.genetic_variance.val / denom
        return nothing
    end
    error("Vector-valued Pi is supported here only for BayesC marker-level priors or BayesR class priors.")
end
