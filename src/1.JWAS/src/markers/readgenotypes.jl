"""
DEPRECATED!! Please use get_genotypes()

    add_genotypes(mme::MME,M::Union{AbstractString,Array{Float64,2},Array{Float32,2},Array{Any,2},DataFrames.DataFrame},G=false;
                  header=false,rowID=false,separator=',',
                  center=true,G_is_marker_variance=false,df=4)
* Get marker informtion from a genotype file or an nxp Matrix M of genotypes (Array or DataFrame),
  where n is the number of individuals and p is the number of markers. This file/matrix needs to be column-wise sorted by marker positions.
* **G** is the mean for the prior assigned for the genomic variance with degree of freedom **df**, defaulting to 4.0.
  If **G** is not provided, a value is calculated from responses (phenotypes)
* If a text file is provided, the file format should be:
  * ```
    Animal,marker1,marker2,marker3,marker4,marker5
    S1,1,0,1,1,1
    D1,2,0,2,2,1
    O1,1,2,0,1,0
    O3,0,0,2,1,1
    ```
* If an nxp Matrix of genotypes (Array or DataFrame) is provided, where n is the number of individuals and p is the number of markers,
  * This matrix needs to be column-wise sorted by marker positions.
  * rowID is a vector of individual IDs, e.g.,rowID=[\"a1\",\"b2\",\"c1\"]; if it is omitted, IDs will be set to 1:n
  * header is a header vector such as ["id"; "mrk1"; "mrk2";...;"mrkp"]. If omitted, marker names will be set to 1:p
"""
function add_genotypes(mme::MME,M::Union{AbstractString,Array{Float64,2},Array{Float32,2},Array{Any,2},DataFrames.DataFrame},G=false;
                       header=true,rowID=false,separator=',',
                       center=true,G_is_marker_variance=false,df=4)
    if G != false && size(G,1) != mme.nModels
        error("The covariance matrix is not a ",mme.nModels," by ",mme.nModels," matrix.")
    end
    genotypei   = get_genotypes(M,G,
                            header = header,rowID = rowID,separator = separator,
                            center = center,G_is_marker_variance = G_is_marker_variance,df = df)
    genotypei.ntraits = mme.nModels
    genotypei.trait_names = string.(mme.lhsVec)
    if mme.nModels != 1
      genotypei.G.df = genotypei.G.df + mme.nModels
    end
    genotypes = []
    push!(genotypes,genotypei)
    mme.M = genotypes
    if mme.nModels == 1 #?move to set_marker_hyperparameters_variances_and_pi?
        mme.M[1].G.df = Float32(df)
    else
        νG0   = Float32(df) + mme.nModels
        mme.M[1].G.df = νG0 #final df for inverse wishart
    end
end
################################################################################
#
# convert genotype file or matrix to struct Genotypes in MME
#
################################################################################
#1)load genotypes from a text file (1st column: individual IDs; 1st row: marker IDs (optional))
#2)load genotypes from DataFrames (1st column: individual IDs; optional: marker IDs (can be provided as the header))
#3)load genotypes from Array (User-provided Individual IDs and marker IDs are not allowed, defaulting to 1,2,3...)
function validate_annotations_input(annotations, nmarkers::Integer, method)
    if annotations === false
        return false
    end
    if !(method in ("BayesC", "BayesR"))
        error("annotations are only supported with method=\"BayesC\" or method=\"BayesR\".")
    end
    if !(annotations isa AbstractMatrix{<:Real})
        error("annotations must be a numeric matrix with one row per marker.")
    end
    if size(annotations, 1) != nmarkers
        error("annotations rows ($(size(annotations, 1))) must match the number of raw markers ($nmarkers).")
    end
    return annotations
end

# A dense row view costs only the index vector. Preserve CSC indexing for
# sparse inputs so subsequent feature scans can skip implicit zeros.
retained_annotations(A, rows) = view(A, rows, :)
retained_annotations(A::SparseMatrixCSC, rows) = A[rows, :]

function bayesr_annotation_probabilities(π::AbstractVector{<:Real})
    length(π) == 4 || error("BayesR Pi must have length 4.")
    total_nonzero = π[2] + π[3] + π[4]
    total_larger = π[3] + π[4]
    total_nonzero > 0 || error("Annotated BayesR requires positive nonzero prior mass.")
    total_larger > 0 || error("Annotated BayesR requires positive prior mass in classes 3 or 4.")
    p1 = total_nonzero
    p2 = total_larger / total_nonzero
    p3 = π[4] / total_larger
    0.0 < p1 < 1.0 || error("Annotated BayesR requires 0 < Pr(delta > 1) < 1. Adjust Pi so the zero-vs-nonzero split is nondegenerate.")
    0.0 < p2 < 1.0 || error("Annotated BayesR requires 0 < Pr(delta > 2 | delta > 1) < 1. Adjust Pi so classes 2 versus 3/4 are both represented.")
    0.0 < p3 < 1.0 || error("Annotated BayesR requires 0 < Pr(delta > 3 | delta > 2) < 1. Adjust Pi so classes 3 and 4 are both represented.")
    return p1, p2, p3
end

copy_pi_input(Pi) = (Pi isa AbstractArray || Pi isa AbstractDict) ? copy(Pi) : Pi

function annotation_starting_pi(annotation_matrix, method, Pi, nmarkers::Integer)
    if annotation_matrix === false || method != "BayesC"
        return copy_pi_input(Pi)
    end
    if Pi isa AbstractDict
        # Keep joint Pi dictionaries intact here. Multi-trait annotated BayesC
        # cannot finalize its annotation state until build_model supplies ntraits.
        return copy_pi_input(Pi)
    end
    if Pi isa AbstractVector
        length(Pi) == nmarkers || error("Annotated BayesC starting Pi vector length $(length(Pi)) must match the number of markers ($nmarkers).")
        return collect(Float64, Pi)
    end
    return fill(Float64(Pi), nmarkers)
end

function setup_marker_probabilities!(geno, annotations, Pi, annotation_storage, shuffle_annotations, probit=nothing)
    geno.pi_omitted = Pi === nothing
    if Pi === nothing
        Pi = initial_marker_pi(geno.method, 1, nothing)
    end
    geno.π = annotation_starting_pi(annotations, geno.method, Pi, geno.nMarkers)
    geno.annotation_start_pi = annotations === false ? false : copy_pi_input(geno.π)
    geno.annotations = build_marker_annotations(annotations, geno.method, geno.π; annotation_storage, shuffle_annotations, probit)
    return nothing
end

function build_marker_annotations(annotations, method, Pi; annotation_storage=:auto, shuffle_annotations=false, probit=nothing)
    if annotations === false
        return false
    end
    validate_annotation_design(annotations)
    design_matrix = annotation_storage === :auto ? HybridAnnotationDesign(annotations) : dense_annotation_design(annotations)
    if method == "BayesR"
        if (Pi isa Real && iszero(Pi)) || (Pi isa AbstractVector && length(Pi) == 4)
            return bayesr_single_trait_annotations(design_matrix, Pi; shuffle_annotations)
        end
        Pi isa AbstractVector && length(Pi) == length(ANNOTATED_BAYESR_MT_STATES) ||
            throw(ArgumentError("Annotated BayesR Pi must be a vector of length 4 for one trait or 16 for two traits."))
        all(p -> p isa Real && isfinite(p) && 0 <= p <= 1, Pi) ||
            throw(ArgumentError("Two-trait annotated BayesR Pi probabilities must be finite and in [0, 1]."))
        isapprox(sum(Float64, Pi), 1.0; atol=1e-8) ||
            throw(ArgumentError("Two-trait annotated BayesR Pi probabilities must sum to one."))
    end
    # Defer the joint probability matrix until build_model knows the trait count.
    return MarkerAnnotations(design_matrix; shuffle_annotations, probit)
end

function bayesr_single_trait_annotations(design_matrix, Pi; shuffle_annotations=false)
    π = Pi == 0.0 ? bayesr_default_pi() : collect(Float64, Pi)
    branches = bayesr_annotation_probabilities(π)
    return nested_marker_annotations(design_matrix, branches, π; shuffle_annotations)
end

function normalize_annotation_estimatePi(annotation_matrix, estimatePi, method)
    if annotation_matrix !== false && estimatePi == false
        @warn "estimatePi=false is ignored when annotations are provided; Annotated $method requires estimatePi=true."
        return true
    end
    return estimatePi
end

"""
    get_genotypes(file::Union{AbstractString,Array{Float64,2},Array{Float32,2},Array{Int64,2}, Array{Int32,2}, Array{Any,2}, DataFrames.DataFrame}, G = false;
                  ## method:
                  method = "BayesC", Pi = nothing, estimatePi = true,
                  ## variance:
                  G_is_marker_variance = false, df = 4.0,
                  estimate_variance=true, estimate_scale=false,
                  constraint = false, #for multi-trait only, constraint=true means no genetic covariance among traits
                  ## format:
                  separator=',',header=true,
                  ## quality control:
                  quality_control=true, MAF = 0.01, missing_value = 9.0,
                  ## others:
                  center=true,starting_value=false,
                  annotations=false, annotation_storage=:auto, shuffle_annotations=false,
                  copy_genotypes=true,
                  storage=:dense)
* Get marker informtion from a genotype file/matrix. This file needs to be column-wise sorted by marker positions.
* If `a text file` is provided, the file format should be:
```
Animal,marker1,marker2,marker3,marker4,marker5
S1,1,0,1,1,1
D1,2,0,2,2,1
O1,1,2,0,1,0
O3,0,0,2,1,1
```
* If `a DataFrame` is provided, where n is the number of individuals and p is the number of markers,
    * This matrix needs to be column-wise sorted by marker positions.
    * The first column in the DataFrame should be individual IDs
    * The marker IDs can be provided as the header of the DataFrame. If omitted, marker IDs will be set to 1,2,3...
* If `an nxp Matrix` of genotypes (Array) is provided, where n is the number of individuals and p is the number of markers,
    * This matrix needs to be column-wise sorted by marker positions.
    * Individual IDs will be set to 1:n; 
    * Marker IDs will be set to 1:p
* If `quality_control`=true, defaulting to `true`,
    * Missing genotypes should be denoted as `9`, and will be replaced by column means. Users can also impute missing genotypes before the analysis.
    * Minor allele frequency `MAF` threshold, defaulting to `0.01`, is uesd, and fixed loci are removed.
* **G** is the mean for the prior assigned for the genomic variance with degree of freedom **df**, defaulting to 4.0.
  If **G** is not provided, a value is calculated from responses (phenotypes).
* Available marker `method` values are "RR-BLUP", "BayesA", "BayesB", "BayesC", "BayesR", "BayesL" (Bayesian lasso), and "GBLUP".
* For BayesL, `estimate_variance=false` fixes the global marker variance or covariance matrix.
  JWAS still samples the local shrinkage scale of each SNP.
* Estimated marker variances require finite `df > 2` for a single trait or a diagonal
  constraint, and `df > 1` for joint covariance estimation.
* Omit `Pi` for 5% starting inclusion per trait in BayesC and BayesR. Joint models
  start with 75% inclusion on a second trait given inclusion on the first.
  BayesC uses exclusion probability `0.95` for one trait and a dictionary of
  inclusion patterns for multiple traits. For two traits the probabilities
  for (00, 10, 01, 11) are (0.9375, 0.0125, 0.0125, 0.0375).
  Explicit `Pi=0.0` retains the all-included BayesC start.
  Single-trait BayesR defaults to `[0.95, 0.03, 0.015, 0.005]` in order of
  increasing effect variance. Two-trait BayesR splits the nonzero probability
  on each trait over small, medium and large classes in proportions 0.6, 0.3, 0.1.
  With or without annotations it accepts a joint 16-element vector, ordered as (1,1),
  (2:4,1), (1,2:4), then (i,j) for i in 2:4 and j in 2:4 with j varying fastest.
  Class 1 denotes a zero effect. Use dense genotypes for two-trait BayesR.
  Annotated two-trait BayesR uses the supplied probabilities directly for
  covariance conversion and the first marker sweep. The seven probit intercepts
  use the joint inclusion patterns and each trait's marginal class probabilities.
  Subsequent sweeps use the fitted annotation model, which need not reproduce
  every dependence in the supplied class pairs. A four-element vector is
  specific to one trait and leaves the two-trait annotated default in place.
  For unannotated BayesC or BayesR, set
  `estimatePi=false` to fix the supplied probabilities. With `estimatePi=true` (the default), declared
  states with zero starting probability can acquire positive probability.
* With an unannotated joint BayesC `Pi` and `G_is_marker_variance=false`, every trait needs
  positive marginal inclusion. If a pair has zero joint inclusion, its genomic
  covariance must be zero. JWAS initializes that marker covariance at zero and
  still checks the full matrix for positive definiteness. This initialization
  places no restriction on subsequent covariance draws. Supply a valid marker
  covariance directly with `G_is_marker_variance=true` to choose a different value.
* Supply `starting_value` in retained marker order, one full set of markers per
  trait. Values must be finite at the sampler precision and compatible with
  the starting inclusion probabilities. The default marker effects are zero.
* Scale parameter for prior of marker effect variance is estimated if `estimate_scale` = true, defaulting to `false`.
* `annotations` enables annotation-aware BayesC/BayesR. Supply a numeric matrix with one row per raw marker; JWAS prepends an intercept column internally after marker QC/filtering.
  `get_genotypes` validates and stores this raw annotation information. If a method's annotation prior depends on the eventual number of traits
  (for example annotated multi-trait BayesC), JWAS finalizes that method-specific internal state later in `build_model()`.
* `annotation_storage=:auto` stores binary annotations as indices, numeric columns with at most 25%
  nonzeros as sparse values, and the rest as dense Float64 columns. Use `:dense` for an explicit
  Float64 design including the intercept. This setting is independent of genotype `storage`.
* `annotation_sampler=BayesCProbit()` gives the binary probit intercept a standard
  Normal prior and estimates the common slope variance. The default variance
  prior is inverse-gamma(1, 1) for ordinary fits. With `better_mixing=true`
  this configuration is automatic and uses inverse-gamma(3, 0.08).
  Otherwise omitting the configuration keeps the legacy model.
  See [`BayesCProbit`](@ref) for explicit overrides.
* `shuffle_annotations=true` permutes the slopes for coordinate updates after
  sampling the intercept. Joint slope updates ignore this option. Output stays
  in input order.
* For unconstrained multi-trait BayesC, sampler `:I` is the default and changes one trait's inclusion
  indicator at a time. It requires that the states with positive probability be reachable from one another
  by such changes. Use `:auto` to select sampler `:II` when this condition fails, or `:II` to always
  draw the joint state in one step.
* `storage=:dense` (default) loads the genotype matrix into memory.
  For `storage=:packed`, pass the file prefix created by `prepare_packed_genotypes`.
  JWAS reads two-bit genotypes from disk in groups and the operating system manages
  file caching. The original spelling `storage=:stream` uses the same reader.

* `copy_genotypes=true` (default) preserves the supplied matrix and converts its
  entries to `Float32` or, with `double_precision=true`, to `Float64`. To reuse a
  writable matrix of the matching precision, set `copy_genotypes=false`.
  Imputation and centering can then change your matrix and any file backing it.
  Marker filtering and relationship matrix construction may still allocate a
  replacement. This option has no effect on file, DataFrame or packed inputs.

"""
function get_genotypes(file::Union{AbstractString,Array{Float64,2},Array{Float32,2},Array{Int64,2}, Array{Int32,2}, Array{Any,2}, DataFrames.DataFrame}, G = false;
                       ## method:
                       method = "BayesC", Pi = nothing, estimatePi = true,
                       ## variance:
                       G_is_marker_variance = false, df = 4.0,
                       estimate_variance = true, estimate_scale = false,
                       constraint = false, #for multi-trait only, constraint=true means no genetic covariance among traits
                       ## format:
                       separator = ',', header = true, double_precision = false,
                       ## quality control:
                       quality_control = true, MAF = 0.01, missing_value = 9.0,
                       ## others:
                       center = true, starting_value = false,
                       annotations = false,
                       annotation_storage::Symbol = :auto,
                       shuffle_annotations::Bool = false,
                       annotation_sampler::Union{Nothing,BayesCProbit} = nothing,
                       multi_trait_sampler::Symbol = :I,
                       copy_genotypes::Bool = true,
                       storage::Symbol = :dense)
    if !isnothing(annotation_sampler)
        method == "BayesC" && annotations !== false && estimatePi === true ||
            throw(ArgumentError("BayesCProbit requires annotated BayesC with estimatePi=true."))
        if !isnothing(Pi)
            valid_pi(p) = p isa Real && isfinite(p) && 0 <= p <= 1
            (Pi isa AbstractVector ? all(valid_pi, Pi) : valid_pi(Pi)) ||
                throw(ArgumentError("BayesCProbit needs finite starting Pi probabilities in [0,1]."))
        end
        if annotation_sampler.sampler in (:auto,:slice,:mean)
            annotations isa AbstractMatrix && all(x -> x == 0 || x == 1, annotations) ||
                throw(ArgumentError("The grouped sampler requires binary annotations."))
        end
    end
    annotation_storage in (:auto, :dense) ||
        throw(ArgumentError("annotation_storage must be :auto or :dense."))
    if G !== false
        dimension = G isa AbstractMatrix ? size(G, 1) : 0
        G = checked_covariance(G, dimension, G_is_marker_variance ? "Marker G" : "Genomic G")
    end
    df isa Real && !(df isa Bool) || throw(ArgumentError("G df must be a real number."))
    df = Float64(df)
    if !(multi_trait_sampler in (:auto, :I, :II))
        error("multi_trait_sampler must be one of :auto, :I, or :II.")
    end
    if !(storage in (:dense, :packed, :stream))
        error("storage must be :dense or :packed (alias :stream).")
    end

    if storage in (:packed, :stream)
        if !(typeof(file) <: AbstractString)
            error("storage=:packed requires a file path or prefix produced by prepare_packed_genotypes.")
        end
        if method == "GBLUP"
            error("storage=:packed does not support GBLUP.")
        end
        if double_precision == true
            error("storage=:packed supports Float32 only (double_precision=false).")
        end

        backend = load_streaming_backend(file)
        if annotations !== false && !backend.has_raw_marker_mapping
            error("Annotated packed genotypes require an original marker mapping. Rebuild the files with prepare_packed_genotypes.")
        end
        annotation_matrix = validate_annotations_input(annotations, backend.nMarkersAll, method)
        if annotation_matrix !== false && backend.selected_marker_indices != axes(annotation_matrix, 1)
            annotation_matrix = retained_annotations(annotation_matrix, backend.selected_marker_indices)
        end
        estimatePi = normalize_annotation_estimatePi(annotation_matrix, estimatePi, method)
        if center != backend.centered
            printstyled("The argument center=$center is ignored for storage=:packed. Backend metadata centered=$(backend.centered) is used.\n",
                        bold=false,color=:green)
        end

        obsID_stream = map(x->(x::AbstractString),backend.obsID)
        markerID_stream = map(x->(x::AbstractString),backend.markerID)
        allele_freq_stream = reshape(copy(backend.allele_freq),1,:)
        genotypes = Genotypes(obsID_stream,markerID_stream,backend.nObs,backend.nMarkers,
                              allele_freq_stream,backend.sum2pq,backend.centered,
                              zeros(Float32,backend.nObs,0),false)
        # Preserve the internal tag used by existing models and callers.
        genotypes.storage_mode = :stream
        genotypes.stream_backend = backend

        genotypes.G                = Variance(G_is_marker_variance ? G : false, df,false,estimate_variance,estimate_scale,constraint)
        genotypes.genetic_variance = Variance(G_is_marker_variance ? false : G, df,false,estimate_variance,estimate_scale,constraint)
        genotypes.method     = method
        genotypes.estimatePi = estimatePi
        setup_marker_probabilities!(genotypes, annotation_matrix, Pi, annotation_storage, shuffle_annotations, annotation_sampler)
        genotypes.multi_trait_sampler = multi_trait_sampler

        println("Genotype information:")
        println("#markers: ",backend.nMarkers,"; #individuals: ",backend.nObs," (storage=:packed, 2-bit file, OS-managed caching)")

        if starting_value !== false
            printstyled("Starting values are provided for marker efffects. The order of starting values should be\n",
            "markers for each traits (all markers for trait 1 then all markers for trait 2...)\n",bold=false,color=:green)
            nsol = backend.nMarkers
            if length(starting_value)%nsol != 0
                error("length of starting values is wrong.")
            end
            genotypes.α = starting_value
        end
        return genotypes
    end

    #Define data precision
    data_type = double_precision ? Float64 : Float32 #works for both genotypes and GRM
    #Read the genotype file
    if typeof(file) <: AbstractString  #string (path to a file)
        #print info about the file format
        printstyled("The delimiter in ", split(file, ['/', '\\'])[end], " is \'", separator, "\'. ", bold=false, color=:green)
        printstyled("The header (marker IDs) is ", (header ? "provided" : "not provided"), " in ", split(file, ['/', '\\'])[end], ".\n", bold=false, color=:green)
        markerID, nmarkers = _header_marker_ids(file, separator, header)
        #set type for each column
        ncol = nmarkers + 1
        etv  = Array{DataType}(undef, ncol)
        fill!(etv, data_type)
        etv[1] = String #individual ID
        #read a large genotype file
        data      = CSV.read(file,DataFrame,types=etv,delim = separator,header=false,skipto=(header==true ? 2 : 1))
        obsID     = map(string,data[!,1])
        genotypes = map(data_type, Matrix(data[!,2:end]))
        #clean memory
        #data = nothing
        #GC.gc()
        #Note: why we choose to use `genotypes = Matrix(data[!,2:end])` due to limitation of DataFrames.jl
         #- cannot use `genotypes=@view data[!,2:end]` because the view will be copied as a new DataFrame in QC: `genotypes = genotypes[:,select]`
         #- cannot use `select!(genotypes, Not(1))` to simply delete the 1st column of obsID from the DataFrame, because genotypes must be a Matrix used for matrix multiplication (e.g. EBV += Mi.output_genotypes*Mi.α[traiti]).
    elseif typeof(file) == DataFrames.DataFrame #Datafarme
        println("The first column in the dataframe should be individual IDs.")
        println("The remaining columns are markers with the data type Number.")
        if header == true
            markerID = names(file)[2:end]
        else
            markerID = string.(1:(size(file,2)-1))
            printstyled("The marker IDs are set to 1,2,...,#markers\n",bold=true)
        end
        obsID     = map(string,file[!,1])
        genotypes = map(data_type, Matrix(file[!,2:end]))
    elseif typeof(file) <: Union{Array{Float64,2}, Array{Float32,2}, Array{Int64,2}, Array{Int32,2}, Array{Any,2}} #Array (Matrix)
        println("The input data is a genotype matrix, without individual IDs and marker IDs.")
        markerID  = string.(1:size(file,2))
        printstyled("The marker IDs are set to 1,2,...,#markers\n",bold=true)
        obsID     = map(string,string.(1:size(file,1)))
        printstyled("The individual IDs is set to 1,2,...,#observations\n",bold=true)
        if copy_genotypes
            genotypes = Matrix{data_type}(file)
        else
            eltype(file) === data_type ||
                error("copy_genotypes=false requires matrix element type $data_type when double_precision=$double_precision; received $(eltype(file)). Set copy_genotypes=true to allow conversion.")
            genotypes = file
            printstyled("JWAS is adopting the supplied genotype matrix without copying it; preprocessing may mutate the caller's matrix.\n", bold=true, color=:yellow)
        end
    else
        error("The data type is not supported.")
    end
    annotation_matrix = validate_annotations_input(annotations, length(markerID), method)
    estimatePi = normalize_annotation_estimatePi(annotation_matrix, estimatePi, method)

    isGRM = false
    if method == "GBLUP" #fix and check some parameters in GBLUP
        if issymmetric(genotypes) #a kernel / relationship matrix is provided
            center = false
            quality_control = false
            isGRM = true
            println("A genomic relationship matrix is provided (instead of a genotype covariate matrix).")
        end
        if G_is_marker_variance == true
            error("Genetic variance is required.")
        end
        if starting_value !== false
            error("starting values are not supported for GBLUP now.")
        end
    end

    #preliminary summary of genotype
    nObs,nMarkers = size(genotypes)       #number of individuals and molecular markers

    #Naive Quality Control 1, replace missing values with column means
    if quality_control == true
        for genoi in eachcol(genotypes)
            missing_obs        = findall(x->x==float(missing_value),genoi)
            nonmissing_obs     = deleteat!(collect(1:nObs),missing_obs)
            genoi[missing_obs] .= mean(genoi[nonmissing_obs])
            if findfirst(x->(x>2.0||x<0.0),genoi) != nothing #issue71, genotype score
                @warn "genotype scores out of the range 0 to 2 are found."
            end
        end
        printstyled("Missing values ($missing_value) are replaced by column means.\n",bold=true)
    end

    markerMeans   = center==true ? center!(genotypes) : mean(genotypes,dims=1) #centering genotypes or not
    p             = markerMeans/data_type(2.0)       #allele frequency

    #Naive Quality Control 2, minor allel frequency & fixed loci
    if quality_control == true
         select1   = MAF .< vec(p) .< 1-MAF
         select2   = vec(var(genotypes,dims=1)) .!= 0
         select    = select1 .& select2
         if !all(select)
             genotypes = genotypes[:,select]
         end
         p         = p[:,select]
         markerID  = markerID[select]
         if annotation_matrix !== false && !all(select)
             annotation_matrix = retained_annotations(annotation_matrix, findall(select))
         end
         printstyled("$(sum(1 .- select)) loci which are fixed or have minor allele frequency < $MAF are removed.\n",bold=true)
    end
    nObs,nMarkers = size(genotypes)       #number of individuals and molecular markers
    sum2pq        = (2*p*(1 .- p)')[1,1]  #∑2pq

    #a kernel / relationship matrix or genotypes are provided in GBLUP
    if method == "GBLUP"
        if !isGRM #calculate the relationship matrix from the genotype covariate matrix
            genotypes  = genotypes ./ sqrt.(2*p.*(1 .- p))
            genotypes  = (genotypes*genotypes'+ I*data_type(0.00001))/nMarkers
            println("A genomic relationship matrix is computed from genotypes.")
            isGRM  = true
        end
        add_small_value_count = 0
        while isposdef(genotypes) == false
            println("The relationship matrix is not positive definite. A very small number is added to the diagonal.")
            genotypes = genotypes + I*data_type(0.00001)
            add_small_value_count += 1
            if add_small_value_count > 10
                error("Please provide a positive-definite relationship matrix.")
            end
        end
    end

    genotypes     = Genotypes(obsID,markerID,nObs,nMarkers,p,sum2pq,center,genotypes,isGRM)

    genotypes.G                = Variance(G_is_marker_variance ? G : false, df,false,estimate_variance,estimate_scale,constraint) 
    genotypes.genetic_variance = Variance(G_is_marker_variance ? false : G, df,false,estimate_variance,estimate_scale,constraint) 
    
    genotypes.method     = method
    genotypes.estimatePi = estimatePi
    setup_marker_probabilities!(genotypes, annotation_matrix, Pi, annotation_storage, shuffle_annotations, annotation_sampler)
    genotypes.multi_trait_sampler = multi_trait_sampler

    println("Genotype information:")
    println("#markers: ",(isGRM ? 0 : size(genotypes.genotypes,2)),"; #individuals: ",size(genotypes.genotypes,1)," (storage=:dense)")

    #starting values for marker effects
    if starting_value !== false
        printstyled("Starting values are provided for marker efffects. The order of starting values should be\n",
        "markers for each traits (all markers for trait 1 then all markers for trait 2...)\n",bold=false,color=:green)
        nsol = (method != "GBLUP" ? nMarkers : nObs)
        if length(starting_value)%nsol != 0 #work for both single and multiple traits
            error("length of starting values is wrong.")
        end
        genotypes.α = starting_value
    end
    return genotypes
end
