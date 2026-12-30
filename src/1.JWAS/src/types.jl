################################################################################
# model__equations = "y1 = A + B
#                     y2 = A + B + A*B"
#
# the class ModelTerm is shown below for one term in model_equations, such as
# terms: y1:A, y1:B, y2:A, y2:B, y2:A*B
#
################################################################################
mutable struct ModelTerm
    iModel::Int64                  # 1st (1) or 2nd (2) model_equation
    iTrait::AbstractString         # trait 1 ("y1") or trait 2 ("y2") (trait name)
                                   # | trmStr  | nFactors  | factors |
                                   # |---------|-----------|---------|
    trmStr::AbstractString         # | "y1:A"  |     1     | :A      |
    nFactors::Int64                # | "y2:A"  |     1     | :A      |
    factors::Array{Symbol,1}       # | "y1:A*B"|     2     | :A,:B   |

                                                     #DATA             |          str               |     val       |
                                                     #                :|----------------------------|---------------|
    data::Array{AbstractString,1}                    #covariate^2     :|["A x B", "A X B", ...]     | df[:A].*df[:B]|
    val::Union{Array{Float64,1},Array{Float32,1}}    #factor^2        :|["A1 x B1", "A2 X B2", ...] | [1.0,1.0,...] |
                                                     #factor*covariate:|["A1 x B","A2 X B", ...]    | 1.0.*df[:B]   |

                                   #OUTPUT           | nLevels |     names        |
                                   #                 |---------|------------------|
    nLevels::Int64                 #covariate   :    | 1       | "A"              |
    names::Array{Any,1}            #factor      :    | nLevels | "A1", "A2", ...  |
                                   #animal (ped):    | nAnimals| ids              |
                                   #animal(ped)*age: | nAnimals| "A1*age","A2*age"|
                                   #factor*covariate:| nLevels | "A1*age","A2*age"|

    startPos::Int64                         #start postion for this term in incidence matrix
    X                                       #incidence matrix

    random_type::String

    function ModelTerm(trmStr,m,traitname)
        iModel    = m
        trmStr    = strip(trmStr)
        traitname = strip(traitname)
        factorVec = split(trmStr,"*")
        nFactors  = length(factorVec)
        factors   = [Symbol(strip(f)) for f in factorVec]
        trmStr    = traitname*":"*trmStr
        new(iModel,traitname,trmStr,nFactors,factors,[],zeros(1),0,[],0,false,"fixed")
    end
end

################################################################################
# struct for variance/covariance
# e.g. Variance(1.5,4.0,1.3, true, false, true)
# - marker effect variances (??locus-specific variance: how to reduce memory)
# - residual variances
# - variance for non-genetic effects 
################################################################################
mutable struct Variance
    val::Union{AbstractFloat, AbstractArray, Bool}   #value of the variance, e.g., single-trait: 1.5, two-trait: [1.3 0.4; 0.4 0.8]
    df::Union{AbstractFloat,Bool}                    #degrees of freedom, e.g., 4.0
    scale::Union{AbstractFloat, AbstractArray, Bool} #scale, e.g., single-trait: 1.0, two-trait: [1.0 0; 0 1.0]

    estimate_variance::Bool  #estimate_variance=true means estimate variance at each MCMC iteration
    estimate_scale::Bool     #estimate_scale=true means estimate scale at each MCMC iteration
    constraint::Bool        #constraint=true means in multi-trait analysis, covariance is zero
end



################################################################################
#A class for residual covariance matrix for all observations of size (nob*nModel)
#where Ri is modified based on missing pattern (number of Ri= 2^ntraits-1)
#It allows using the same incidence matrix X for all traits in multi-trait analyses
#In JWAS, ONLY used when residual variance is constant
#or missing phenotypes are not imputed at each step of MCMC (no marker effects).
################################################################################
mutable struct ResVar
    R0::Union{Array{Float64,2},Array{Float32,2}}
    RiDict::Dict{BitArray{1},Union{Array{Float64,2},Array{Float32,2}}}
end

################################################################################
#General (including i.i.d.) random effects
#Assume independence:cov(1:A,1:B)=0 unless A.names == B.names, e.g.pedigree(pedTrmVec)
#single-trait e.g. termarray: [ModelTerm(1:A)]
#multi-trait  e.g. termarray: [ModelTerm(1:A), ModelTerm(2:A)]
################################################################################
mutable struct RandomEffect   #Better to be a dict? key: term_array::Array{AbstractString,1}??
    term_array::Array{AbstractString,1}
    prior_mean           # covariance before inversion at the selected precision
    Gi     #covariance matrix (multi-trait) #the "Variance" object
    GiOld  #specific for lambda version of MME (single-trait) #Variance.val has type ::Array{Float64,2}
    GiNew  #specific for lambda version of MME (single-trait) #Variance.val has type ::Array{Float64,2}
    # df::AbstractFloat
    # scale #::Array{Float64,2}
    Vinv # 0, identity matrix
    names #[] General IDs and Vinv matrix (order is important now)(modelterm.names)
    randomType::String
end

mutable struct Genotypes
  name                            #name for this category, eg. "geno1"
  trait_names                     #names for the corresponding traits, eg.["y1","y2"]

  obsID::Array{AbstractString,1}  #row ID for (imputed) genotyped and phenotyped inds (finally)
  markerID
  nObs::Int64                     #length of obsID
  nMarkers::Int64
  alleleFreq
  sum2pq::AbstractFloat
  centered::Bool
  genotypes::AbstractMatrix{<:AbstractFloat}
  nLoci             #number of markers included in the model
  ntraits           #number of traits included in the model

  genetic_variance  #genetic variance, type: Variance struct
  G       #marker effect variance; the "Variance" object, for Variance.val: ST->Float64;MT->Array{Float64,2}
#   scale             #scale parameter for marker effect variance (G)
#   df                #degree of freedom

  method            #prior for marker effects (Bayesian ALphabet, GBLUP ...)
  estimatePi
  pi_omitted::Bool  # distinguish the model-dependent default from explicit Pi=0
#   estimate_variance
#   estimate_scale

  mArray            #a collection of matrices used in Bayesian Alphabet
  mRinvArray        #a collection of matrices used in Bayesian Alphabet
  mpRinvm           #a collection of matrices used in Bayesian Alphabet
  mΦΦArray          # a collection of matrices used in RRM
  MArray            #a collection of matrices used in Bayesian Alphabet (rhs approach)
  MRinvArray        #a collection of matrices used in Bayesian Alphabet (rhs approach)
  MpRinvM           #a collection of matrices used in Bayesian Alphabet (rhs approach)
  D                 #eigen values used in GBLUP
  gammaArray        #array used in Bayesian LASSO

  α                 #array of current MCMC samples
  β
  δ
  π

  # Posterior *2 fields store central second moments (population variances).
  meanAlpha
  meanAlpha2
  meanDelta
  meanDeltaClass
  mean_pi
  mean_pi2
  meanVara
  meanVara2
  meanScaleVara
  meanScaleVara2

  output_genotypes #output genotypes
  storage_mode::Symbol # :dense (default) or :stream
  stream_backend  # backend object for storage_mode=:stream

  isGRM  #whether genotypes or relationship matirx is provided
  annotation_start_pi
  annotations
  multi_trait_sampler::Symbol

  Genotypes(a1,a2,a3,a4,a5,a6,a7,a8,a9)=new(false,false,
                                         a1,a2,a3,a4,a5,a6,a7,a8,a4,false,
                                         Variance(false,false,false,true,false,false),Variance(false,false,false,true,false,false), #false,false,
                                         false,true,false,
                                         false,false,false,false,false,false,false,false,false,
                                         false,false,false,false,
                                         false,false,false,false,false,false,false,false,false,false,
                                         false,:dense,false,a9,false,false,:I)
end

mutable struct MarkerAnnotations
    design_matrix
    coefficients
    mean_coefficients
    mean_coefficients2  # posterior variance
    variance
    liability
    mu
    thresholds
    lower_bound
    upper_bound
    shuffle_annotations::Bool
    order::Vector{Int}
    work::AnnotationWorkspace
    nsteps::Int
    nclasses::Int
    snp_pi

    function MarkerAnnotations(design_matrix::AbstractMatrix;
                               shuffle_annotations::Bool=false,
                               variance::Real=1.0,
                               nsteps::Integer=1,
                               nclasses::Integer=2,
                               coefficients=nothing,
                               snp_pi=nothing,
                               probit::Union{Nothing,BayesCProbit}=nothing)
        # get_genotypes has already assembled the design with an intercept.
        # It is read-only across chains, unlike the latent variables below.
        matrix = design_matrix isa HybridAnnotationDesign ? design_matrix : convert(Matrix{Float64}, design_matrix)
        nrows, ncols = size(matrix)
        coeffs = coefficients === nothing ? (nsteps == 1 ? zeros(Float64, ncols) : zeros(Float64, ncols, nsteps)) : coefficients
        mean_coeffs, mean_coeffs2 = _posterior_moments(coeffs)
        thresholds = nsteps == 1 ? Float64[-Inf, 0.0, Inf] : [Float64[-Inf, 0.0, Inf] for _ in 1:nsteps]
        if !isnothing(probit) && !isnothing(probit.slope_sd)
            variance = abs2(probit.slope_sd)
        end
        step_variance = nsteps == 1 ? Float64(variance) : fill(Float64(variance), nsteps)
        liabilities = nsteps == 1 ? zeros(Float64, nrows) : zeros(Float64, nrows, nsteps)
        mu = zero(liabilities)
        lower = nsteps == 1 ? fill(-Inf, nrows) : fill(-Inf, nrows, nsteps)
        upper = nsteps == 1 ? fill(Inf, nrows) : fill(Inf, nrows, nsteps)
        class_priors = snp_pi === nothing ? false : snp_pi
        state = new(matrix,
            coeffs,
            mean_coeffs,
            mean_coeffs2,
            step_variance,
            liabilities,
            mu,
            thresholds,
            lower,
            upper,
            shuffle_annotations,
            collect(2:ncols),
            AnnotationWorkspace(),
            nsteps,
            nclasses,
            class_priors)
        return isnothing(probit) ? state : ProbitAnnotations(state, probit, nothing)
    end
end

# A configured sampler owns its extra state. In particular, do not add fields
# to the v3.6 MarkerAnnotations record used by ordinary and serialized models.
mutable struct ProbitAnnotations
    state::MarkerAnnotations
    probit::BayesCProbit
    groups::Union{Nothing,ProbitGroups}
end
function Base.getproperty(a::ProbitAnnotations, k::Symbol)
    k in (:state, :probit, :groups) && return getfield(a, k)
    return getproperty(getfield(a, :state), k)
end
function Base.setproperty!(a::ProbitAnnotations, k::Symbol, value)
    k in (:state, :probit, :groups) && return setfield!(a, k, value)
    return setproperty!(getfield(a, :state), k, value)
end
Base.propertynames(::ProbitAnnotations, private::Bool=false) =
    (fieldnames(MarkerAnnotations)..., :probit, :groups, (private ? (:state,) : ())...)
_probit_config(ann) = nothing
_probit_config(ann::ProbitAnnotations) = ann.probit

# mutable struct DF
#     residual::AbstractFloat
#     polygenic::AbstractFloat  #df+size(mme.pedTrmVec,1)
#     marker::AbstractFloat
#     random::AbstractFloat
# end

mutable struct MCMCinfo
    heterogeneous_residuals
    chain_length
    burnin
    output_samples_frequency
    output_marker_effect_samples
    marker_trace
    printout_model_info
    printout_frequency
    single_step_analysis
    fitting_J_vector
    missing_phenotypes
    # constraint
    # mega_trait
    # estimate_variance
    update_priors_frequency
    outputEBV
    output_heritability
    prediction_equation
    seed
    double_precision
    output_folder
    RRM
    fast_blocks
    independent_blocks
    block_summary
end
################################################################################
#the class MME is shown below with members for models, mixed model equations...
#
#Single-trait analysis: lambda version of MME
#Multi-trait analysis : formal version of MME
#
#Details:
#Scale parameters:
#Scale parameters for variance components are computed when variances are added
#i.e., build_model() for residual variance; set_random() for non-marker random
#effects except scale parameter for marker effect variance, which is computed in
#the function set_marker_hyperparameters_variances_and_pi() where marker effect
#variance is computed based genetic varaince and pi.
#
################################################################################
mutable struct MME
    nModels::Integer                              #number of model equations
    modelVec::Array{AbstractString,1}             #["y1 = A + B","y2 = A + B + A*B"]
    modelTerms::Array{ModelTerm,1}                #ModelTerms for "1:intercept","1:A","2:intercept","2:A","2:A*B"...;
    modelTermDict::Dict{AbstractString,ModelTerm} #key: "1:A*B" value: ModelTerm; convert modelTerms above to dictionary
    lhsVec::Array{Symbol,1}                       #phenotypes: [:y1,:y2]
    covVec::Array{Symbol,1}                       #variables those are covariates

                                                  #MIXED MODEL EQUATIONS
    X                                             #incidence matrix
    ySparse                                       #phenotypes
    obsID::Array{AbstractString,1}                #IDs for phenotypes
    mmeLhs                                        #Lhs of Mixed Model Equations
    mmeRhs                                        #Rhs of Mixed Model Equations

                                                  #RANDOM EFFCTS
    pedTrmVec                                     #polygenic effects(pedigree): "1:Animal","1:Mat","2:Animal"
    ped                                           #PedModule.Pedigree
    Gi                                            #inverse of genetic covariance matrix for pedTrmVec (multi-trait)
    GiOld                                         #specific for lambda version of MME (single-trait)
    GiNew                                         #specific for lambda version of MME (single-trait)
    scalePed
    G0Mean
    G0Mean2  # posterior variance

    rndTrmVec::Array{RandomEffect,1}              #General (including i.i.d.) random effects
                                                  #may merge pedTrmVec here

                                                  #RESIDUAL EFFECTS
    R::Variance                                   #residual covariance matrix (multi-trait) ::Array{Union{Float64,Float32},2}
    missingPattern                                #for impuation of missing residual
    resVar                                        #for impuation of missing residual
    ROld                #initilized to 0 ??       #residual variance (single-trait) for
    # scaleR                                      #scale parameters
    meanVare
    meanVare2  # posterior variance

    invweights                                    #heterogeneous residuals

    M                                             #GENOTYPES

    mmePos::Integer                               #temporary value to record term position (start from 1)

    outputSamplesVec::Array{ModelTerm,1}          #for which location parameters to save MCMC samples

    # df::DF                                        #prior degree of freedom

    output_ID
    output_genotypes
    output_X

    output

    MCMCinfo

    sol
    solMean
    solMean2  # posterior variance

    causal_structure

    traits_type   #by default all traits are continuous
    thresholds    #thresholds for categorial&binary traits. Dictionary: 1=>[-Inf,0,Inf], where 1 means the 1st trait

    function MME(nModels,modelVec,modelTerms,dict,lhsVec,R) #MME(nModels,modelVec,modelTerms,dict,lhsVec,R,ν)
        return new(nModels,modelVec,modelTerms,dict,lhsVec,[],
                   0,0,[],0,0,
                   0,0,zeros(1,1),zeros(1,1),zeros(1,1),zeros(1,1),false,false,
                   [],
                   R,0,0,R.val,false,false, #starting value of mme.ROld is a scalar equal to mme.R.val
                   [],
                   0,
                   1,
                   [],
                #    DF(νR0,4,4,4),
                   0,0,Dict{String,Any}(),
                   0,
                   0,
                   false,false,false,
                   false,
                   repeat(["continuous"],nModels),Dict())
    end
end
