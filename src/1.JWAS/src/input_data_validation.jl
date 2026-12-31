################################################################################
# Check Input Data before running MCMC for
# 1) arguments
# 2) output IDs
# 3) genotypes/pedigree/phenotypes
# 4) priors
# 6) starting values
################################################################################
const GAUSSIAN_BLOCK_METHODS = ("BayesL", "RR-BLUP")
const PACKED_MARKER_METHODS = ("BayesA", "BayesB", "BayesC", "BayesR", GAUSSIAN_BLOCK_METHODS...)

uses_dense_block_views(Mi) = Mi.method == "BayesC" || Mi.method in GAUSSIAN_BLOCK_METHODS ||
                              (Mi.method == "BayesR" && Mi.ntraits == 2)

function errors_args(mme)
    if mme.mmePos != 1
      error("Please build your model again using the function build_model().")
    end

    if mme.MCMCinfo.output_samples_frequency <= 0
        error("output_samples_frequency should be an integer > 0.")
    end

    if mme.M != 0
        for Mi in mme.M
            if !(Mi.method in ["BayesL","BayesC","BayesB","BayesA","BayesR","RR-BLUP","GBLUP"])
                error(Mi.method," is not available in JWAS. Please read the documentation.")
            end

            if Mi.method in ["RR-BLUP","BayesL","GBLUP","BayesA"]
                if Mi.π != 0.0
                    printstyled(Mi.method," runs with π = 0.\n",bold=false,color=:red)
                end
                Mi.π = 0.0
                if Mi.estimatePi == true
                    printstyled(Mi.method," runs with estimatePi = false.\n",bold=false,color=:red)
                    Mi.estimatePi = false
                end
            end
            if Mi.method == "BayesA"
                Mi.method = "BayesB"
                println("BayesA is equivalent to BayesB with known π=0. BayesB with known π=0 runs.")
            end
            if Mi.method == "GBLUP"
                if Mi.genetic_variance.val === false && Mi.G.val !== false
                    error("Please provide values for the genetic variance for GBLUP analysis")
                end
                if mme.MCMCinfo.single_step_analysis == true
                    error("SSGBLUP is not available")
                end
            end
            if Mi.method == "BayesR"
                mme.MCMCinfo.RRM == false || error("BayesR v1 does not support random regression model (RRM).")
                if mme.nModels > 1
                    mme.nModels == 2 || error("Multi-trait BayesR currently supports exactly 2 traits.")
                    Mi.storage_mode == :dense || error("Multi-trait BayesR supports storage=:dense only.")
                    Mi.G.constraint == false || error("Multi-trait BayesR supports constraint=false only.")
                end
                if Mi.π != 0.0
                    expected_pi_length = mme.nModels == 1 ? 4 : length(ANNOTATED_BAYESR_MT_STATES)
                    Mi.π isa AbstractVector{<:Real} || error("BayesR Pi must be a numeric vector of length $expected_pi_length.")
                    length(Mi.π) == expected_pi_length || error("BayesR Pi must have length $expected_pi_length.")
                    all(x -> x >= 0, Mi.π) || error("BayesR Pi entries must be nonnegative.")
                    isapprox(sum(Mi.π), 1.0; atol=1e-8) || error("BayesR Pi must sum to 1.")
                    if mme.nModels == 2 && Mi.annotations === false
                        Mi.π = collect(Float64, Mi.π)
                        # A Dirichlet update gives every class positive mass.
                        Mi.estimatePi || validate_bayesr_joint_support(Mi.π)
                    end
                    if Mi.annotations !== false && mme.nModels == 1
                        total_nonzero = Mi.π[2] + Mi.π[3] + Mi.π[4]
                        total_larger = Mi.π[3] + Mi.π[4]
                        total_nonzero > 0 || error("Annotated BayesR requires positive nonzero prior mass.")
                        total_larger > 0 || error("Annotated BayesR requires positive prior mass in classes 3 or 4.")
                        p2 = total_larger / total_nonzero
                        p3 = Mi.π[4] / total_larger
                        total_nonzero < 1 || error("Annotated BayesR requires a nondegenerate zero-vs-nonzero split in Pi.")
                        0.0 < p2 < 1.0 || error("Annotated BayesR requires a nondegenerate class-2 vs class-3/4 split in Pi.")
                        0.0 < p3 < 1.0 || error("Annotated BayesR requires a nondegenerate class-3 vs class-4 split in Pi.")
                    end
                end
            end
            if Mi.method == "BayesC" && Mi.annotations !== false && mme.nModels > 1
                mme.nModels == 2 || error("Annotated multi-trait BayesC currently supports exactly 2 traits.")
                Mi.G.constraint == false || error("Annotated multi-trait BayesC v1 supports constraint=false only.")
                mme.MCMCinfo.RRM == false || error("Annotated multi-trait BayesC v1 does not support random regression model (RRM).")
            end
            if hasproperty(Mi, :multi_trait_sampler)
                Mi.multi_trait_sampler in (:auto, :I, :II) || error("multi_trait_sampler must be one of :auto, :I, or :II.")
                if Mi.multi_trait_sampler == :II
                    Mi.method == "BayesC" || error("multi_trait_sampler overrides are supported for BayesC only.")
                    mme.nModels > 1 || error("multi_trait_sampler overrides require multi-trait BayesC.")
                end
            end
            if Mi.storage_mode == :stream
                if !(Mi.method in PACKED_MARKER_METHODS)
                    error("storage=:packed supports BayesA, BayesB, BayesC, BayesR, BayesL, and RR-BLUP.")
                end
                if mme.nModels > 1 && (Mi.method != "BayesC" || Mi.G.constraint)
                    error("Multi-trait storage=:packed requires BayesC with constraint=false.")
                end
                if mme.MCMCinfo.double_precision == true
                    error("storage=:packed supports Float32 only (double_precision=false).")
                end
                if mme.MCMCinfo.single_step_analysis == true
                    error("storage=:packed does not support single_step_analysis.")
                end
                if mme.MCMCinfo.RRM != false
                    error("storage=:packed does not support random regression model (RRM).")
                end
                if Mi.isGRM == true
                    error("storage=:packed does not support GRM/GBLUP inputs.")
                end
                if mme.MCMCinfo.outputEBV == true
                    printstyled("outputEBV is disabled for storage=:packed.\n",bold=false,color=:red)
                    mme.MCMCinfo.outputEBV = false
                end
                if mme.MCMCinfo.output_heritability == true
                    printstyled("output_heritability is disabled for storage=:packed.\n",bold=false,color=:red)
                    mme.MCMCinfo.output_heritability = false
                end
            end
            if uses_joint_mt_bayesc(Mi, mme.nModels) && mme.MCMCinfo.RRM == false && Mi.π != 0.0
                validate_mt_bayesc_pi(Mi, mme.nModels)
            elseif mme.nModels > 1 && Mi.π != 0.0
                if round(sum(values(Mi.π)),digits=2)!=1.0
                  error("Summation of probabilities of Pi is not equal to one.")
                end
                if typeof(Mi.π) <: Number
                    error("Pi cannot be a number in multi-trait analysis.")
                end
            end
        end
    end
    if mme.MCMCinfo.single_step_analysis == true && mme.M == 0
        error("Genomic information is required for single-step analysis.")
    end
    if mme.M != 0
        n_stream = count(Mi->Mi.storage_mode == :stream,mme.M)
        if n_stream > 0 && length(mme.M) != 1
            error("storage=:packed supports one genotype category only.")
        end
    end
    if mme.causal_structure != false && mme.nModels == 1
        error("Causal strutures are only allowed in multi-trait analysis")
    end
    if mme.M!=0 && mme.nModels>1 #multi-trait with genotypes
        for Mi in mme.M
            if Mi.G.estimate_scale==true
                error("estimate_scale=true is only supported for single trait now.")
            end
        end
    end
end

# A conditional marker sweep changes just one trait at a time. It cannot
# cross between disconnected sets of positive joint probabilities.
function validate_bayesr_joint_support(pi)
    remaining = Set(s for (s, p) in zip(ANNOTATED_BAYESR_MT_STATES, pi) if p > 0)
    pending = [pop!(remaining)]
    while !isempty(pending)
        a, b = pop!(pending)
        for k in eachindex(BAYESR_GAMMA), neighbor in ((a, k), (k, b))
            if neighbor in remaining
                delete!(remaining, neighbor)
                push!(pending, neighbor)
            end
        end
    end
    isempty(remaining) || throw(ArgumentError(
        "Two-trait BayesR requires positive Pi states connected by changing one trait at a time."))
end

function check_outputID(mme)
    #***************************************************************************
    #Set default output IDs
    #
    #Genotyped individuals are usaully not many, and are used in GWAS (complete
    #and incomplete), thus are used as default output_ID if not provided
    #***************************************************************************
    if mme.MCMCinfo.outputEBV == true
        if mme.output_ID == false
            if mme.M != 0   #genomic analysis: all genotyped IDs
                mme.output_ID = copy(mme.M[1].obsID)
            else            #non-genomic analyis
                if mme.pedTrmVec != 0 #all pedigreed IDs in Pedigree-based BLUP
                    mme.output_ID = copy(mme.ped.IDs)
                else                  #no EBV in non-genetic analysis
                    mme.MCMCinfo.outputEBV = false
                end
            end
        end
    else
        mme.output_ID = false
    end
    #***************************************************************************
    #Set ouput IDs in heritability (h²) estimation
    #***************************************************************************
    if mme.MCMCinfo.output_heritability == true && mme.M != 0
        mme.MCMCinfo.outputEBV == true
        if mme.MCMCinfo.single_step_analysis == false
            mme.output_ID = copy(mme.M[1].obsID)
        else
            mme.output_ID = copy(mme.ped.IDs)
        end
    end
    #***************************************************************************
    #Remove output IDs not found in genotypes or pedigree
    #***************************************************************************
    single_step_analysis = mme.MCMCinfo.single_step_analysis
    if single_step_analysis == false && mme.M != 0 #complete genomic data
        if mme.output_ID!=0 && !issubset(mme.output_ID,mme.M[1].obsID)
            printstyled("Testing individuals are not a subset of ",
            "genotyped individuals (complete genomic data,non-single-step). ",
            "Only output EBV for tesing individuals with genotypes.\n",bold=false,color=:red)
            mme.output_ID = intersect(mme.output_ID,mme.M[1].obsID)
        end
    elseif mme.ped != false #1)incomplete genomic data 2)PBLUP
        pedID = map(string,collect(keys(mme.ped.idMap)))
        if mme.output_ID!=0 && !issubset(mme.output_ID,pedID)
            printstyled("Testing individuals are not a subset of ",
            "individuals in pedigree (incomplete genomic data (single-step) or PBLUP). ",
            "Only output EBV for tesing individuals in the pedigree.",bold=false,color=:red)
            mme.output_ID = intersect(mme.output_ID,pedID)
        end
    end
end

function check_pedigree_genotypes_phenotypes(mme,df,pedigree)
    #1)Pedigree
    if mme.ped != false || pedigree != false
        printstyled("Checking pedigree...\n" ,bold=false,color=:green)
        if mme.ped == false #check whether mme.ped exists
            mme.ped = deepcopy(pedigree)
        end
    end
    #2)Genotypes
    if mme.M != false
        printstyled("Checking genotypes...\n" ,bold=false,color=:green)
        for Mi in mme.M
            if Mi.obsID != mme.M[1].obsID
                error("genotypic information is not provided for same individuals")
            end
            if mme.ped != 0
                pedID=map(string,collect(keys(mme.ped.idMap)))
                if !issubset(Mi.obsID,pedID)
                    error("Not all genotyped individuals are found in pedigree!")
                end
            end
        end
    end
    #3)Phenotypes
    printstyled("Checking phenotypes...\n" ,bold=false,color=:green)
    printstyled("Individual IDs (strings) are provided in the first column of the phenotypic data.\n" ,bold=false,color=:green)
    ##remove records according to genotype and pedigree information
    phenoID = df[!,1] = map(string,strip.(map(string,df[!,1]))) #make IDs stripped string
    if mme.M != false && mme.MCMCinfo.single_step_analysis == false #complete genomic data
        if !issubset(phenoID,mme.M[1].obsID)
            index = [phenoID[i] in mme.M[1].obsID for i=1:length(phenoID)]
            df    = df[index,:]
            printstyled("In this complete genomic data (non-single-step) analyis, ",
            length(index)-sum(index)," phenotyped individuals are not genotyped. ",
            "These are removed from the analysis.\n",bold=false,color=:red)
        end
    end
    if mme.ped != false #1)incomplete genomic data 2)PBLUP or 3)complete genomic data with polygenic effect
        pedID = map(string,collect(keys(mme.ped.idMap)))
        if !issubset(phenoID,pedID)
            index = [phenoID[i] in pedID for i=1:length(phenoID)]
            df    = df[index,:]
            printstyled("In this incomplete genomic data (single-step) or PBLUP analysis, ",
            length(index)-sum(index)," phenotyped individuals are not included in the pedigree. ",
            "These are removed from the analysis.\n",bold=false,color=:red)
        end
        if mme.M != false
            if issubset(phenoID,mme.M[1].obsID) && mme.MCMCinfo.single_step_analysis == true
                error("All phenotyped individuals arer genotyped. Do not run single step analysis.")
            end
        end
    end

    #***************************************************************************
    # change the order of phenotypes in RRM as IDs nested in time
    #***************************************************************************
    if mme.MCMCinfo.RRM != false #sorted by time then ID (1st column)
        df = sort(df,[:time,1])
    end

    # check whether the categories are 1,2,3...; otherwise it will cause indexing error
    for t in 1:mme.nModels
        if mme.traits_type[t] == "categorical"
            categorical_trait_name_t = mme.lhsVec[t] #e.g., :y1
            category_obs_t           = map(Int,skipmissing(df[:,categorical_trait_name_t]))
            n_categorical_t          = length(unique(category_obs_t))
            user_categories          = sort(unique(category_obs_t))
            correct_categories       = collect(1:n_categorical_t)
            if user_categories != correct_categories
                error("For categorical trait $categorical_trait_name_t, the categories should be ",correct_categories," ; instead of ",user_categories)
            end
            # modify trait type for binary traits
            if n_categorical_t==2
                mme.traits_type[t] = "categorical(binary)"
            end
        end
    end
    #print trait types information if there is categorical/binary/censored trait
    binary_trait_index      = findall(x -> x == "categorical(binary)", mme.traits_type)
    categorical_trait_index = findall(x -> x == "categorical",         mme.traits_type)
    censored_trait_index    = findall(x -> x == "censored",            mme.traits_type)
    if length(censored_trait_index)>0
        printstyled("Censored traits are: ", string.(mme.lhsVec[censored_trait_index]),"\n",color=:green)
    end
    if length(categorical_trait_index)>0
        printstyled("Categorical traits (>2 categories) are: ", string.(mme.lhsVec[categorical_trait_index]),"\n",color=:green)
    end
    if length(binary_trait_index)>0
        printstyled("Binary traits are: ",string.(mme.lhsVec[binary_trait_index]) ,"\n",color=:green)
        if mme.nModels>1
            printstyled(" - note that binary traits are assumed to be independent with unit variance." ,"\n",color=:green)
        end
    end
    #4) Covariates
    if length(mme.covVec)>0 #if there exist covariates
        printstyled("Checking covariates...\n" ,bold=false,color=:green)
        for term in mme.modelTerms #e.g., "y1:x1"
            for i in 1:term.nFactors
                #impute missing covariate using its mean
                if term.factors[1] in mme.covVec && any(ismissing,df[:,term.factors[i]])
                    printstyled("Missing values are found in covariate ",term.factors[i]," for some observations.",
                            " Missing values will be imputed as the mean of observed values in column ",term.factors[i],"\n",
                            bold=false,color=:red)
                    trait_name=term.iTrait  #e.g., "y1"
                    for ind in 1:size(df,1) #each row of df
                        if ismissing(df[ind,term.factors[i]]) && ismissing(df[ind,trait_name]) #e.g., both y1 and x1 are missing
                            df[ind,term.factors[i]]=mean(skipmissing(df[:,term.factors[i]]))   #impute missing covariate using its mean
                        elseif ismissing(df[ind,term.factors[i]]) && !ismissing(df[ind,trait_name]) #e.g., y1 is known, but x1 is missing
                            error("Please impute missing covariate ",term.factors[i]," for individual ", df[ind,1])
                        end
                    end
                end
            end
        end
    end

    rename!(df,strip.(names(df)))
    return df
end

function set_default_priors_for_variance_components(mme,df)
  myvar     = [var(filter(isfinite,skipmissing(df[!,mme.lhsVec[i]]))) for i=1:size(mme.lhsVec,1)]
  phenovar  = diagm(0=>myvar)
  h2        = 0.5

  genetic_random_count    = (mme.M!=0 ? length(mme.M) : 0)
  nongenetic_random_count = 1
  for random_term in mme.rndTrmVec
    if random_term.randomType == "A"
        genetic_random_count += 1
    elseif split(random_term.term_array[1],":")[2] != "ϵ"
        nongenetic_random_count +=1
    end
  end
  if genetic_random_count != 0
      varg = phenovar*h2/genetic_random_count
  end
  vare = phenovar*h2/nongenetic_random_count

  #genetic variance or marker effect variance
  if mme.M!=0
    for Mi in mme.M
      if Mi.G.val === false && Mi.genetic_variance.val === false
          printstyled("Prior information for genomic variance is not provided and is generated from the data.\n",bold=false,color=:green)
          if mme.nModels==1 && mme.MCMCinfo.RRM == false
              Mi.genetic_variance.val = varg[1,1]
          elseif mme.nModels==1 && mme.MCMCinfo.RRM != false
              Mi.genetic_variance.val = diagm(0=>fill(varg[1,1],size(mme.MCMCinfo.RRM,2)))
          elseif mme.nModels>1
              Mi.genetic_variance.val = varg
          end #mme.M.G.val and its scale parameter will be reset in function set_marker_hyperparameters_variances_and_pi
      end
    end
  end
  #residual effects
  if mme.nModels==1 && mme.R.val === false #single-trait
    printstyled("Prior information for residual variance is not provided and is generated from the data.\n",bold=false,color=:green)
    is_categorical_or_binary_trait = mme.traits_type==["categorical"] || mme.traits_type==["categorical(binary)"]
    mme.R.val = mme.ROld = is_categorical_or_binary_trait ? 1.0 : vare[1,1]  #residual variance known to be 1.0 in single trait categorical analysis
    if is_categorical_or_binary_trait
        mme.R.estimate_variance = false #for single categorical or binary trait, do not need to sample R because it is fixed to 1.0
    end
  elseif mme.nModels>1 && mme.R.val === false #multi-trait
    printstyled("Prior information for residual variance is not provided and is generated from the data.\n",bold=false,color=:green)
    binary_trait_index = findall(x -> x == "categorical(binary)", mme.traits_type)
    num_binary_trait = length(binary_trait_index)
    vare[binary_trait_index,binary_trait_index]=I(num_binary_trait) #for multiple binary traits, their vare=I
    mme.R.val = mme.ROld = vare
    if num_binary_trait == mme.nModels # all traits are binary
        mme.R.constraint = true 
        mme.R.estimate_variance = false #if all traits are binary, do not need to sample R because it is fixed to I
    end
  end
  #random effects
  if length(mme.rndTrmVec) != 0
    for randomEffect in mme.rndTrmVec
      if randomEffect.Gi.val === false
        printstyled("Prior information for random effect variance is not provided and is generated from the data.\n",bold=false,color=:green)
        myvarout  = [split(i,":")[1] for i in randomEffect.term_array] #e.g., ["y1:x2","y2:x2"] -> ["y1","y2"]
        myvarin   = string.(mme.lhsVec) #e.g., ["y1","y2","y3"]
        Zdesign   = mkmat_incidence_factor(myvarout,myvarin) #design matrix (sparse)
        if randomEffect.randomType == "A"
            G = diagm(Zdesign*diag(varg))
        else
            G = diagm(Zdesign*diag(vare))
        end
        initialize_random_covariance!(randomEffect, G, Float64)
        if randomEffect.randomType == "A"
          mme.Gi = randomEffect.Gi.val
          mme.scalePed = randomEffect.Gi.scale
        end
      end
    end
  end
end

#return a dataframe of all observations;
#missing values are used for some individuals of interest for which data is not available.
function make_dataframes(df,mme; is_sem=false)
    lhsVec = mme.lhsVec #reference, not copy
    #***************************************************************************
    #Whole Data (training + individuals of interest)
    #***************************************************************************
    #expand phenotype dataframe to include individuals of interest (to make incidencee matrices)
    if !issubset(mme.output_ID,df[!,1]) && mme.output_ID != false
        #IDs for some individuals of interest are not included in the phenotypic data.
        #These are added as additional rows with missing values in df_whole.
        df_output = DataFrame(ID=setdiff(mme.output_ID,df[!,1]))
        rename!(df_output,"ID"=>names(df)[1])
        df_whole = outerjoin(df,df_output,on=names(df)[1])
    else
        df_whole = df
    end
    #***************************************************************************
    #Training data
    #(non-missing observations, only these ar used in mixed model equations)
    #***************************************************************************
    # Marker updates use every training row. SEM disables imputation and also
    # uses the observed traits as predictors in its causal design.
    require_complete = length(lhsVec) > 1 &&
        (is_sem || (mme.M != 0 && !mme.MCMCinfo.missing_phenotypes))
    missingdf = ismissing.(Matrix(df_whole[!,lhsVec]))
    train_index = Array{Int64,1}()
    for i in 1:size(missingdf,1)
        missing_traits = view(missingdf, i, :)
        all(missing_traits) && continue
        if require_complete && any(missing_traits)
            id = df_whole[i, 1]
            is_sem && throw(ArgumentError("SEM requires complete phenotypes for every training record. ID $id has partially missing traits."))
            throw(ArgumentError("ID $id has partially missing traits. Multi-trait marker models with missing_phenotypes=false require complete training records. Set missing_phenotypes=true to impute missing traits."))
        end
        push!(train_index,i)
    end
    #***************************************************************************
    # Check missing levels in factors
    #***************************************************************************
    #check training data with model equations
    for term in mme.modelTerms
        for i = 1:term.nFactors
          if term.factors[i] != :intercept && any(ismissing,df_whole[train_index,term.factors[i]])
            printstyled("Missing values are found in column ",term.factors[i]," for some observations.",
            "Effects of this variable on such observations are considered as zeros. ",
            "It will be used in the estimation of this effect. Users may impute missing values before the analysis \n",
            bold=false,color=:red)
          end
        end
    end
    #check individual of interest (output IDs) with prediction equations
    for term in mme.MCMCinfo.prediction_equation
        term_value = mme.modelTermDict[term]
        for i = 1:term_value.nFactors
          if term_value.factors[i] != :intercept && any(ismissing,df_whole[!,term_value.factors[i]])
            printstyled("Missing values are found in column ",term_value.factors[i]," for some observations.",
            "Effects of this variable on such observations are considered as zeros. ",
            "It will be used in prediction. Users may impute missing values before the analysis. \n",
            bold=false,color=:red)
          end
        end
    end
    #***************************************************************************
    # Return
    #***************************************************************************
    mme.obsID = map(string,df_whole[train_index,1])
    return df_whole,train_index
end

"""
    make_incidence_matrices(mme,df_whole,train_index)

* (internal function) Make incidence matrices for effects involved in
calculation of EBV except marker covariates.
* Both incidence matrices for non-missing observations (used in mixed model equations)
and individuals of interest (output IDs) are obtained.
"""
function make_incidence_matrices(mme,df_whole,train_index)
    #***************************************************************************
    #Whole Data
    #***************************************************************************
    #Make incidence matrices X for each term (whole data)
    for term in mme.modelTerms
      getData(term,df_whole,mme)
      getX(term,mme)
    end
    #***************************************************************************
    #individuals of interest (output EBV)
    #***************************************************************************
    #check whehter all levels in output_X exist in training data
    #e.g, g1,g2,g6 in output but g6 doesn't exist in g1,g2
    for term in mme.MCMCinfo.prediction_equation
        Zout = mkmat_incidence_factor(string(mme.modelTermDict[term].iModel) .* mme.output_ID,
               vcat(Tuple([string(i) .* df_whole[!,1] for i=1:mme.nModels])...))
        mme.output_X[term] = Zout*mme.modelTermDict[term].X
    end
    #***************************************************************************
    #Training data
    #***************************************************************************
    train_sel = falses(size(df_whole, 1))
    train_sel[train_index] .= true
    train_rows = repeat(train_sel, mme.nModels)
    for term in mme.modelTerms
        term.X = term.X[train_rows, :]
    end
    df = df_whole[train_index,:]
    #require all levels for output id being observed in training data
    #for any fixed factor or i.i.d random factor
    for term in mme.modelTerms
        if term.nLevels > 1 && term.random_type in ["fixed","I"]
            train_effects = vec(sum(term.X,dims=1) .!= 0.0)
            if sum(train_effects) != length(train_effects) #where zero columns exist
                error("Some levels in $(term.trmStr) for individuals of interest are not found in training individuals (IDs with non-missing records).",
                      "You may delete those rows or replace those values with missing.")
            end
        end
    end
    return df
end

# Validate in the sampler's precision. A finite Float64 can overflow in Float32.
# Construct potentially expensive parameter labels only for an invalid entry.
function checked_starting_values(label, values, n, ::Type{T}, description) where T
    length(values) == n || throw(ArgumentError(
        "Expected $n starting values for $description, got $(length(values))."))
    result = Vector{T}(undef, n)
    for (i, value) in enumerate(values)
        value isa Real || throw(ArgumentError(
            "Starting value $i for $(label(i)) must be a real number, got $(repr(value))."))
        result[i] = T(value)
        isfinite(result[i]) || throw(ArgumentError(
            "Starting value $i for $(label(i)) must be finite in $T, got $(repr(value))."))
    end
    return result
end

function init_mixed_model_equations(mme,df,starting_value)
    getMME(mme,df)
    T = mme.MCMCinfo.double_precision ? Float64 : Float32
    nsol = size(mme.mmeLhs,1)
    if starting_value === false
        mme.sol = zeros(T,nsol)
    else
        printstyled("Starting values are provided. The order of starting values for location parameters\n",
        "should be the order of location parameters in the Mixed Model Equation for all traits (This can be\n",
        "obtained by getNames(model)).\n",bold=false,color=:green)
        mme.sol = checked_starting_values(starting_value, nsol, T, "non-marker location parameters") do i
            getNames(mme)[i]
        end
    end
    ############################################################################
    #starting value marker effects
    ############################################################################
    if mme.M != 0
        for Mi in mme.M
            nsol = Mi.method != "GBLUP" ? Mi.nMarkers : Mi.nObs
            if Mi.α === false
                Mi.α = [zeros(T, nsol) for _ in 1:Mi.ntraits]
            else
                starts = checked_starting_values(Mi.α, nsol * Mi.ntraits, T, "marker effects of $(Mi.name)") do i
                    trait, marker = divrem(i - 1, nsol)
                    id = Mi.method == "GBLUP" ? Mi.obsID[marker + 1] : Mi.markerID[marker + 1]
                    "$(Mi.name), trait $(Mi.trait_names[trait + 1]), marker $id"
                end
                Mi.α = [starts[(t-1)*nsol+1:t*nsol] for t in 1:Mi.ntraits]
            end
            mme.MCMCinfo.RRM == false || continue
            if Mi.method in ("BayesB", "BayesC") && !Mi.G.constraint
                Mi.δ = Mi.ntraits == 1 ? [bayesabc_initial_indicators(Mi, only(Mi.α), Mi.π)] :
                                         mt_bayesabc_initial_indicators(Mi)
            elseif Mi.method == "BayesR"
                priors = Mi.annotations === false ? Mi.π : Mi.annotations.snp_pi
                Mi.δ, Mi.β = bayesr_initial_state(Mi, Mi.α, priors)
            end
        end
    end
end
