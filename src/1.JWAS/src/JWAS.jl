using Distributions,Printf,Random
using DelimitedFiles
using InteractiveUtils #for versioninfo
using DataFrames,CSV
using SparseArrays
using LinearAlgebra
using ProgressMeter
using .PedModule

import StatsBase: describe #a new describe is exported

const BAYESR_GAMMA = Float64[0.0, 0.01, 0.1, 1.0]

#Models
include("types.jl")
include("markers/annotation_setup.jl")
include("build_MME.jl")
include("random_effects.jl")
include("residual.jl")
include("variance_components.jl")

#Iterative Solver
include("iterative_solver/solver.jl")

#Markov chain Monte Carlo
include("MCMC/annotation_updates.jl")
include("MCMC/MCMC_BayesianAlphabet.jl")

#Genomic Markers
include("markers/tools4genotypes.jl")
include("markers/streaming_genotypes.jl")
include("markers/readgenotypes.jl")
include("markers/BayesianAlphabet/BayesABC.jl")
include("markers/packed_gram_cache.jl")
include("markers/packed_fast_blocks_cpu.jl")
include("markers/BayesianAlphabet/BayesR.jl")
include("markers/BayesianAlphabet/BayesC0L.jl")
include("markers/BayesianAlphabet/GBLUP.jl")
include("markers/BayesianAlphabet/MTBayesABC.jl")
include("markers/packed_multitrait_bayesc.jl")
include("markers/BayesianAlphabet/MTBayesR.jl")
include("markers/BayesianAlphabet/MTBayesC0L.jl")
include("markers/Pi.jl")

#Incomplete Genomic Data (Single-step Methods)
include("single_step/SSBR.jl")
include("single_step/SSGBLUP.jl")

#Categorical and Censored Traits
include("categorical_and_censored_trait/categorical_and_censored_trait.jl")

#Structure Equation Models
include("structure_equation_model/SEM.jl")

#Random Regression Model
include("RRM/MCMC_BayesianAlphabet_RRM.jl")
include("RRM/RRM.jl")

#input
include("input_data_validation.jl")

#output
include("output.jl")

export build_model,set_covariate,set_random,add_genotypes,get_genotypes,prepare_streaming_genotypes
export outputMCMCsamples,outputEBV,getEBV
export solve,runMCMC
export describe
#Pedmodule
export get_pedigree,get_info
#misc
export GWAS
#dataset
export dataset
#export adjust_phenotypes,LOOCV

function validate_fast_block_starts(block_starts::AbstractVector{<:Integer}, nmarkers::Integer)
    isempty(block_starts) && error("fast_blocks block start vector cannot be empty.")
    first(block_starts) == 1 || error("fast_blocks block starts must begin with 1.")
    all(1 .<= block_starts .<= nmarkers) || error("fast_blocks block starts must be within 1:nMarkers.")
    all(diff(block_starts) .> 0) || error("fast_blocks block starts must be sorted and unique.")
    return nothing
end

"""
    runMCMC(model::MME,df::DataFrame;
            #Data
            heterogeneous_residuals           = false,
            #MCMC
            chain_length::Integer             = 100,
            starting_value                    = false,
            burnin::Integer                   = 0,
            output_samples_frequency::Integer = chain_length>1000 ? div(chain_length,1000) : 1,
            update_priors_frequency::Integer  = 0,
            #Methods
            single_step_analysis            = false, #parameters for single-step analysis
            pedigree                        = false, #parameters for single-step analysis
            fitting_J_vector                = true,  #parameters for single-step analysis
            categorical_trait               = false,
            censored_trait                  = false,
            causal_structure                = false,
            mega_trait                      = false,
            missing_phenotypes              = true,
            constraint                      = false,
            #Genomic Prediction
            outputEBV                       = true,
            output_heritability             = true,
            prediction_equation             = false,
            #MISC
            seed                            = false,
            printout_model_info             = true,
            printout_frequency              = chain_length+1,
            big_memory                      = false,
            double_precision                = infer_run_double_precision(model),
            fast_blocks                     = false,
            independent_blocks              = false,
            packed_compute::Symbol          = :cpu,
            packed_block_size::Int           = 256,
            packed_gram_cache                = nothing,
            memory_guard                    = :error,
            memory_guard_ratio              = 0.80,
            ##MCMC samples (defaut to marker effects and hyperparametes (variance components))
            output_folder                     = "results",
            output_marker_effect_samples      = true,
            output_samples_for_all_parameters = false,
            ##for deprecated JWAS
            methods                         = "conventional (no markers)",
            Pi                              = 0.0,
            estimatePi                      = false)

**Run MCMC for Bayesian Linear Mixed Models with or without estimation of variance components.**

* Markov chain Monte Carlo
    * The first `burnin` iterations are discarded at the beginning of a MCMC chain of length `chain_length`.
    * Save MCMC samples every `output_samples_frequency` iterations, defaulting to `chain_length/1000`, to a folder `output_folder`,
      defaulting to `results`. MCMC samples for hyperparametes (variance componets) and marker effects are saved by default.
      Set `output_marker_effect_samples=false` to skip writing the large marker-effect sample files while keeping final
      marker-effect summaries and smaller MCMC sample files such as marker variances and pi.
      MCMC samples for location parametes can be saved using function `output_MCMC_samples()`. Note that saving MCMC samples too
      frequently slows down the computation.
    * The `starting_value` can be provided as a vector for all location parameteres and marker effects, defaulting to `0.0`s.
      The order of starting values for location parameters and marker effects should be the order of location parameters in
      the Mixed Model Equation for all traits (This can be obtained by getNames(model)) and then markers for all traits (all
      markers for trait 1 then all markers for trait 2...).
    * Miscellaneous Options
        * Priors are updated every `update_priors_frequency` iterations, defaulting to `0`.
* Methods
    * Single step analysis is allowed if `single_step_analysis` = `true` and `pedigree` is provided.
    * Miscellaneous Options
        * Missing phenotypes are allowed in multi-trait analysis with `missing_phenotypes`=true, defaulting to `true`.
        * Catogorical Traits are allowed if `categorical_trait`=true, defaulting to `false`. Phenotypes should be coded as 1,2,3...
        * Censored traits are allowed if the upper bounds are provided in `censored_trait` as an array, and lower bounds are provided as phenotypes.
        * If `constraint`=true, defaulting to `false`, constrain residual covariances between traits to be zeros.
        * If `causal_structure` is provided, e.g., causal_structure = [0.0 0.0 0.0;1.0 0.0 0.0;1.0 0.0 0.0] for
          trait 1 -> trait 2 and trait 1 -> trait 3 (column index affacts row index, and a lower triangular matrix is required), phenotypic causal networks will be incorporated using structure equation models.
* Genomic Prediction
    * Predicted values for individuals of interest can be obtained based on a user-defined prediction equation `prediction_equation`, e.g., "y1:animal + y1:age".
    For now, genomic data is always included. Genetic values including effects defined with genotype and pedigree information are returned if `prediction_equation`= false, defaulting to `false`.
    * Individual estimted genetic values and prediction error variances (PEVs) are returned if `outputEBV`=true, defaulting to `true`. Heritability and genetic
    variances are returned if `output_heritability`=`true`, defaulting to `true`. Note that estimation of heritability is computaionally intensive.
* Miscellaneous Options
  * When `double_precision` is omitted, run precision follows the genotype matrices: all Float32 uses `false`, all Float64 uses `true`.
    This checks element types without copying genotype data. Models without genotypes keep `false`; streaming genotypes remain Float32.
    Mixed Float32/Float64 terms require an explicit choice before run setup. Explicit `true`/`false` preserve existing behavior:
    `true` can promote genotype matrices to Float64 after the memory precheck; `false` does not downcast existing Float64 matrices.
  * Print out the model information in REPL if `printout_model_info`=true; print out the monte carlo mean in REPL with `printout_frequency`,
    defaulting to `false`.
  * shared_genotypes=true defaults on for one dense BayesC term in single- or multi-trait analyses with unit weights. Other methods and unsupported model modes keep copying. Set shared_genotypes=false for noncontiguous/repeated rows.
  * BayesC block residual updates use in-place BLAS with multipliers matching the genotype element type; floating-point rounding can change seeded trajectories.
  * If `seed`, defaulting to `false`, is provided, a reproducible sequence of numbers will be generated for random number generation.
  * If `big_memory`=true, defaulting to `false`, a machine with  lots of memory is assumed which may speed up the analysis.
  * `fast_blocks` enables block marker updates. It can be `false`, `true`, a numeric block size, or a vector of explicit marker block starts such as `[1, 501, 1201]`. With a numeric or automatic block size, JWAS divides `chain_length` by the block size to determine the number of outer passes. `burnin` and `output_samples_frequency` count outer passes, so choose values that leave at least one saved draw.
  * `independent_blocks=false` keeps the exact sequential fast-block sweep. Set `independent_blocks=true` only when `fast_blocks != false` and you explicitly want the approximate mode that updates blocks from a sweep-level residual snapshot before reconciling all block changes.
  * `packed_compute` selects `:cpu` (the default) or experimental `:metal` for single-trait packed BayesA, BayesB, BayesC, BayesR, BayesL, and RR-BLUP, and for unconstrained multi-trait packed BayesC. Load Metal before selecting it. `packed_block_size` sets the tile width for ordinary Metal sweeps. Use `fast_blocks` for sequential repeated within-block updates with either backend.
  * `packed_gram_cache` optionally names a reusable Gram file for packed fast blocks. Both CPU and Metal can build or load it for the same packed input and block layout.
  * `memory_guard` controls the marker-memory precheck before MCMC (`:error`, `:warn`, `:off`; default `:error`).
  * `memory_guard_ratio` sets the allowed fraction of `Sys.total_memory()` for the precheck (default `0.80`).
"""
# Number of draws a schedule saves, or an ArgumentError when it saves none (#200).
#
# `chain_length` is the number of iterations for an ordinary schedule, and the number of
# outer passes for fast blocks (JWAS divides `chain_length` by the block width, so pass the
# resolved outer-pass count). `burnin` and `output_samples_frequency` count iterations of
# that same schedule. A schedule that retains no draw returns zero estimates and reports
# success, so every schedule is checked before the chain starts.
function saved_draw_count(chain_length::Integer, burnin::Integer, output_samples_frequency::Integer;
                          fast_blocks::Bool = false)
    output_samples_frequency >= 1 ||
        throw(ArgumentError("output_samples_frequency must be at least 1, got $output_samples_frequency."))
    passes_after_burnin = chain_length - burnin
    if fast_blocks
        passes_after_burnin > 0 ||
            throw(ArgumentError("Fast blocks resolved to $chain_length outer passes with burnin=$burnin. Increase chain_length or reduce burnin to save a draw."))
        output_samples_frequency <= passes_after_burnin ||
            throw(ArgumentError("Fast blocks need at least one saved draw. Set output_samples_frequency to at most $passes_after_burnin for this chain length and burnin."))
    else
        passes_after_burnin > 0 ||
            throw(ArgumentError("burnin=$burnin leaves no iteration after burn-in in a chain of length $chain_length. Reduce burnin to at most $(chain_length - 1)."))
        output_samples_frequency <= passes_after_burnin ||
            throw(ArgumentError("The schedule saves no draws: output_samples_frequency=$output_samples_frequency but only $passes_after_burnin iteration(s) follow burnin=$burnin. Set output_samples_frequency to at most $passes_after_burnin."))
    end
    return div(passes_after_burnin, output_samples_frequency)
end

function runMCMC(mme::MME,df;
                #Data
                heterogeneous_residuals           = false,
                #MCMC
                chain_length::Integer             = 100,
                starting_value                    = false,
                burnin::Integer                   = 0,
                output_samples_frequency::Integer = chain_length>1000 ? div(chain_length,1000) : 1,
                update_priors_frequency::Integer  = 0,
                #Methods
                single_step_analysis            = false, #parameters for single-step analysis
                pedigree                        = false, #parameters for single-step analysis
                fitting_J_vector                = true,  #parameters for single-step analysis
                causal_structure                = false,
                missing_phenotypes              = true,
                # constraint                      = false,
                RRM                             = false, #  RRM -> false or a matrix (Phi: orthogonalized time covariates)
                #Genomic Prediction
                outputEBV                       = true,
                output_heritability             = true,
                prediction_equation             = false,
                #MISC
                seed                            = false,
                printout_model_info             = true,
                printout_frequency              = chain_length+1,
                big_memory                      = false,
                double_precision                = infer_run_double_precision(mme),
                fast_blocks                     = false,
                shared_genotypes::Bool          = (
                    mme.M != 0 && length(mme.M) == 1 &&
                    only(mme.M).method == "BayesC" &&
                    only(mme.M).storage_mode == :dense && !only(mme.M).isGRM &&
                    only(mme.M).genotypes isa Matrix{double_precision ? Float64 : Float32} &&
                    !single_step_analysis && RRM == false && !heterogeneous_residuals),
                independent_blocks              = false,
                packed_compute::Symbol          = :cpu,
                packed_block_size::Int           = 256,
                packed_gram_cache::Union{Nothing,AbstractString} = nothing,
                memory_guard                    = :error,
                memory_guard_ratio::Float64     = 0.80,
                #MCMC samples (defaut to marker effects and hyperparametes (variance componets))
                output_folder                     = "results",
                output_marker_effect_samples      = true,
                output_samples_for_all_parameters = false,
                #for deprecated JWAS
                methods                         = "conventional (no markers)",
                Pi                              = 0.0,
                estimatePi                      = false,
                estimate_scale                   = false, #this has been moved to get_genotypes()
                estimate_variance               = true,   #this has been moved to build_MME() and set_random()
                categorical_trait               = false,  #this has been moved to build_model()
                censored_trait                  = false)  #this has been moved to build_model()

    packed_compute in (:cpu, :metal) ||
        throw(ArgumentError("packed_compute must be :cpu or :metal."))
    packed_block_size > 0 || throw(ArgumentError("packed_block_size must be positive."))
    if fast_blocks !== false && mme.M != 0 && any(Mi -> Mi.method in GAUSSIAN_BLOCK_METHODS, mme.M)
        (mme.nModels == 1 && length(mme.M) == 1 && RRM == false && independent_blocks == false) ||
            throw(ArgumentError("BayesL and RR-BLUP fast blocks require sequential single-trait updates with one genotype term and no RRM."))
    end
    has_packed_genotypes = mme.M != 0 && any(geno -> geno.storage_mode === :stream, mme.M)
    packed_fast_blocks = fast_blocks != false && has_packed_genotypes
    packed_multitrait = mme.nModels > 1 && has_packed_genotypes
    if packed_gram_cache !== nothing
        packed_fast_blocks ||
            throw(ArgumentError("packed_gram_cache requires storage=:stream and fast_blocks."))
        isempty(packed_gram_cache) && throw(ArgumentError("packed_gram_cache must be a nonempty path."))
    end
    metal_extension = nothing
    if packed_compute === :metal || packed_fast_blocks
        packed_mode = packed_compute === :metal ? "packed_compute=:metal" : "Packed CPU fast blocks"
        (has_packed_genotypes && length(mme.M) == 1 &&
         only(mme.M).method in PACKED_MARKER_METHODS && !only(mme.M).isGRM) ||
            throw(ArgumentError("$packed_mode requires one storage=:stream genotype term using BayesA, BayesB, BayesC, BayesR, BayesL, or RR-BLUP."))
        if packed_multitrait && (only(mme.M).method != "BayesC" || only(mme.M).G.constraint)
            throw(ArgumentError("$packed_mode in a multi-trait model requires BayesC with constraint=false."))
        end
        (independent_blocks == false && RRM == false &&
         single_step_analysis == false && double_precision == false) ||
            throw(ArgumentError("$packed_mode requires sequential Float32 updates without RRM or single-step analysis."))
    end
    if packed_compute === :metal
        if isdefined(Base, :get_extension)
            metal_extension = Base.get_extension(@__MODULE__, :JWASMetalExt)
        end
        metal_extension === nothing &&
            throw(ArgumentError("packed_compute=:metal requires the optional Metal extension. Install and load Metal on an Apple GPU with Julia 1.10 or later."))
    end

    # Conventional models have no genotype storage to share.
    shared_genotypes = shared_genotypes && mme.M != 0
    if shared_genotypes
        validate_shared_genotypes(mme; single_step_analysis, RRM, double_precision)
    end

    #for deprecated JWAS fucntions
    ############################################################################
    if mme.M != 0
        for Mi in mme.M
            if Mi.name == false
                Mi.name              = "geno"
                Mi.π                 = Pi
                Mi.estimatePi        = estimatePi
                Mi.G.estimate_scale  = estimate_scale
                Mi.method            = methods
            end
        end
    end
    if categorical_trait != false || censored_trait != false
        print_single_categorical_censored_trait_example()
        error("The arguments 'categorical_trait' and  'censored_trait' has been moved to build_model(). Please check our latest example.")
    end
    if estimate_scale != false #user set estimate_variance=true in runMCMC()
        error("The argument 'estimate_scale' for marker effect variance has been moved to get_genotypes().")
    end
    if estimate_variance != true #user set estimate_variance=false in runMCMC()
        error("The argument 'estimate_variance' for non-marker variance components has been moved to build_MME() for residual variance,
               and set_random() for random terms.")
    end
    ############################################################################
    # censored traits
    ############################################################################
    # Goal: add the column named "traitname" using trait's lower bound and upper
    #       bound, to avoid the error that mme.lhsVec is not in df
    if "censored" ∈ mme.traits_type
        add_censored_trait_column!(mme,df) #changed: df
    end
    ############################################################################
    # Set a seed in the random number generator
    ############################################################################
    if seed != false
        Random.seed!(seed)
    end
    if independent_blocks == true && fast_blocks == false
        error("independent_blocks=true requires fast_blocks != false.")
    end
    #when using multi-thread, make sure the results are reproducible for users
    nThread = Threads.nthreads()
    if nThread>1
        Threads.@threads for i = 1:nThread
              Random.seed!(seed+i)
        end
    end
    ############################################################################
    # Create an folder to save outputs
    ############################################################################
    myfolder,folderi = output_folder, 1
    while ispath(output_folder)
        printstyled("The folder $output_folder already exists.\n",bold=false,color=:red)
        output_folder = myfolder*string(folderi)
        folderi += 1
    end
    mkdir(output_folder)
    printstyled("The folder $output_folder is created to save results.\n",bold=false,color=:green)
    ############################################################################
    # Save MCMC argumenets in MCMCinfo
    ############################################################################
    mme.MCMCinfo = MCMCinfo(heterogeneous_residuals,
                   chain_length,burnin,output_samples_frequency,output_marker_effect_samples,
                   printout_model_info,printout_frequency, single_step_analysis,
                   fitting_J_vector,missing_phenotypes,
                   update_priors_frequency,outputEBV,output_heritability,prediction_equation,
                   seed,double_precision,output_folder,RRM,fast_blocks,independent_blocks,nothing)
    ############################################################################
    # Check 1)Arguments; 2)Input Pedigree,Genotype,Phenotypes,
    #       3)output individual IDs; 4)Priors  5)Prediction equation
    #       in the Whole Dataset.
    ############################################################################
    errors_args(mme)
    df=check_pedigree_genotypes_phenotypes(mme,df,pedigree)
    prediction_setup(mme)  #set prediction equation, defaulting to genetic values
    check_outputID(mme)    #check individual of interest for prediction
    df_whole,train_index = make_dataframes(df,mme)
    set_default_priors_for_variance_components(mme,df_whole)  #check priors (set default priors)

    if mme.M!=0
        if single_step_analysis == true
            SSBRrun(mme,df_whole,train_index,big_memory)
        end
        set_marker_hyperparameters_variances_and_pi(mme)
    end
    ############################################################################
    #fast blocks #now only work for one geno
    ############################################################################
    if fast_blocks != false
        if fast_blocks === true
            block_size = Int(floor(sqrt(mme.M[1].nObs)))
        elseif fast_blocks isa Number
            block_size = Int(floor(fast_blocks))
        elseif fast_blocks isa AbstractVector{<:Integer}
            block_starts = collect(Int.(fast_blocks))
            validate_fast_block_starts(block_starts, mme.M[1].nMarkers)
            mme.MCMCinfo.fast_blocks = block_starts
            println("BLOCK STARTS: $(mme.MCMCinfo.fast_blocks)")
            flush(stdout)
            block_size = false
        else
            error("fast_blocks must be false, true, a positive number, or a vector of block start positions.")
        end
        if block_size !== false
            block_size >= 1 || error("fast_blocks block size must be at least 1.")
            mme.MCMCinfo.fast_blocks  = collect(range(1, step=block_size, stop=mme.M[1].nMarkers))
            length(mme.MCMCinfo.fast_blocks) > 1 || error("fast_blocks block size must create at least two block starts.")
            mme.MCMCinfo.chain_length = Int(floor(chain_length/(mme.MCMCinfo.fast_blocks[2]-mme.MCMCinfo.fast_blocks[1]))) #number of outer loop
            println("BLOCK SIZE: $block_size")
            flush(stdout)
        end
    end
    if RRM == false
        mme.MCMCinfo.nSavedDraws = saved_draw_count(mme.MCMCinfo.chain_length, burnin, output_samples_frequency;
                                                    fast_blocks = fast_blocks != false)
    end
    ############################################################################
    # Adhoc functions
    ############################################################################
    #save MCMC samples for all parameters (?seperate function user call)
    if output_samples_for_all_parameters == true
        allparameters=[term[2] for term in split.(keys(mme.modelTermDict),":")]
        allparameters=unique(allparameters)
        for parameter in allparameters
            outputMCMCsamples(mme,parameter)
        end
    end
    #structure equation model
    mme.causal_structure = causal_structure
    if causal_structure != false
        if output_marker_effect_samples == false
            error("output_marker_effect_samples=false is not supported with causal_structure because SEM post-processing requires marker-effect MCMC samples.")
        end
        #no missing phenotypes and residual covariance for identifiability
        mme.MCMCinfo.missing_phenotypes = false
        mme.R.constraint = true
        if !istril(causal_structure)
            error("The causal structue needs to be a lower triangular matrix.")
        end
    end
    # Double Precision
    # Only convert when needed to avoid unnecessary full-size allocations.
    tofloat64_if_needed = x -> begin
        if x isa AbstractArray
            return (eltype(x) == Float64) ? x : map(Float64, x)
        elseif x isa Float64
            return x
        else
            return map(Float64, x)
        end
    end
    if double_precision == true
        if mme.M != 0
            conversion_memory = estimate_genotype_precision_conversion(mme.M)
            if conversion_memory.destination_bytes > 0
                guard_mode = (memory_guard isa Symbol) ? memory_guard : Symbol(memory_guard)
                check_marker_memory_guard!(;
                    mode=guard_mode,
                    ratio=memory_guard_ratio,
                    estimated_bytes=conversion_memory.peak_bytes,
                    total_memory_bytes=Sys.total_memory(),
                    context_string="genotype precision conversion to Float64, " *
                        "retained_dense_parents=$(format_bytes_human(conversion_memory.retained_bytes)), " *
                        "destination=$(format_bytes_human(conversion_memory.destination_bytes)); " *
                        "known genotype buffers only, not total process memory")
            end
            for Mi in mme.M
                if Mi.storage_mode == :dense
                    Mi.genotypes = tofloat64_if_needed(Mi.genotypes)
                end
                Mi.G.val     = tofloat64_if_needed(Mi.G.val)
                Mi.α         = tofloat64_if_needed(Mi.α)
            end
        end
        for random_term in mme.rndTrmVec
            random_term.Vinv      = tofloat64_if_needed(random_term.Vinv)
            random_term.GiOld.val = tofloat64_if_needed(random_term.GiOld.val)
            random_term.GiNew.val = tofloat64_if_needed(random_term.GiNew.val)
            random_term.Gi.val    = tofloat64_if_needed(random_term.Gi.val)
        end
        mme.Gi = tofloat64_if_needed(mme.Gi)
    end

    #constraint on covariance matrix
    if mme.R.constraint==true
        R_constraint!(mme) #modify mme.R.df and mme.R.scale; scale is a diagonal matrix
    end
    if mme.M != 0 && mme.M[1].G.constraint==true
        G_constraint!(mme) #modify Mi.G.df and Mi.G.scale; scale is a diagonal matrix
    end

    ############################################################################
    #Make incidence matrices and genotype covariates for training observations
    #and individuals of interest
    ############################################################################
    #make incidence matrices (non-genomic effects) (after SSBRrun for ϵ & J)
    df=make_incidence_matrices(mme,df_whole,train_index)
    #align genotypes with 1) phenotypes IDs; 2) output IDs.
    if mme.M != false
        genotypes_id_file = joinpath(output_folder,"IDs_for_individuals_with_genotypes.txt")
        writedlm(genotypes_id_file,mme.M[1].obsID)
        if has_packed_genotypes
            if length(mme.M) != 1
                error("storage=:stream MVP supports one genotype category only.")
            end
            Mi = mme.M[1]
            if length(unique(mme.obsID)) != length(mme.obsID)
                error("storage=:stream MVP requires one phenotype record per individual (no repeated IDs).")
            end
            if mme.obsID != Mi.obsID
                error("storage=:stream MVP requires exact genotype/phenotype ID match and order. Please reorder phenotypes to match genotype IDs.")
            end
            printstyled("storage=:stream is enabled; genotype alignment is skipped and original ID order is used.\n",bold=false,color=:green)
        else
            align_genotypes(mme,output_heritability,single_step_analysis; shared_genotypes)
        end
    end
    # initiate Mixed Model Equations and check starting values
    init_mixed_model_equations(mme,df,starting_value)
    shared_genotypes && !is_unit_weights(mme.invweights) &&
        error("shared_genotypes=true currently requires unit residual weights to avoid a weighted genotype copy.")
    if mme.M != 0
        for Mi in mme.M
            if Mi.storage_mode == :stream
                if any(mme.invweights .!= one(eltype(mme.invweights)))
                    error("storage=:stream MVP supports unit residual weights only.")
                end
            end
        end
    end
    # Memory guardrail for marker allocations:
    # - Runs after genotype alignment and MME initialization so nObs/nMarkers/weights
    #   reflect the actual training analysis.
    # - Estimates marker-path memory per genotype category (X, weighted copies, and
    #   block matrices when fast_blocks is used).
    # - Compares estimate to memory_guard_ratio * Sys.total_memory() and applies
    #   policy from memory_guard (:error => stop, :warn => continue with warning,
    #   :off => skip check).
    if mme.M != 0
        guard_mode = (memory_guard isa Symbol) ? memory_guard : Symbol(memory_guard)
        has_nonunit_weights = any(mme.invweights .!= one(eltype(mme.invweights)))
        total_memory_bytes = Sys.total_memory()

        for Mi in mme.M
            bytes_per_value = Mi.storage_mode == :stream ? sizeof(Float32) : sizeof(eltype(Mi.genotypes))
            est = estimate_marker_memory(Mi.nObs,Mi.nMarkers;
                                         element_bytes=bytes_per_value,
                                         has_nonunit_weights=has_nonunit_weights,
                                         block_starts=mme.MCMCinfo.fast_blocks,
                                         storage_mode=Mi.storage_mode)
            # RRM builds no block arrays.
            copies_dense_blocks = RRM == false && Mi.storage_mode === :dense &&
                                  mme.MCMCinfo.fast_blocks != false && !uses_dense_block_views(Mi.method)
            copied_block_bytes = copies_dense_blocks ? est.bytes_X : Int128(0)
            retained_extra = shared_genotypes ?
                max(Int128(genotype_storage_report(Mi).backing_matrix_bytes) - est.bytes_X, Int128(0)) : Int128(0)
            geno_name = (Mi.name == false ? "geno" : string(Mi.name))
            if Mi.storage_mode == :stream
                context_str =
                    "geno=$geno_name, storage=:stream, nObs=$(Mi.nObs), nMarkers=$(Mi.nMarkers), precision=Float32, "*
                    "decode_buffer=$(format_bytes_human(est.bytes_decode_buffer)), "*
                    "packed_row_buffer=$(format_bytes_human(est.bytes_packed_row_buffer)), "*
                    "marker_means=$(format_bytes_human(est.bytes_marker_means)), "*
                    "xpRinvx=$(format_bytes_human(est.bytes_xpRinvx))"
            else
                context_str =
                    "geno=$geno_name, storage=:dense, nObs=$(Mi.nObs), nMarkers=$(Mi.nMarkers), precision=$(eltype(Mi.genotypes)), "*
                    "X=$(format_bytes_human(est.bytes_X)), "*
                    "xRinvArray=$(format_bytes_human(est.bytes_xRinvArray)), "*
                    "XRinvArray=$(format_bytes_human(est.bytes_XRinvArray)), "*
                    "XpRinvX=$(format_bytes_human(est.bytes_XpRinvX)), "*
                    "xpRinvx=$(format_bytes_human(est.bytes_xpRinvx))"
            end

            copies_dense_blocks && (context_str *= ", XArray=$(format_bytes_human(copied_block_bytes))")
            shared_genotypes && (context_str *= ", retained_parent_extra=$(format_bytes_human(retained_extra))")
            packed_extra = if packed_fast_blocks || metal_extension !== nothing
                bytes = if metal_extension === nothing
                    starts = mme.MCMCinfo.fast_blocks
                    workspace_bytes = cpu_fast_block_workspace_bytes(Mi.stream_backend, starts)
                    if packed_multitrait
                        width, _ = fast_block_gram_shape(Mi.stream_backend, starts)
                        workspace_bytes += 2 * sizeof(Float64) * Int128(width) * mme.nModels
                    end
                    workspace_bytes
                elseif packed_multitrait
                    if packed_fast_blocks
                        metal_extension.mt_fast_block_workspace_bytes(Mi.stream_backend, mme.MCMCinfo.fast_blocks, mme.nModels)
                    else
                        metal_extension.mt_workspace_bytes(Mi.stream_backend, packed_block_size, mme.nModels)
                    end
                elseif packed_fast_blocks
                    metal_extension.fast_block_workspace_bytes(Mi.stream_backend, mme.MCMCinfo.fast_blocks)
                else
                    metal_extension.workspace_bytes(Mi.stream_backend, packed_block_size)
                end
                context_str *= ", packed_compute=$packed_compute, workspace=$(format_bytes_human(bytes))"
                bytes
            else
                Int128(0)
            end
            if packed_multitrait
                trait_bytes = Int128(mme.nModels) *
                              (6 * sizeof(Float32) * Int128(Mi.nMarkers) + sizeof(Float64) * Int128(Mi.nObs))
                context_str *= ", trait_state=$(format_bytes_human(trait_bytes))"
                packed_extra += trait_bytes
                if has_marker_annotations(Mi)
                    annotation_bytes = Base.summarysize(Mi.annotations)
                    context_str *= ", annotation_state=$(format_bytes_human(annotation_bytes))"
                    packed_extra += annotation_bytes
                end
            end
            check_marker_memory_guard!(;
                                       mode=guard_mode,
                                       ratio=memory_guard_ratio,
                                       estimated_bytes=est.bytes_total + copied_block_bytes + retained_extra + packed_extra,
                                       total_memory_bytes=total_memory_bytes,
                                       context_string=context_str)
        end
    end
    ############################################################################
    # MCMC
    ############################################################################
    describe(mme)
    if RRM == false
        packed_workspace = nothing
        if packed_fast_blocks || metal_extension !== nothing
            compute_label = metal_extension === nothing ? "CPU" : "Metal"
            println("Preparing packed $compute_label workspace.")
            flush(stdout)
            backend = only(mme.M).stream_backend
            setup_seconds = @elapsed packed_workspace = if metal_extension === nothing
                make_cpu_fast_block_workspace(backend, mme.MCMCinfo.fast_blocks, packed_gram_cache)
            elseif packed_multitrait
                if packed_fast_blocks
                    metal_extension.make_mt_fast_block_workspace(backend, mme.MCMCinfo.fast_blocks, packed_gram_cache, mme.nModels)
                else
                    metal_extension.make_mt_workspace(backend, packed_block_size, mme.nModels)
                end
            elseif packed_fast_blocks
                metal_extension.make_fast_block_workspace(backend, mme.MCMCinfo.fast_blocks, packed_gram_cache)
            else
                metal_extension.make_workspace(backend, packed_block_size)
            end
            println("Packed $compute_label workspace setup completed in ", round(setup_seconds; digits=3), " seconds.")
        end
        try
            mme.output = MCMC_BayesianAlphabet(mme, df; packed_workspace)
        finally
            if packed_workspace isa CPUPackedFastBlockWorkspace
                release_cpu_fast_block_buffers!(packed_workspace)
            end
        end
    else
        mme.output=MCMC_BayesianAlphabet_RRM(mme,df,
                                  Φ                        = RRM,
                                  burnin                   = burnin,
                                  outFreq                  = printout_frequency,
                                  output_samples_frequency = output_samples_frequency,
                                  update_priors_frequency  = update_priors_frequency,
                                  output_folder            = mme.MCMCinfo.output_folder,
                                  nIter                    = chain_length)
    end

    ############################################################################
    # Save output to text files
    ############################################################################
    for (key,value) in mme.output
      CSV.write(output_folder*"/"*replace(key," "=>"_")*".txt",value)
    end

    if mme.M != 0
        for Mi in mme.M
            if Mi.name == "GBLUP"
                mv("marker_effects_variance_"*Mi.name*".txt","genetic_variance(REML)_"*Mi.name*".txt")
            end
        end
    end
    printstyled("\n\nThe version of Julia and Platform in use:\n\n",bold=true)
    versioninfo()
    printstyled("\n\nThe analysis has finished. Results are saved in the returned ",bold=true)
    printstyled("variable and text files. MCMC samples are saved in text files.\n\n\n",bold=true)

    # make MCMC samples for indirect marker effect
    if causal_structure != false

        #generate the MCMC sample file for indirect and direct effect file.
        generate_indirect_marker_effect_sample(mme.lhsVec,output_folder,causal_structure,"structure_coefficient_MCMC_samples.txt")
        generate_overall_marker_effect_sample(mme.lhsVec,output_folder,causal_structure)

        # generate marker effet file for direct, indirect, and overall effect
        generate_marker_effect(mme.lhsVec, output_folder,causal_structure,"direct")
        generate_marker_effect(mme.lhsVec, output_folder,causal_structure,"indirect")
        generate_marker_effect(mme.lhsVec, output_folder,causal_structure,"overall")
    end

    return mme.output

end
################################################################################
# Print out Model or MCMC information
################################################################################
"""
    describe(model::MME)

* Print out model information.
"""
function describe(model::MME;data=false)
    if size(model.mmeRhs)==() && data != false
      solve(model,data)
    end
    printstyled("\nA Linear Mixed Model was build using model equations:\n\n",bold=true)
    for i in model.modelVec
        println(i)
    end
    println()
    printstyled("Model Information:\n\n",bold=true)
    @printf("%-15s %-12s %-10s %11s\n","Term","C/F","F/R","nLevels")

    random_effects=Array{AbstractString,1}()
    if model.pedTrmVec != 0
    for i in model.pedTrmVec
        push!(random_effects,split(i,':')[end])
    end
    end
    for i in model.rndTrmVec
      for j in i.term_array
          push!(random_effects,split(j,':')[end])
      end
    end

    terms=[]
    for i in model.modelTerms
    term    = split(i.trmStr,':')[end]
    if term in terms
        continue
    else
        push!(terms,term)
    end

    nLevels = i.nLevels
    fixed   = (term in random_effects) ? "random" : "fixed"
    factor  = (nLevels==1) ? "covariate" : "factor"

    if term =="intercept"
        factor="factor"
    elseif length(split(term,'*'))!=1
        factor="interaction"
    end

    @printf("%-15s %-12s %-10s %11s\n",term,factor,fixed,nLevels)
    end
    println()
    if model.MCMCinfo != false && model.MCMCinfo.printout_model_info == true
        getMCMCinfo(model)
    end
end

"""
    getMCMCinfo(model::MME)

* (internal function) Print out MCMC information.
"""
function getMCMCinfo(mme)
    if mme.MCMCinfo == false
        printstyled("MCMC information is not available\n\n",bold=true)
        return
    end
    MCMCinfo = mme.MCMCinfo
    printstyled("MCMC Information:\n\n",bold=true)
    @printf("%-30s %20s\n","chain_length",MCMCinfo.chain_length)
    @printf("%-30s %20s\n","burnin",MCMCinfo.burnin)
    @printf("%-30s %20s\n","starting_value",mme.sol != false ? "true" : "false")
    @printf("%-30s %20d\n","printout_frequency",MCMCinfo.printout_frequency)
    @printf("%-30s %20d\n","output_samples_frequency",MCMCinfo.output_samples_frequency)
    @printf("%-30s %20s\n","saved_draws",MCMCinfo.nSavedDraws === nothing ? "not checked" : string(MCMCinfo.nSavedDraws))
    @printf("%-30s %20s\n","output_marker_effect_samples",MCMCinfo.output_marker_effect_samples ? "true" : "false")
    # @printf("%-30s %20s\n","constraint",MCMCinfo.constraint ? "true" : "false")
    @printf("%-30s %19s\n","constraint on residual variance",mme.R.constraint ? "true" : "false")
    if mme.M != 0
        for Mi in mme.M
            geno_name = Mi.name
            @printf("%-30s %5s\n","constraint on marker effect variance for $geno_name",Mi.G.constraint ? "true" : "false")
        end
    end
    @printf("%-30s %20s\n","missing_phenotypes",MCMCinfo.missing_phenotypes ? "true" : "false")
    @printf("%-30s %20d\n","update_priors_frequency",MCMCinfo.update_priors_frequency)
    @printf("%-30s %20s\n","seed",MCMCinfo.seed)

    printstyled("\nHyper-parameters Information:\n\n",bold=true)
    for i in mme.rndTrmVec
        thisterm= join(i.term_array, ",")
        if mme.nModels == 1
            @printf("%-30s %20s\n","random effect variances ("*thisterm*"):",Float64.(round.(inv(i.GiNew.val),digits=3)))
        else
            @printf("%-30s\n","random effect variances ("*thisterm*"):")
            Base.print_matrix(stdout,round.(inv(i.GiNew.val),digits=3))
            println()
        end
    end
    if mme.pedTrmVec!=0
        polygenic_pos = findfirst(i -> i.randomType=="A", mme.rndTrmVec)
    end
    if mme.pedTrmVec!=0
        @printf("%-30s\n","genetic variances (polygenic):")
        Base.print_matrix(stdout,round.(inv(mme.rndTrmVec[polygenic_pos].Gi.val),digits=3))
        println()
    end
    if mme.nModels == 1
        @printf("%-30s %20.3f\n","residual variances:", mme.R.val)
    else
        @printf("%-30s\n","residual variances:")
        Base.print_matrix(stdout,round.(mme.R.val,digits=3))
        println()
    end

    printstyled("\nGenomic Information:\n\n",bold=true)
    if mme.M != false
        print(MCMCinfo.single_step_analysis ? "incomplete genomic data" : "complete genomic data")
        println(MCMCinfo.single_step_analysis ? " (i.e., single-step analysis)" : " (i.e., non-single-step analysis)")
        for Mi in mme.M
            println()
            @printf("%-30s %20s\n","Genomic Category", Mi.name)
            @printf("%-30s %20s\n","Method",Mi.method)
            for Mi in mme.M
                if Mi.genetic_variance.val != false
                    if mme.nModels == 1 && mme.MCMCinfo.RRM == false
                        @printf("%-30s %20.3f\n","genetic variances (genomic):",Mi.genetic_variance.val)
                    else
                        @printf("%-30s\n","genetic variances (genomic):")
                        Base.print_matrix(stdout,round.(Mi.genetic_variance.val,digits=3))
                        println()
                    end
                end
                if !(Mi.method in ["GBLUP"])
                    if mme.nModels == 1 && mme.MCMCinfo.RRM == false
                        @printf("%-30s %20.3f\n","marker effect variances:",Mi.G.val)
                    else
                        @printf("%-30s\n","marker effect variances:")
                        Base.print_matrix(stdout,round.(Mi.G.val,digits=3))
                        println()
                    end
                end
                if !(Mi.method in ["RR-BLUP","BayesL","GBLUP"])
                    if mme.nModels == 1 && mme.MCMCinfo.RRM == false
                        if Mi.annotations !== false && Mi.π isa AbstractVector
                            pi_min = minimum(Mi.π)
                            pi_mean = sum(Mi.π) / length(Mi.π)
                            pi_max = maximum(Mi.π)
                            pi_summary = @sprintf("%.3f / %.3f / %.3f", pi_min, pi_mean, pi_max)
                            @printf("%-30s %20s\n","π_j (min/mean/max)",pi_summary)
                        else
                            pi_display = (Mi.method != "BayesR" && Mi.annotations === false && Mi.π isa AbstractVector) ? Mi.π[1] : Mi.π
                            @printf("%-30s %20s\n","π",pi_display)
                        end
                    else
                        println("\nΠ: (Y(yes):included; N(no):excluded)\n")
                        print(string.(mme.lhsVec))
                        @printf("%20s\n","probability")
                        for (i,j) in Mi.π
                            i = replace(string.(i),"1.0"=>"Y","0.0"=>"N")
                            print(i)
                            @printf("%20s\n",j)
                        end
                        println()
                    end
                    @printf("%-30s %20s\n","estimatePi",Mi.estimatePi ? "true" : "false")
                end
                @printf("%-30s %20s\n","estimate_scale",Mi.G.estimate_scale ? "true" : "false")
            end
        end
    end
    printstyled("\nDegree of freedom for hyper-parameters:\n\n",bold=true)
    @printf("%-30s %20.3f\n","residual variances:",mme.R.df)
    for randomeffect in mme.rndTrmVec
        if randomeffect.randomType != "A"
            @printf("%-30s %20.3f\n","random effect variances:",randomeffect.Gi.df)
        end
    end
    if mme.pedTrmVec!=0
        # polygenic_pos = findfirst(i -> i.randomType=="A", mme.rndTrmVec)
        @printf("%-30s %20.3f\n","polygenic effect variances:",mme.rndTrmVec[polygenic_pos].Gi.df)
    end
    if mme.M!=0
        for Mi in mme.M
            @printf("%-30s %20.3f\n","marker effect variances:",Mi.G.df)
        end
    end
    @printf("\n\n\n")
end
