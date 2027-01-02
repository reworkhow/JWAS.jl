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
include("markers/annotation_validation.jl")
include("markers/annotation_design.jl")
include("markers/bayesc_probit.jl")
include("types.jl")
include("mcmc_schedule.jl")
include("binary_marker_traces.jl")
include("marker_traces.jl")
include("variance_priors.jl")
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
include("markers/packed_cpu_decoder.jl")
include("markers/readgenotypes.jl")
include("markers/BayesianAlphabet/BayesABC.jl")
include("markers/packed_gram_cache.jl")
include("markers/packed_fast_blocks_cpu.jl")
include("markers/local_bayesc.jl")
include("markers/packed_local_bayesc.jl")
include("MCMC/centered_probit.jl")
include("MCMC/staged_bayesc.jl")
include("MCMC/better_mixing.jl")
include("MCMC/checkpoint.jl")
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

export BayesCProbit, LocalBayesC
export build_model,set_covariate,set_random,add_genotypes,get_genotypes
export prepare_packed_genotypes,prepare_streaming_genotypes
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
    runMCMC(model::MME, df::DataFrame;
        #Data
        heterogeneous_residuals           = false,
        #MCMC
        resume_from                       = nothing,
        additional_iterations::Union{Nothing,Integer} = nothing,
        chain_length::Union{Nothing,Integer} = nothing,
        starting_value                    = false,
        burnin::Union{Nothing,Integer}      = nothing,
        output_samples_frequency::Union{Nothing,Integer} = nothing,
        update_priors_frequency::Integer  = 0,
        #Methods
        single_step_analysis            = false,
        pedigree                        = false,
        fitting_J_vector                = true,
        categorical_trait               = false,
        censored_trait                  = false,
        causal_structure                = false,
        missing_phenotypes              = true,
        #Genomic Prediction
        outputEBV                       = isnothing(resume_from),
        output_heritability             = isnothing(resume_from),
        prediction_equation             = false,
        #MISC
        seed                            = false,
        printout_model_info             = true,
        printout_frequency              = nothing,
        big_memory                      = false,
        double_precision                = infer_run_double_precision(model),
        checkpoint_file                 = :auto,
        checkpoint_frequency::Integer   = 0,
        better_mixing::Bool             = !isnothing(resume_from),
        staged_proposals::Bool          = false,
        local_exchanges::Bool           = false,
        better_mixing_window            = nothing,
        better_mixing_rounds            = nothing,
        fast_blocks                     = isnothing(additional_iterations) ? better_mixing : nothing,
        independent_blocks              = false,
        shared_genotypes                = :auto,
        compute::Symbol                 = :cpu,
        packed_block_size::Int           = 256,
        packed_gram_cache                = :auto,
        local_bayesc                    = nothing,
        memory_guard                    = :error,
        memory_guard_ratio              = 0.80,
        ##MCMC samples (defaut to marker effects and hyperparametes (variance components))
        output_folder                     = "results",
        output_marker_effect_samples::Union{Bool,Nothing} = isnothing(resume_from) ? nothing : false,
        marker_trace_frequency::Union{Nothing,Integer} = nothing,
        marker_trace_format::Symbol        = :text,
        disk_guard_ratio::Real             = 0.80,
        output_samples_for_all_parameters = false,
        ##for deprecated JWAS
        methods                         = "conventional (no markers)",
        Pi                              = nothing,
        estimatePi                      = false)

**Run MCMC for Bayesian Linear Mixed Models with or without estimation of variance components.**

* Markov chain Monte Carlo
    * The first `burnin` iterations are discarded at the beginning of a MCMC chain of length `chain_length`.
    * Posterior summaries and parameter samples use every `output_samples_frequency` post-burn-in pass.
      The default for fast blocks is `max(1, div(passes - burnin, 1000))` using complete outer passes.
      Ordinary and random-regression fits use `max(1, div(chain_length, 1000))`.
      At least one draw must remain. The result `output["MCMC metadata"]` and `MCMC_metadata.txt`
      give the effective pass count, retained draws, marker trace count and estimated trace bytes.
    * `marker_trace_format=:text` writes comma-delimited samples. Use `:binary` for a lossless
      `.jwas` file per genotype term and trait. Each draw uses the smallest of three encodings.
      Read it with `read_marker_effects` or `each_marker_draw`, or pass the file directly to `GWAS`.
    * `marker_trace_frequency` independently sets the interval in post-burn-in passes between
      marker-effect samples. It defaults to `output_samples_frequency`. SEM requires matching intervals.
      Set `output_marker_effect_samples=false` to keep marker summaries without writing effect traces.
      Marker-effect traces estimated at 1 GiB or more trigger a warning. JWAS continues without prompting.
      Before fitting and during sampling, the remaining marker traces, including per-SNP variance
      and pi samples, must fit within `disk_guard_ratio` (default 0.80) of available output disk space.
      Other files, including marker variances, pi and breeding values, follow `output_samples_frequency`.
    * Set `starting_value` here for non-marker location parameters in `getNames(model)` order.
      Set marker starts separately with `get_genotypes(starting_value=...)`, in retained
      marker order for trait 1, then trait 2, and so on. Starts default to zero and
      must be finite at the precision used by the sampler.
    * Leave `update_priors_frequency=0`. Updating the prior from the same
      chain's posterior summaries is unsupported. Sampling variance
      components under their specified priors is unaffected.
* Methods
    * Single step analysis is allowed if `single_step_analysis` = `true` and `pedigree` is provided.
    * Miscellaneous Options
        * Multi-trait marker models require `missing_phenotypes=true` (the default)
          for partially observed records. Structural equation models require complete
          records because they disable imputation.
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
  * `shared_genotypes=:auto` shares an eligible dense BayesC matrix or contiguous views
    when training or prediction IDs are in genotype order. JWAS aligns each selection
    separately and copies irregular or repeated rows as needed. This optimization
    requires one matching-precision genotype term and unit weights, without single-step
    or random regression. Use `true` to require sharing or `false` for conventional
    alignment. The separate `copy_genotypes` option in `get_genotypes` protects input data.
  * BayesC block residual updates use in-place BLAS with multipliers matching the genotype element type; floating-point rounding can change seeded trajectories.
  * If `seed`, defaulting to `false`, is provided, a reproducible sequence of numbers will be generated for random number generation.
  * If `big_memory`=true, defaulting to `false`, a machine with  lots of memory is assumed which may speed up the analysis.
  * `fast_blocks` enables block marker updates. It can be `false`, `true`, a numeric block size, or a vector of explicit marker block starts such as `[1, 501, 1201]`. With a numeric or automatic block size, JWAS divides `chain_length` by the block size to determine the number of outer passes. `burnin` and `output_samples_frequency` count outer passes, so choose values that leave at least one saved draw.
    Explicit starts use the requested chain length directly. The startup display
    shows actual passes and retained draws. JWAS warns if a fast-block run saves
    fewer than ten posterior draws. No sampling settings are adjusted by the warning.
  * `independent_blocks=false` keeps the exact sequential fast-block sweep. Set `independent_blocks=true` only when `fast_blocks != false` and you explicitly want the approximate mode that updates blocks from a sweep-level residual snapshot before reconciling all block changes.
  * `compute=:cpu` (default) works with dense and packed genotypes. For experimental
    Apple GPU acceleration, load Metal and use `compute=:metal` with `storage=:packed`.
    Both devices read the same packed file. The original keyword `packed_compute`
    remains supported. If you supply both names, their values must agree.
  * `packed_block_size` sets the tile width for ordinary Metal sweeps.
  * Fresh fits default to `chain_length=100` and `burnin=0`. Default packed
    HMC with fixed effects only and EBV, heritability and marker traces off
    saves `checkpoint.jwas` at completion. Set `checkpoint_file=nothing` to
    opt out or a positive `checkpoint_frequency` for periodic saves.
  * Rebuild the same model and use `resume_from="results/checkpoint.jwas"`
    with `additional_iterations=4000` to add 4,000 outer passes. This inherits
    burn-in, thinning and block width. Summaries stay cumulative. Load only
    trusted files. See [Continuing an HMC chain](@ref).
  * `better_mixing=false` keeps the specified sampler and priors. With
    `better_mixing=true`, JWAS groups identical annotation profiles, integrates
    out the liabilities, slice samples the centered intercept and jointly updates
    the slopes with HMC. This requires single-trait packed CPU BayesC with binary
    annotations and ordered fast blocks. Omitting `fast_blocks`
    with mixing enabled selects `true` (automatic width). Supply a positive
    integer to fix the width. Without an explicit annotation sampler,
    `true` uses `BayesCProbit()` with a standard Normal intercept
    and an inverse-gamma(3, 0.08) prior for the shared slope variance.
    An explicit slope variance prior or fixed slope SD takes precedence.
    See [Annotated BayesC](@ref) for restrictions and diagnostics.
  * `staged_proposals=true` adds joint proposals for marker states, marker
    variance and annotation parameters. Adaptation requires at least 500 burn-in
    passes. `local_exchanges=true` adds joint updates of nearby marker sets.
    Both default to `false` and require `better_mixing=true`. Each adds work
    per pass and may not reduce time to convergence. Enable both to reproduce
    the v3.8.0 sampler.
  * `better_mixing_window` sets the SNP window for either optional move
    (default 384), independently of the Gibbs block width. Set
    `better_mixing_rounds` only for local exchanges (default 8 per window).
  * `local_bayesc=LocalBayesC()` adds local marker-set updates to the ordered
    single-trait packed CPU BayesC sweep. The default `nothing` leaves it unchanged.
    An explicit Gram cache path uses a second file with suffix `.shifted` when
    the window origins differ.
  * `packed_gram_cache=:auto` saves and reuses the within-block Gram matrices for
    packed fast blocks on CPU and Metal. JWAS checks compatibility and available
    space and can continue in memory when automatic caching is unavailable.
    Use `nothing` to disable disk caching or specify a file path for strict cache
    validation. Dense and ordinary fits ignore `:auto` and reject explicit paths.
  * `memory_guard` controls the marker-memory precheck before MCMC (`:error`, `:warn`, `:off`; default `:error`).
  * `memory_guard_ratio` sets the allowed fraction of `Sys.total_memory()` for the precheck (default `0.80`).
"""
function runMCMC(mme::MME,df;
                #Data
                heterogeneous_residuals           = false,
                #MCMC
                resume_from                       = nothing,
                additional_iterations::Union{Nothing,Integer} = nothing,
                chain_length::Union{Nothing,Integer} = nothing,
                starting_value                    = false,
                burnin::Union{Nothing,Integer}      = nothing,
                output_samples_frequency::Union{Nothing,Integer} = nothing,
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
                outputEBV                       = isnothing(resume_from),
                output_heritability             = isnothing(resume_from),
                prediction_equation             = false,
                #MISC
                seed                            = false,
                printout_model_info             = true,
                printout_frequency              = nothing,
                big_memory                      = false,
                double_precision                = infer_run_double_precision(mme),
                checkpoint_file                 = :auto,
                checkpoint_frequency::Integer   = 0,
                better_mixing::Bool             = !isnothing(resume_from),
                staged_proposals::Bool          = false,
                local_exchanges::Bool           = false,
                better_mixing_window            = nothing,
                better_mixing_rounds            = nothing,
                fast_blocks                     = isnothing(additional_iterations) ? better_mixing : nothing,
                shared_genotypes::Union{Bool,Symbol} = :auto,
                independent_blocks              = false,
                compute::Union{Nothing,Symbol}   = nothing,
                packed_compute::Union{Nothing,Symbol} = nothing,
                packed_block_size::Int           = 256,
                packed_gram_cache::Union{Nothing,Symbol,AbstractString} = :auto,
                local_bayesc::Union{Nothing,LocalBayesC} = nothing,
                memory_guard                    = :error,
                memory_guard_ratio::Float64     = 0.80,
                #MCMC samples (defaut to marker effects and hyperparametes (variance componets))
                output_folder                     = "results",
                output_marker_effect_samples::Union{Bool,Nothing} = isnothing(resume_from) ? nothing : false,
                marker_trace_frequency::Union{Nothing,Integer} = nothing,
                marker_trace_format::Symbol        = :text,
                disk_guard_ratio::Real             = 0.80,
                output_samples_for_all_parameters = false,
                #for deprecated JWAS
                methods                         = "conventional (no markers)",
                Pi                              = nothing,
                estimatePi                      = false,
                estimate_scale                   = false, #this has been moved to get_genotypes()
                estimate_variance               = true,   #this has been moved to build_MME() and set_random()
                categorical_trait               = false,  #this has been moved to build_model()
                censored_trait                  = false)  #this has been moved to build_model()

    expected_pass = nothing
    if isnothing(additional_iterations)
        chain_length = something(chain_length, 100)
        burnin = something(burnin, 0)
    else
        chain_length, burnin, output_samples_frequency, fast_blocks, expected_pass =
            continuation_schedule(resume_from, additional_iterations, chain_length,
                                  burnin, output_samples_frequency, fast_blocks)
    end
    isnothing(printout_frequency) && (printout_frequency = chain_length + 1)
    iszero(update_priors_frequency) ||
        throw(ArgumentError("Updating priors from the same MCMC chain is unsupported. Use update_priors_frequency=0."))
    if compute !== nothing && packed_compute !== nothing && compute !== packed_compute
        throw(ArgumentError("Conflicting compute and packed_compute values. Specify only compute=:cpu or compute=:metal."))
    end
    device = something(compute, packed_compute, :cpu)
    device in (:cpu, :metal) ||
        throw(ArgumentError("compute (formerly packed_compute) must be :cpu or :metal."))
    packed_block_size > 0 || throw(ArgumentError("packed_block_size must be positive."))
    if fast_blocks !== false && mme.M != 0 && any(Mi -> Mi.method in GAUSSIAN_BLOCK_METHODS, mme.M)
        (mme.nModels == 1 && length(mme.M) == 1 && RRM == false && independent_blocks == false) ||
            throw(ArgumentError("BayesL and RR-BLUP fast blocks require sequential single-trait updates with one genotype term and no RRM."))
    end
    has_packed_genotypes = mme.M != 0 && any(geno -> geno.storage_mode === :stream, mme.M)
    packed_fast_blocks = fast_blocks != false && has_packed_genotypes
    packed_multitrait = mme.nModels > 1 && has_packed_genotypes
    if packed_gram_cache isa Symbol
        packed_gram_cache === :auto ||
            throw(ArgumentError("packed_gram_cache must be :auto, nothing, or a file path."))
    elseif packed_gram_cache !== nothing
        packed_fast_blocks ||
            throw(ArgumentError("packed_gram_cache requires storage=:packed and fast_blocks."))
        isempty(packed_gram_cache) && throw(ArgumentError("packed_gram_cache must be a nonempty path."))
    end
    metal_extension = nothing
    if device === :metal || packed_fast_blocks
        packed_mode = device === :metal ? "compute=:metal" : "Packed CPU fast blocks"
        (has_packed_genotypes && length(mme.M) == 1 &&
         only(mme.M).method in PACKED_MARKER_METHODS && !only(mme.M).isGRM) ||
            throw(ArgumentError("$packed_mode requires one storage=:packed genotype term using BayesA, BayesB, BayesC, BayesR, BayesL, or RR-BLUP."))
        if packed_multitrait && (only(mme.M).method != "BayesC" || only(mme.M).G.constraint)
            throw(ArgumentError("$packed_mode in a multi-trait model requires BayesC with constraint=false."))
        end
        (independent_blocks == false && RRM == false &&
         single_step_analysis == false && double_precision == false) ||
            throw(ArgumentError("$packed_mode requires sequential Float32 updates without RRM or single-step analysis."))
    end
    if RRM !== false && mme.M != 0 && any(mi -> mi.annotations isa ProbitAnnotations, mme.M)
        throw(ArgumentError("BayesCProbit does not support random regression."))
    end
    automatic_probit = nothing
    if better_mixing
        isnothing(local_bayesc) || throw(ArgumentError(
            "Use local_exchanges=true instead of local_bayesc with better_mixing=true."))
        local_bayesc = mixing_window_config(staged_proposals, local_exchanges,
                                             better_mixing_window, better_mixing_rounds)
        automatic_probit = validate_better_mixing(mme, device, fast_blocks, independent_blocks,
            local_bayesc, staged_proposals, burnin, heterogeneous_residuals, causal_structure)
    elseif staged_proposals || local_exchanges
        throw(ArgumentError("staged_proposals and local_exchanges require better_mixing=true."))
    elseif !isnothing(better_mixing_window) || !isnothing(better_mixing_rounds)
        throw(ArgumentError("better_mixing_window and better_mixing_rounds require better_mixing=true."))
    elseif !isnothing(local_bayesc)
        validate_local_bayesc(local_bayesc, mme, device, fast_blocks, independent_blocks)
    end
    use_packed_scan = better_mixing || !isnothing(local_bayesc)
    exchange_enabled = better_mixing ? local_exchanges : !isnothing(local_bayesc)
    if device === :metal
        if isdefined(Base, :get_extension)
            metal_extension = Base.get_extension(@__MODULE__, :JWASMetalExt)
        end
        metal_extension === nothing &&
            throw(ArgumentError("compute=:metal requires the optional Metal extension. Install and load Metal on an Apple GPU with Julia 1.10 or later."))
    end

    if shared_genotypes === :auto
        eligible = mme.M != 0 && length(mme.M) == 1 &&
                   only(mme.M).method == "BayesC" &&
                   only(mme.M).storage_mode === :dense && !only(mme.M).isGRM &&
                   only(mme.M).genotypes isa Matrix{double_precision ? Float64 : Float32} &&
                   !single_step_analysis && RRM == false && !heterogeneous_residuals
        shared_genotypes = eligible ? :auto : false
    elseif !(shared_genotypes isa Bool)
        throw(ArgumentError("shared_genotypes must be :auto, true, or false."))
    elseif mme.M == 0
        shared_genotypes = false
    end
    if shared_genotypes !== false
        validate_shared_genotypes(mme; single_step_analysis, RRM, double_precision)
    end

    #for deprecated JWAS fucntions
    ############################################################################
    if mme.M != 0
        for Mi in mme.M
            if Mi.name == false
                Mi.name              = "geno"
                Mi.pi_omitted        = Pi === nothing
                Mi.π                 = initial_marker_pi(methods, Mi.ntraits, Pi)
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
    # Select a new output folder. Create it only after validating the schedule.
    ############################################################################
    myfolder,folderi = output_folder, 1
    while ispath(output_folder)
        printstyled("The folder $output_folder already exists.\n",bold=false,color=:red)
        output_folder = myfolder*string(folderi)
        folderi += 1
    end
    restart = checkpoint_options(checkpoint_file, checkpoint_frequency, resume_from,
        mme, better_mixing, staged_proposals, local_exchanges, starting_value,
        outputEBV, output_heritability, output_marker_effect_samples, output_folder, expected_pass)
    ############################################################################
    # Save MCMC arguments in MCMCinfo
    ############################################################################
    mme.MCMCinfo = MCMCinfo(heterogeneous_residuals,
                   chain_length,burnin,output_samples_frequency,output_marker_effect_samples !== false,nothing,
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
    df_whole,train_index = make_dataframes(df,mme; is_sem=causal_structure !== false)
    schedule = resolve_mcmc_schedule(mme, chain_length, burnin, output_samples_frequency,
                                     fast_blocks, RRM; training_rows=single_step_analysis ? length(train_index) : nothing)
    output_samples_frequency = schedule.output_samples_frequency
    marker_trace_frequency = something(marker_trace_frequency, output_samples_frequency)
    mme.MCMCinfo.chain_length = schedule.passes
    mme.MCMCinfo.output_samples_frequency = output_samples_frequency
    mme.MCMCinfo.fast_blocks = schedule.fast_blocks
    mme.MCMCinfo.block_summary = schedule.block_summary
    trace = with_mixing_annotations(mme, automatic_probit) do
        plan_marker_traces(mme, output_marker_effect_samples, marker_trace_frequency,
                           disk_guard_ratio, causal_structure !== false; format=marker_trace_format)
    end
    mme.MCMCinfo.marker_trace = trace

    mkdir(output_folder)
    printstyled("The folder $output_folder is created to save results.\n",bold=false,color=:green)
    phenotypes_id_file = joinpath(output_folder,"IDs_for_individuals_with_phenotypes.txt")
    writedlm(phenotypes_id_file,unique(mme.obsID))
    printstyled("Phenotypes for ",length(train_index)," observations are used in the analysis. ",
                "These individual IDs are saved in the file $phenotypes_id_file.\n",bold=false,color=:green)
    set_default_priors_for_variance_components(mme,df_whole)  #check priors (set default priors)
    T = double_precision ? Float64 : Float32
    causal_structure !== false && (mme.R.constraint = true)
    prepare_variance!(mme.R, mme.nModels == 1 ? 0 : mme.nModels, "Residual R", T)
    mme.ROld = mme.R.val

    if mme.M!=0
        if single_step_analysis == true
            SSBRrun(mme,df_whole,train_index,big_memory)
        end
        set_marker_hyperparameters_variances_and_pi(mme)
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
        #no missing phenotypes and residual covariance for identifiability
        mme.MCMCinfo.missing_phenotypes = false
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
            end
        end
        for random_term in mme.rndTrmVec
            random_term.Vinv      = tofloat64_if_needed(random_term.Vinv)
        end
    end
    for term in mme.rndTrmVec
        initialize_random_covariance!(term, term.prior_mean, T)
        term.randomType == "A" && (mme.Gi = term.Gi.val)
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
                error("storage=:packed supports one genotype category only.")
            end
            Mi = mme.M[1]
            if length(unique(mme.obsID)) != length(mme.obsID)
                error("storage=:packed requires one phenotype record per individual (no repeated IDs).")
            end
            if mme.obsID != Mi.obsID
                error("storage=:packed requires exact genotype/phenotype ID match and order. Please reorder phenotypes to match genotype IDs.")
            end
            printstyled("Using storage=:packed with compute=:$device. Genotype and phenotype IDs match in file order.\n",bold=false,color=:green)
        else
            align_genotypes(mme,output_heritability,single_step_analysis; shared_genotypes)
        end
    end
    # initiate Mixed Model Equations and check starting values
    init_mixed_model_equations(mme,df,starting_value)
    shared_genotypes === true && !is_unit_weights(mme.invweights) &&
        error("shared_genotypes=true currently requires unit residual weights to avoid a weighted genotype copy.")
    if mme.M != 0
        for Mi in mme.M
            if Mi.storage_mode == :stream
                if any(mme.invweights .!= one(eltype(mme.invweights)))
                    error("storage=:packed supports unit residual weights only.")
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
                                         ntraits=RRM == false ? Mi.ntraits : size(RRM, 2),
                                         has_nonunit_weights=has_nonunit_weights,
                                         block_starts=mme.MCMCinfo.fast_blocks,
                                         storage_mode=Mi.storage_mode)
            # RRM builds no block arrays.
            copies_dense_blocks = RRM == false && Mi.storage_mode === :dense &&
                                  mme.MCMCinfo.fast_blocks != false && !uses_dense_block_views(Mi)
            copied_block_bytes = copies_dense_blocks ? est.bytes_X : Int128(0)
            retained_extra = shared_genotypes !== false ?
                max(Int128(genotype_storage_report(Mi).backing_matrix_bytes) - est.bytes_X, Int128(0)) : Int128(0)
            geno_name = (Mi.name == false ? "geno" : string(Mi.name))
            if Mi.storage_mode == :stream
                context_str =
                    "geno=$geno_name, storage=:packed, nObs=$(Mi.nObs), nMarkers=$(Mi.nMarkers), precision=Float32, "*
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

            context_str *= ", marker_moments=$(format_bytes_human(est.bytes_marker_moments))"
            copies_dense_blocks && (context_str *= ", XArray=$(format_bytes_human(copied_block_bytes))")
            shared_genotypes !== false && (context_str *= ", retained_parent_extra=$(format_bytes_human(retained_extra))")
            packed_extra = if Mi.storage_mode === :stream
                bytes = if metal_extension === nothing && !packed_fast_blocks
                    cpu_ordinary_workspace_bytes(Mi.stream_backend)
                elseif metal_extension === nothing
                    starts = mme.MCMCinfo.fast_blocks
                    workspace_bytes = use_packed_scan ?
                        packed_local_bytes(Mi.stream_backend, local_bayesc, schedule.block_summary.width;
                                           mixing=better_mixing, local_exchanges=exchange_enabled) :
                        cpu_fast_block_workspace_bytes(Mi.stream_backend, starts)
                    better_mixing && (workspace_bytes += better_mixing_bytes(Mi, local_bayesc, staged_proposals))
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
                context_str *= ", compute=$device, workspace=$(format_bytes_human(bytes))"
                bytes
            else
                Int128(0)
            end
            if packed_multitrait
                # α, β, δ and meanDelta. Marker moments are included in est above.
                trait_bytes = Int128(mme.nModels) *
                              (4 * sizeof(Float32) * Int128(Mi.nMarkers) + sizeof(Float64) * Int128(Mi.nObs))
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
    warn_short_block_schedule(schedule.block_summary)
    if RRM == false
        packed_workspace = nothing
        if has_packed_genotypes && !packed_fast_blocks && metal_extension === nothing
            packed_workspace = CPUPackedOrdinaryWorkspace(only(mme.M).stream_backend)
        elseif packed_fast_blocks || metal_extension !== nothing
            compute_label = metal_extension === nothing ? "CPU" : "Metal"
            println("Preparing packed $compute_label workspace.")
            flush(stdout)
            backend = only(mme.M).stream_backend
            if packed_fast_blocks && packed_gram_cache === :auto
                packed_gram_cache = AutoGramCache(disk_guard_ratio, output_folder,
                                                 trace.estimated_bytes + trace.parameter_bytes)
            end
            setup_seconds = @elapsed packed_workspace = if use_packed_scan
                PackedLocalBayesC(backend, local_bayesc, schedule.block_summary.width, packed_gram_cache;
                                  mixing=better_mixing, local_exchanges=exchange_enabled)
            elseif metal_extension === nothing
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
            if better_mixing
                with_mixing_annotations(mme, automatic_probit) do
                    ann = only(mme.M).annotations
                    mixing = BetterMixing(packed_workspace, ann; staged_proposals)
                    mixing_info(staged_proposals, local_exchanges)
                    mme.output = MCMC_BayesianAlphabet(mme, df; packed_workspace, mixing, restart)
                    mixing_report!(mme.output, mixing, ann, packed_workspace)
                end
            else
                mme.output = MCMC_BayesianAlphabet(mme, df; packed_workspace)
            end
            if packed_workspace isa PackedLocalBayesC && !isnothing(packed_workspace.config)
                w = packed_workspace
                mme.output["Local BayesC"] = DataFrame(
                    width=[w.config.width], rounds=[w.local_exchanges ? w.config.rounds : 0],
                    every=[w.local_exchanges ? w.config.every : 0],
                    sweeps=[w.sweep], local_passes=[w.local_passes], attempts=[w.attempts],
                    changes=[w.changes], setup_seconds=[setup_seconds],
                    workspace_bytes=[packed_local_bytes(w.plain.backend, w.config, w.inner;
                        mixing=better_mixing, local_exchanges=w.local_exchanges)])
            end
        finally
            if packed_workspace isa Union{CPUPackedOrdinaryWorkspace,CPUPackedFastBlockWorkspace,PackedLocalBayesC}
                release_cpu_buffers!(packed_workspace)
            end
        end
    else
        mme.output=MCMC_BayesianAlphabet_RRM(mme,df,
                                  Φ                        = RRM,
                                  burnin                   = burnin,
                                  outFreq                  = printout_frequency,
                                  output_samples_frequency = output_samples_frequency,
                                  output_folder            = mme.MCMCinfo.output_folder,
                                  nIter                    = schedule.passes)
    end

    ############################################################################
    # Save output to text files
    ############################################################################
    mme.output["MCMC metadata"] = DataFrame(
        requested_chain_length=[chain_length], effective_passes=[schedule.passes],
        burnin=[burnin], output_samples_frequency=[output_samples_frequency],
        retained_draws=[schedule.retained_draws], marker_trace_frequency=[trace.frequency],
        marker_trace_format=[string(trace.format)], marker_trace_draws=[trace.draws],
        estimated_marker_trace_bytes=[trace.estimated_bytes],
        estimated_marker_parameter_bytes=[trace.parameter_bytes])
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
    # Structural coefficients are shared, but each genotype term has its own marker traces.
    if causal_structure != false && mme.M != 0
        for Mi in mme.M
            generate_indirect_marker_effect_sample(mme.lhsVec, output_folder, causal_structure,
                "structure_coefficient_MCMC_samples.txt"; genotype_name=Mi.name)
            generate_overall_marker_effect_sample(mme.lhsVec, output_folder, causal_structure;
                genotype_name=Mi.name)
            for effect in ("direct", "indirect", "overall")
                generate_marker_effect(mme.lhsVec, output_folder, causal_structure, effect;
                    genotype_name=Mi.name, marker_summary=mme.output["marker effects " * Mi.name])
            end
        end
    end

    printstyled("\n\nThe version of Julia and Platform in use:\n\n",bold=true)
    versioninfo()
    printstyled("\n\nThe analysis has finished. Results are saved in the returned ",bold=true)
    printstyled("variable and output files.\n\n\n",bold=true)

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
    if isnothing(MCMCinfo.block_summary)
        @printf("%-30s %20s\n","chain_length",MCMCinfo.chain_length)
        @printf("%-30s %20s\n","burnin",MCMCinfo.burnin)
        @printf("%-30s %20d\n","output_samples_frequency",MCMCinfo.output_samples_frequency)
    else
        print_block_schedule(stdout, MCMCinfo.block_summary, MCMCinfo.independent_blocks)
    end
    @printf("%-30s %20s\n","starting_value",mme.sol != false ? "true" : "false")
    @printf("%-30s %20d\n","printout_frequency",MCMCinfo.printout_frequency)
    @printf("%-30s %20s\n","output_marker_effect_samples",MCMCinfo.output_marker_effect_samples ? "true" : "false")
    if !isnothing(MCMCinfo.marker_trace) && MCMCinfo.marker_trace.draws > 0
        @printf("%-30s %20d\n","marker_trace_frequency",MCMCinfo.marker_trace.frequency)
        @printf("%-30s %20s\n","marker_trace_format",string(MCMCinfo.marker_trace.format))
        @printf("%-30s %20s\n","estimated marker trace size",format_bytes_human(MCMCinfo.marker_trace.estimated_bytes))
    end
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
                    elseif Mi.method == "BayesR"
                        println("\nBayesR class pairs (1 = zero, 2 = small, 3 = medium, 4 = large)")
                        @printf("%-30s %20s\n", join(mme.lhsVec, ", "), "probability")
                        for (state, probability) in zip(ANNOTATED_BAYESR_MT_STATES, Mi.π)
                            @printf("%-30s %20g\n", string(state), probability)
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
