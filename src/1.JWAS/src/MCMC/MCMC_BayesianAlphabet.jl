################################################################################
#MCMC for RR-BLUP, GBLUP, BayesABC, and conventional (no markers) methods
################################################################################
function MCMC_BayesianAlphabet(mme,df; packed_workspace=nothing, mixing=nothing, restart=nothing)
    ############################################################################
    chain_length             = mme.MCMCinfo.chain_length
    burnin                   = mme.MCMCinfo.burnin
    output_samples_frequency = mme.MCMCinfo.output_samples_frequency
    output_folder            = mme.MCMCinfo.output_folder
    invweights               = mme.invweights
    has_categorical_trait    = "categorical"         ∈ mme.traits_type
    has_binary_trait         = "categorical(binary)" ∈ mme.traits_type
    has_censored_trait       = "censored"            ∈ mme.traits_type
    causal_structure         = mme.causal_structure
    is_multi_trait           = mme.nModels != 1
    impute_missing           = is_multi_trait && mme.MCMCinfo.missing_phenotypes
    has_nonunit_weights      = !is_multi_trait && invweights !== false && !is_unit_weights(invweights)
    fast_blocks              = mme.MCMCinfo.fast_blocks
    ############################################################################
    # Categorical Traits (starting values for maker effects defaulting to 0s)
    ############################################################################
    if has_categorical_trait || has_censored_trait || has_binary_trait
        lower_bound,upper_bound,category_obs = categorical_censored_traits_setup!(mme,df) #initialize: mme.thresholds, lower_bound, upper_bound, liability(=mme.ySparse)
    end
    ############################################################################
    # Working Variables
    # 1) samples at current iteration (starting values default to zeros)
    # 2) posterior mean and variance at current iteration (zeros at the beginning)
    # 3) ycorr: phenotypes corrected for all effects
    ############################################################################
    #location parameters
    #mme.sol (its starting values were set in runMCMC)
    mme.solMean, mme.solMean2 = _posterior_moments(mme.sol)
    #residual variance
    mme.meanVare, mme.meanVare2 = _posterior_moments(mme.R.val)

    #polygenic effects (pedigree), e.g, Animal+ Maternal
    if mme.pedTrmVec != 0
       mme.G0Mean, mme.G0Mean2 = _posterior_moments(mme.Gi)
    end
    #marker effects
    if mme.M != 0
        for Mi in mme.M
            #Mi.α  (starting values were set in get_genotypes)
            if Mi.storage_mode == :stream
                Mi.mArray,Mi.mRinvArray = false,false
                Mi.mpRinvm = Mi.stream_backend.xpRinvx
                Mi.MArray = Mi.MRinvArray = Mi.MpRinvM = false
            else
                use_views = Mi.method == "BayesC" || (fast_blocks !== false && uses_dense_block_views(Mi))
                mGibbs    = GibbsMats(Mi.genotypes,invweights;fast_blocks=mme.MCMCinfo.fast_blocks,use_views)
                Mi.mArray,Mi.mRinvArray,Mi.mpRinvm  = mGibbs.xArray,mGibbs.xRinvArray,mGibbs.xpRinvx
                if fast_blocks != false
                    Mi.MArray  = mGibbs.XArray
                    Mi.MRinvArray = mGibbs.XRinvArray
                    Mi.MpRinvM = mGibbs.XpRinvX
                end
            end

            if Mi.method=="BayesB" #α=β.*δ
                Mi.G.val        = fill(Mi.G.val,Mi.nMarkers) #a scalar in BayesC but a vector in BayeB
            end
            if Mi.method=="BayesL"         #in the MTBayesLasso paper
                # The local scale has mean 4*(ntraits+1). Check the global
                # covariance again after division, which can underflow.
                T = mme.MCMCinfo.double_precision ? Float64 : Float32
                dimension = Mi.ntraits == 1 ? 0 : Mi.ntraits
                Mi.G.val = checked_covariance(Mi.G.val / (4 * (Mi.ntraits + 1)),
                                              dimension, "BayesL global G for $(Mi.name)", T)
                if Mi.G.estimate_variance
                    Mi.G.scale = variance_scale(Mi.G.val, Mi.G.df, "BayesL G for $(Mi.name)", T;
                                                constraint=Mi.G.constraint)
                end
                gammaDist = Gamma((Mi.ntraits + 1)/2, 8)
                Mi.gammaArray = rand(gammaDist,Mi.nMarkers)
            end
            if Mi.method=="GBLUP"
                GBLUP_setup(Mi)
            end
            # Preserve the supported mixture states chosen for the starting effects.
            if Mi.method != "BayesR"
                Mi.β = copy.(Mi.α)
            end
            if Mi.δ === false
                Mi.δ = [ones(eltype(Mi.α[trait]), Mi.nMarkers) for trait in 1:Mi.ntraits]
            end
            Mi.meanAlpha = _posterior_zeros.(Mi.α)
            Mi.meanAlpha2 = _posterior_zeros.(Mi.α)
            Mi.meanDelta          = Mi.method == "BayesR" ? [zeros(Float64, Mi.nMarkers) for _ in 1:Mi.ntraits] :
                                                           zero.(Mi.δ)
            # BayesB stores a separate G for each marker and skips this summary.
            Mi.meanVara, Mi.meanVara2 = _posterior_moments(Mi.method == "BayesB" ? mme.R.val : Mi.G.val)
            Mi.meanScaleVara, Mi.meanScaleVara2 = _posterior_moments(Mi.G.scale)
            if is_multi_trait
                if Mi.G.constraint
                    # Independent trait sweeps take marginal exclusion probabilities.
                    Mi.π = Mi.method == "BayesC" && Mi.π isa AbstractDict ?
                        [sum(p for (s, p) in Mi.π if iszero(s[t]); init=0.0) for t in 1:Mi.ntraits] :
                        zeros(Mi.ntraits)
                else
                    Mi.π = copy(Mi.π)
                end
            end
            Mi.mean_pi = is_multi_trait && !Mi.estimatePi ? copy(Mi.π) : _posterior_zeros(Mi.π)
            Mi.mean_pi2 = _posterior_zeros(Mi.π)
            if Mi.method == "BayesR"
                Mi.meanDeltaClass = [zeros(Float64, Mi.nMarkers, length(BAYESR_GAMMA)) for traiti = 1:Mi.ntraits]
                if mme.MCMCinfo.printout_model_info == true
                    printstyled("BayesR gamma: $(Float64.(BAYESR_GAMMA))\n", bold=false, color=:green)
                    printstyled("BayesR starting pi: $(Float64.(Mi.π))\n", bold=false, color=:green)
                    expected_counts = round.(Mi.nMarkers .* Float64.(Mi.π), digits=2)
                    printstyled("BayesR expected class counts: $(expected_counts)\n", bold=false, color=:green)
                end
            end
        end
    end
    #phenotypes corrected for all effects
    ycorr = vec(Matrix(mme.ySparse)-mme.X*mme.sol)
    if mme.M != 0
        for Mi in mme.M
            for traiti in 1:Mi.ntraits
                if Mi.α[traiti] != zero(Mi.α[traiti])
                    trait_range = (traiti-1)*Mi.nObs+1 : traiti*Mi.nObs
                    if Mi.storage_mode == :stream
                        tmp = Vector{eltype(ycorr)}(undef, Mi.nObs)
                        streaming_mul_alpha!(tmp,Mi.stream_backend,Mi.α[traiti])
                        view(ycorr,trait_range) .-= tmp
                    else
                        ycorr[trait_range] = ycorr[trait_range] - Mi.genotypes*Mi.α[traiti]
                    end
                end
            end
        end
    end
    ############################################################################
    #More on Multi-Trait
    ############################################################################
    if is_multi_trait
        wArray = Array{Union{Array{Float64,1},Array{Float32,1}}}(undef,mme.nModels)
        for traiti = 1:mme.nModels
            startPosi             = (traiti-1)*length(mme.obsID)  + 1
            ptr                   = pointer(ycorr,startPosi)
            wArray[traiti]        = unsafe_wrap(Array,ptr,length(mme.obsID))
        end

        # Use observed-data precision until the first residual covariance draw.
        Ri         = mkRi(mme,df,invweights)
        dropzeros!(Ri)
    end
    ############################################################################
    # Starting values for SEM
    ############################################################################
    outfile = Dict{String,IOStream}()
    causal_structure_outfile = nothing
    completed = 0
    try
        if causal_structure != false
            # wArray already has the starting location and marker effects removed.
            Y,Λy,causal_structure_outfile = SEM_setup(mme.ySparse,causal_structure)
        end
        output_MCMC_samples_setup(mme,chain_length-burnin,output_samples_frequency,
                                  output_folder*"/MCMC_samples"; outfile)
    ############################################################################
    # MCMC (starting values for sol (zeros);  mme.RNew; G0 are used)
    ############################################################################
    if mme.pedTrmVec!=0
        polygenic_pos = findfirst(i -> i.randomType=="A", mme.rndTrmVec)
    end
    # Initialize all transient buffers before loading the saved transition state.
    if !isnothing(restart)
        completed = prepare_checkpoint!(restart, mme, ycorr, packed_workspace)
    end
    @showprogress desc="running MCMC ..." for iter=(completed+1):chain_length
        ########################################################################
        # 0. Categorical and censored traits
        ########################################################################
        if has_categorical_trait || has_censored_trait || has_binary_trait
            sample_liabilities!(mme,ycorr,lower_bound,upper_bound) #update liability(=mme.ySparse) and ycorr
            categorical_trait_sample_threshold!(mme,lower_bound,upper_bound,category_obs) #update mme.thresholds,lower_bound,upper_bound
        end
        ########################################################################
        # 1. Non-Marker Location Parameters
        ########################################################################
        # 1.1 Update Left-hand-side of MME
        if is_multi_trait
            mme.mmeLhs = mme.X'Ri*mme.X #normal equation, Ri is changed
            dropzeros!(mme.mmeLhs)
        end
        addVinv(mme)
        # 1.2 Update Right-hand-side of MME
        observed_data_locations = iter == 1 || !mme.R.estimate_variance
        if impute_missing && !observed_data_locations
            ycorr[:] = sampleMissingResiduals(mme, ycorr)
        end
        ycorr[:] = ycorr + mme.X*mme.sol
        if is_multi_trait
            mme.mmeRhs =  mme.X'Ri*ycorr
        elseif has_nonunit_weights
            # Apply weights to the residuals before the sparse matrix product.
            mme.mmeRhs = mme.X' * (invweights .* ycorr)
        else
            mme.mmeRhs = mme.X' * ycorr
        end
        # 1.3 Gibbs sampler
        if is_multi_trait
            Gibbs(mme.mmeLhs,mme.sol,mme.mmeRhs)
        else
            Gibbs(mme.mmeLhs,mme.sol,mme.mmeRhs,mme.R.val)
        end

        ycorr[:] = ycorr - mme.X*mme.sol
        if impute_missing && observed_data_locations
            # Refresh missing residuals using the updated location effects.
            ycorr[:] = sampleMissingResiduals(mme, ycorr)
        end
        ########################################################################
        # 2. Marker Effects
        ########################################################################
        if mme.M !=0
            for i in 1:length(mme.M)
                Mi=mme.M[i]
                ########################################################################
                # Marker Effects
                ########################################################################
                if is_multi_trait && Mi.storage_mode === :stream && Mi.method == "BayesC"
                    packed_mt_bayesc_sweep!(packed_workspace, Mi, wArray, mme.R.val)
                elseif Mi.method in ["BayesC","BayesB","BayesA"]
                    locus_effect_variances = (Mi.method == "BayesC" ? fill(Mi.G.val,Mi.nMarkers) : Mi.G.val)
                    if is_multi_trait
                        if Mi.G.constraint==true
                            megaBayesABC!(Mi,wArray,mme.R.val,locus_effect_variances)
                        else
                            if fast_blocks == false
                                MTBayesABC!(Mi,wArray,mme.R.val,locus_effect_variances,mme.nModels)
                            else
                                MTBayesABC_block!(Mi,wArray,mme.R.val,locus_effect_variances,invweights,mme.MCMCinfo.independent_blocks)
                            end
                        end
                    elseif Mi.storage_mode === :stream
                        packed_bayesc_sweep!(packed_workspace,Mi,ycorr,mme.R.val,locus_effect_variances)
                        isnothing(mixing) || mixing_path!(mixing,packed_workspace,Mi,ycorr,mme.R.val)
                    elseif fast_blocks == false
                        BayesABC!(Mi,ycorr,mme.R.val,locus_effect_variances)
                    else
                        BayesABC_block!(Mi,ycorr,mme.R.val,locus_effect_variances,invweights,mme.MCMCinfo.independent_blocks)
                    end
                elseif Mi.method == "BayesR"
                    if is_multi_trait
                        if fast_blocks === false
                            MTBayesR!(Mi, wArray, mme.R.val)
                        else
                            MTBayesR_block!(Mi, wArray, mme.R.val, invweights, mme.MCMCinfo.independent_blocks)
                        end
                    elseif Mi.storage_mode === :stream
                        packed_bayesr_sweep!(packed_workspace, Mi, ycorr, mme.R.val, iter, burnin)
                    elseif fast_blocks == false
                        BayesR!(Mi, ycorr, mme.R.val)
                    else
                        BayesR_block!(Mi, ycorr, mme.R.val, invweights, iter, burnin, mme.MCMCinfo.independent_blocks)
                    end
                elseif !is_multi_trait && Mi.method in GAUSSIAN_BLOCK_METHODS
                    if Mi.storage_mode === :stream
                        packed_gaussian_sweep!(packed_workspace, Mi, ycorr, mme.R.val)
                    elseif fast_blocks !== false
                        Gaussian_block!(Mi, ycorr, mme.R.val, invweights)
                    elseif Mi.method == "BayesL"
                        BayesL!(Mi, ycorr, mme.R.val)
                    else
                        BayesC0!(Mi, ycorr, mme.R.val)
                    end
                elseif Mi.method =="RR-BLUP"
                    if Mi.G.constraint==true
                        megaBayesC0!(Mi,wArray,mme.R.val)
                    else
                        MTBayesC0!(Mi,wArray,mme.R.val)
                    end
                elseif Mi.method == "BayesL"
                    if Mi.G.constraint==true
                        megaBayesL!(Mi,wArray,mme.R.val)
                    else
                        MTBayesL!(Mi,wArray,mme.R.val)
                    end
                elseif Mi.method == "GBLUP"
                    if is_multi_trait
                        if Mi.G.constraint==true
                            megaGBLUP!(Mi,wArray,mme.R.val,invweights)
                        else
                            MTGBLUP!(Mi,wArray,ycorr,mme.R.val,invweights)
                        end
                    else
                        GBLUP!(Mi,ycorr,mme.R.val,invweights)
                    end
                end
                ########################################################################
                # Marker Inclusion Probability
                ########################################################################
                if Mi.estimatePi == true
                    if has_marker_annotations(Mi)
                        if isnothing(mixing)
                            update_marker_annotation_model!(Mi)
                        else
                            centered_probit!(mixing.coefficients, Mi, Mi.annotations)
                        end
                    elseif is_multi_trait
                        if Mi.method == "BayesR"
                            Mi.π = sample_bayesr_joint_pi(Mi.δ)
                        elseif Mi.G.constraint==true
                            Mi.π = [samplePi(sum(Mi.δ[i]), Mi.nMarkers) for i in 1:mme.nModels]
                        else
                            samplePi(Mi.δ,Mi.π) #samplePi(deltaArray,Mi.π,labels)
                        end
                    elseif Mi.method == "BayesR"
                        Mi.π .= samplePi(Mi.δ[1], length(Mi.π))
                    else
                        pi_sample = samplePi(sum(Mi.δ[1]), Mi.nMarkers)
                        if Mi.π isa AbstractVector
                            Mi.π .= pi_sample
                        else
                            Mi.π = pi_sample
                        end
                    end
                end
                ########################################################################
                # Variance of Marker Effects
                ########################################################################
                if Mi.G.estimate_variance
                    sample_marker_effect_variance(Mi)
                end
                # BayesL local scales are latent variables even when the global variance is fixed.
                if Mi.method == "BayesL"
                    covariance = Mi.G.constraint ? Diagonal(Mi.G.val) : Mi.G.val
                    sampleGammaArray!(Mi.gammaArray, Mi.α, covariance)
                end
                if Mi.G.estimate_variance && !mme.MCMCinfo.double_precision && Mi.method != "BayesB"
                    Mi.G.val = Float32.(Mi.G.val)
                end
                ########################################################################
                # Scale Parameter in Priors for Marker Effect Variances
                ########################################################################
                if Mi.G.estimate_scale == true
                    if !is_multi_trait
                        a = size(Mi.G.val,1)*Mi.G.df/2   + 1
                        b = sum(Mi.G.df ./ (2*Mi.G.val)) + 1
                        Mi.G.scale = rand(Gamma(a,1/b))
                    end
                end
            end
        end
        ########################################################################
        # 3. Non-marker Variance Components
        ########################################################################

        ########################################################################
        # 3.1 Variance of Non-marker Random Effects
        # e.g, i.i.d; polygenic effects (pedigree)
        ########################################################################
        isempty(mme.rndTrmVec) || sampleVCs(mme,mme.sol)
        ########################################################################
        # 3.2 Residual Variance
        ########################################################################
        if mme.R.estimate_variance == true
            if is_multi_trait
                mme.R.val = sample_variance(wArray, length(mme.obsID),
                                        mme.R.df, mme.R.scale,
                                        invweights,mme.R.constraint;
                                        binary_trait_index=has_binary_trait ? findall(x->x=="categorical(binary)", mme.traits_type) : false)
                Ri    = kron(inv(mme.R.val),spdiagm(0=>invweights))
            else #single trait
                if !has_categorical_trait && !has_binary_trait # fixed =1 for single categorical/binary trait
                    mme.ROld  = mme.R.val
                    mme.R.val = sample_variance(ycorr,length(ycorr), mme.R.df, mme.R.scale, invweights)
                end
            end
            if mme.MCMCinfo.double_precision == false
                mme.R.val = Float32.(mme.R.val)
            end
        end
        ########################################################################
        # 4. Causal Relationships among Phenotypes (Structure Equation Model)
        ########################################################################
        if is_multi_trait && causal_structure != false
            sample4λ,sample4λ_vec = get_Λ(Y,mme.R.val,ycorr,Λy,mme.ySparse,causal_structure) #no missing phenotypes
        end
        ########################################################################
        # 5. Save MCMC samples
        ########################################################################
        output_marker_trace!(mme, outfile, iter)
        if iter>burnin && (iter-burnin)%output_samples_frequency == 0
            #MCMC samples from posterior distributions
            nsamples       = (iter-burnin)/output_samples_frequency
            if mme.pedTrmVec!=0
                polygenic_effects_variance = inv(mme.rndTrmVec[polygenic_pos].Gi.val) 
            else
                polygenic_effects_variance=false 
            end
            output_posterior_mean_variance(mme, nsamples, polygenic_effects_variance)
            output_MCMC_samples(mme,mme.R.val,polygenic_effects_variance,outfile)
             if causal_structure != false
                 writedlm(causal_structure_outfile,sample4λ_vec',',')
             end
        end
        ########################################################################
        # 3.2 Printout
        ########################################################################
        if !isnothing(restart) && checkpoint_due(restart, iter, chain_length)
            foreach(flush, values(outfile))
            save_checkpoint!(restart, mme, ycorr, iter)
        end
        if iter%mme.MCMCinfo.printout_frequency==0 && iter>burnin
            println("\nPosterior means at iteration: ",iter)
            println("Residual variance: ",round.(mme.meanVare,digits=6))
        end
    end

    ############################################################################
    # After MCMC
    ############################################################################
    finally
        foreach(close, values(outfile))
        isnothing(causal_structure_outfile) || close(causal_structure_outfile)
    end
    if methods == "GBLUP"
        for Mi in mme.M
            mv(output_folder*"/MCMC_samples_marker_effects_variances"*"_"*Mi.name*".txt",
               output_folder*"/MCMC_samples_genetic_variance(REML)"*"_"*Mi.name*".txt")
        end
    end

    output=output_result(mme,output_folder,
                         mme.solMean,mme.meanVare,
                         mme.pedTrmVec!=0 ? mme.G0Mean : false,
                         mme.solMean2,mme.meanVare2,
                         mme.pedTrmVec!=0 ? mme.G0Mean2 : false)
    if !isnothing(restart)
        previous = div(max(0,completed-burnin), output_samples_frequency)
        total = div(chain_length-burnin, output_samples_frequency)
        output["MCMC continuation"] = DataFrame(first_pass=[completed+1],
            last_pass=[chain_length], previous_draws=[previous], new_draws=[total-previous])
    end
    return output
end
