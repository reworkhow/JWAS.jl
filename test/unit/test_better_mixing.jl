using Test, JWAS, Random, DataFrames, CSV

@testset "Opt-in mixing with packed single-trait BayesC" begin
    mktempdir() do root
        rng = MersenneTwister(31819)
        n, m = 69, 393   # Partial last block and windows on both grids
        ids = ["row$i" for i in 1:n]
        markers = ["snp$i" for i in 1:m]
        X = rand(rng, 0:2, n, m)
        X[:,386] = X[:,2]
        X[5,35] = 9
        file = joinpath(root,"genotypes.csv")
        CSV.write(file, hcat(DataFrame(ID=ids), DataFrame(X,markers)))
        packed = prepare_packed_genotypes(file; quality_control=false,
                                          output_prefix=joinpath(root,"G"))
        data = DataFrame(ID=ids, y=randn(rng,n))
        A = Float64[isodd(j ÷ k) for j in 1:m, k in (1,4,7)]
        prior = BayesCProbit(intercept_mean=-2.1,intercept_sd=0.5,slope_sd=0.2)

        function withmodel(f, config; estimate_variance=true, residual=true, annotations=A,
                           annotation_storage=:auto, Pi=0.985)
            options = isnothing(config) ? (;) : (; annotation_sampler=config)
            global mixing_test_term = get_genotypes(packed,0.02; storage=:packed, method="BayesC",
                Pi, G_is_marker_variance=true, estimate_variance, estimatePi=true,
                annotations, annotation_storage, options...)
            model = nothing
            try
                model = build_model("y = intercept + mixing_test_term",1.0; estimate_variance=residual)
                return f(model)
            finally
                isnothing(model) || close(model)
                close(mixing_test_term)
            end
        end

        @testset "Reject unsupported configurations before creating output" begin
            invalid = joinpath(root,"invalid")
            opts = (; better_mixing=true, burnin=500, chain_length=16*520, fast_blocks=16,
                    output_folder=invalid, output_samples_frequency=1)
            for cfg in (BayesCProbit(sweeps=2), BayesCProbit(slope_sd=0.2,sweeps=2),
                        (BayesCProbit(slope_sd=0.2,sampler=s) for s in (:mean,:slice,:liability))...)
                withmodel(cfg) do model
                    @test_throws ArgumentError runMCMC(model, copy(data); opts...)
                end
            end
            for extra in ((;annotations=false), (;annotations=A ./ 2),
                          (;annotations=A ./ 2,annotation_storage=:dense))
                withmodel(nothing; extra...) do model
                    @test_throws ArgumentError runMCMC(model,copy(data); opts...)
                end
            end
            withmodel(nothing) do model
                mi = only(model.M)
                raw = mi.annotations
                mi.π[1] = -0.2
                @test_throws ArgumentError runMCMC(model,copy(data); opts...)
                mi.π[1] = 0.985
                @test_throws ArgumentError runMCMC(model,copy(data); opts...,disk_guard_ratio=0.0)
                @test mi.annotations === raw
            end
            for extra in ((;estimate_variance=false), (;residual=false))
                withmodel(prior; extra...) do model
                    @test_throws ArgumentError runMCMC(model, copy(data); opts...)
                end
            end
            withmodel(prior) do model
                for extra in ((;fast_blocks=false), (;fast_blocks=0), (;fast_blocks=16.0),
                        (;better_mixing_window=0), (;better_mixing_window=m+1),
                        (;better_mixing_window=true), (;better_mixing_window=16.5),
                        (;better_mixing_rounds=0), (;better_mixing_rounds=-1),
                        (;better_mixing_rounds=true), (;better_mixing_rounds=2.5),
                        (;better_mixing=false,better_mixing_window=13),
                        (;better_mixing=false,better_mixing_rounds=3),
                        (;fast_blocks=[1,17]), (;burnin=499), (;local_bayesc=LocalBayesC()),
                        (;compute=:metal), (;independent_blocks=true), (;double_precision=true),
                        (;heterogeneous_residuals=true), (;single_step_analysis=true))
                    @test_throws ArgumentError runMCMC(model, copy(data); merge(opts,extra)...)
                end
                @test_throws TypeError runMCMC(model, copy(data); opts...,better_mixing=:light)
            end
            @test !ispath(invalid)
        end

        function fit(label, cfg, passes; burnin=500, seed=1271, frequency=1, inputs=(;),
                     fast_blocks=16, expected_prior="InverseGamma(3, 0.08)", kwargs...)
            folder = joinpath(root,label)
            # nothing here means omit the keyword entirely from the public call.
            blocks = isnothing(fast_blocks) ? (;) : (;fast_blocks)
            interval = isnothing(frequency) ? (;) : (;output_samples_frequency=frequency)
            inner = (isnothing(fast_blocks) || fast_blocks === true) ? isqrt(n) : fast_blocks
            window = get(kwargs,:better_mixing_window,384)
            rounds = get(kwargs,:better_mixing_rounds,8)
            withmodel(cfg; inputs...) do model
                original = only(model.M).annotations
                out = runMCMC(model,copy(data); chain_length=inner*passes,burnin,seed,blocks...,
                    output_folder=folder, interval...,
                    output_marker_effect_samples=false,outputEBV=false,output_heritability=false,
                    printout_model_info=false,packed_gram_cache=nothing,kwargs...)
                next = rand(UInt64,4)
                mi = only(model.M)
                ann = mi.annotations
                @test ann === original
                @test only(mi.α) == only(mi.β) .* only(mi.δ)
                if haskey(out,"Better mixing")
                    resolved = something(cfg, BayesCProbit())
                    if isnothing(cfg)
                        @test ann isa JWAS.MarkerAnnotations
                        @test mixing_test_term.annotations isa JWAS.MarkerAnnotations
                    else
                        @test cfg === ann.probit
                        @test sum(ann.groups.selected) == count(isone,only(mi.δ))
                    end
                    settings = only(eachrow(out["Better mixing prior"]))
                    @test settings.intercept_mean == resolved.intercept_mean
                    @test settings.intercept_sd == resolved.intercept_sd
                    @test settings.slope_variance_prior == (isnothing(resolved.slope_sd) ?
                          expected_prior : "Fixed SD $(resolved.slope_sd)")
                    @test isfinite(ann.variance) && ann.variance > 0
                    @test ann.mu ≈ A*ann.coefficients[2:end] .+ ann.coefficients[1]
                    @test mi.π ≈ JWAS._probit_exclusion.(ann.mu)
                    meta = only(eachrow(out["MCMC metadata"]))
                    @test meta.output_samples_frequency == something(frequency, 1)
                    @test (meta.effective_passes,meta.retained_draws) == (passes,div(passes-burnin,meta.output_samples_frequency))
                    summary = only(eachrow(out["Better mixing"]))
                    @test summary.adaptation_passes == 500
                    @test summary.inner_block_width == inner
                    @test (summary.exchange_window,summary.exchange_rounds) == (window,rounds)
                    @test summary.separate_sweep == (window % inner != 0 || (window ÷ 2) % inner != 0)
                    @test model.MCMCinfo.fast_blocks == collect(1:inner:m)
                    @test summary.hmc_attempts == passes
                    @test summary.global_stages == 24 && summary.slope_stages == 8
                    @test 0 <= summary.hmc_accepted <= passes
                    @test 0 <= summary.global_accepted <= summary.global_attempts
                    @test 0 <= summary.slope_accepted <= summary.slope_attempts
                    if (inner,window,rounds) == (16,384,8)
                        @test min(summary.hmc_accepted,summary.global_accepted,summary.slope_accepted) > 0
                    end
                    @test summary.global_attempts + summary.slope_attempts == passes-1
                    exchanges = only(eachrow(out["Local BayesC"]))
                    @test (exchanges.width,exchanges.rounds,exchanges.local_passes) == (window,rounds,passes-1)
                    # For 393 markers, widths 384 and 13 give equal window counts on either origin.
                    @test exchanges.attempts == cld(m,window)*rounds*(passes-1)
                    rule = out["Better mixing slopes"]
                    @test rule.slope == 1:3
                    @test rule.prevalence ≈ vec(sum(A,dims=1)) ./ m
                    @test sum(rule.probability) ≈ 1 && minimum(rule.probability) >= 0.05/3
                    @test all(0 .<= rule.center .<= 1) && all(0.06 .<= rule.step .<= 0.2)
                    for name in ("Better mixing","Better mixing slopes","Better mixing prior")
                        @test CSV.read(joinpath(folder, replace(name," "=>"_")*".txt"),DataFrame) == out[name]
                    end
                    draws = CSV.read(joinpath(folder,"MCMC_samples_annotation_mixing_test_term.txt"),DataFrame)
                    @test nrow(draws) == meta.retained_draws
                    @test draws.selected[end] == count(isone,only(mi.δ))
                    @test last(draws.slope_variance) == ann.variance
                    @test isfile(joinpath(folder,"MCMC_samples_pi_mixing_test_term.txt")) == !resolved.compact
                    @test model.MCMCinfo.marker_trace.parameter_row_bytes ==
                          (length(ann.coefficients)+3)*26 + (resolved.compact ? 0 : m*26+1)
                    if isnothing(resolved.slope_sd)
                        @test allunique(draws.slope_variance)
                        @test all(x -> isfinite(x) && x > 0, draws.slope_variance)
                    else
                        @test all(draws.slope_variance .== resolved.slope_sd^2)
                    end
                    return (;rule,draws,next,summary=out["Better mixing"])
                end
                @test !haskey(out,"Better mixing prior")
                @test !haskey(out,"Local BayesC") && !haskey(out,"Better mixing slopes")
                if isnothing(cfg)
                    @test typeof(ann) === JWAS.MarkerAnnotations
                    @test fieldnames(typeof(ann)) == (:design_matrix,:coefficients,:mean_coefficients,
                        :mean_coefficients2,:variance,:liability,:mu,:thresholds,:lower_bound,
                        :upper_bound,:shuffle_annotations,:order,:work,:nsteps,:nclasses,:snp_pi)
                    @test keys(model.MCMCinfo.marker_trace) == (:frequency,:draws,:ratio,:format,:buffer,
                        :row_bytes,:header_bytes,:parameter_row_bytes,:estimated_bytes,:parameter_frequency,:parameter_bytes)
                    @test isfile(joinpath(folder,"MCMC_samples_pi_mixing_test_term.txt"))
                end
                return (files=Dict(name=>read(joinpath(folder,name)) for name in readdir(folder)),next=next)
            end
        end
        @testset "Fast blocks and exchange windows resolve independently" begin
            defaults = fit("defaults",prior,512;better_mixing=true)
            @test defaults == fit("explicit_defaults",prior,512;better_mixing=true,
                                    better_mixing_window=384,better_mixing_rounds=8)
            automatic = fit("automatic",prior,512;better_mixing=true,fast_blocks=true)
            @test automatic == fit("omitted",prior,512;better_mixing=true,fast_blocks=nothing,frequency=nothing)
            @test automatic == fit("sqrt",prior,512;better_mixing=true,fast_blocks=isqrt(n))
            fit("crossing",nothing,512;better_mixing=true,fast_blocks=210)
            fit("narrow_window",prior,512;better_mixing=true,fast_blocks=16,
                better_mixing_window=13,better_mixing_rounds=3)
        end
        @testset "Automatic prior matches an explicit BayesCProbit()" begin
            for (i, inputs) in enumerate(((;), (;Pi=fill(0.95,m), annotation_storage=:dense)))
                auto = fit("auto$i",nothing,524;better_mixing=true,inputs,seed=1271+i)
                explicit = fit("explicit$i",BayesCProbit(),524;better_mixing=true,inputs,seed=1271+i)
                @test auto == explicit
            end
            fit("expanded",BayesCProbit(compact=false),524;better_mixing=true)
        end
        @testset "Sampling mode selects only the implicit variance prior" begin
            current = BayesCProbit(slope_variance_prior=(shape=3, scale=0.08))
            legacy = BayesCProbit(slope_variance_prior=(shape=1, scale=1))
            custom = BayesCProbit(slope_variance_prior=(shape=2.25, scale=0.15))
            default = fit("default_ig",nothing,512;better_mixing=true)
            @test default == fit("explicit_ig",current,512;better_mixing=true)
            old = fit("old_ig",legacy,512;better_mixing=true,expected_prior="InverseGamma(1, 1)")
            new = fit("custom_ig",custom,512;better_mixing=true,expected_prior="InverseGamma(2.25, 0.15)")
            @test old.draws != default.draws && new.draws != old.draws && new.draws != default.draws
            ordinary = fit("ordinary",BayesCProbit(),12;burnin=2)
            @test ordinary == fit("ordinary_ig",legacy,12;burnin=2,better_mixing=false)
            @test ordinary != fit("ordinary_custom",custom,12;burnin=2)
        end
        @testset "Fresh workspace, fixed adaptation boundary, reproducibility" begin
            estimated = BayesCProbit(intercept_mean=-2.1,intercept_sd=0.5)
            e = fit("estimated",estimated,524;better_mixing=true)
            @test e == fit("estimated_repeat",estimated,524;better_mixing=true)
            short = fit("short",prior,512;better_mixing=true)
            long = fit("long",prior,524;better_mixing=true)
            @test short.rule == long.rule
            @test short.draws == long.draws[1:12,:]
            @test long == fit("repeat",prior,524;better_mixing=true)
            thinned = fit("thinned",prior,524;better_mixing=true,burnin=504,frequency=4)
            @test thinned.rule == long.rule
            @test thinned.draws == long.draws[8:4:24,:]
            @test thinned.next == long.next
            @test fit("newseed",prior,524;better_mixing=true,seed=178).draws != long.draws
        end
        @testset "Default equals false, with and without an explicit prior" begin
            for (i,cfg) in enumerate((nothing,prior,BayesCProbit()))
                base = fit("base$i",cfg,12;burnin=2)
                @test base == fit("false$i",cfg,12;burnin=2,better_mixing=false)
                if cfg === prior
                    slice = BayesCProbit(sampler=:slice,intercept_mean=-2.1,intercept_sd=0.5,slope_sd=0.2)
                    @test base == fit("slice",slice,12;burnin=2)
                end
            end
        end
    end
end
