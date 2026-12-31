using Test, JWAS, Random, Statistics, Distributions, CSV, DataFrames

@testset "Single-trait BayesC probit kernels" begin
    # Two nearly overlapping annotations, including both discordant profiles.
    A = [zeros(8, 2); ones(8, 2); 0 1; 1 0]
    X = hcat(ones(size(A, 1)), A)
    rng = MersenneTwister(281)
    calls = hcat([shuffle(rng, repeat(0:2, 6)) for _ in axes(A, 1)]...)
    data = DataFrame(ID=string.(1:18), y=randn(rng, 18))

    @testset "Configuration, proper priors and unsupported analyses" begin
        c = BayesCProbit()
        @test c.sampler === :auto && c.sweeps == 1 && c.compact
        @test c.intercept_mean == 0 && c.intercept_sd == 1 && isnothing(c.slope_sd)
        @test isnothing(c.slope_variance_prior)
        prior = (shape=3, scale=0.08)
        @test BayesCProbit(slope_variance_prior=(scale=0.08, shape=3)).slope_variance_prior ===
              (shape=3.0, scale=0.08)
        @test_throws ArgumentError BayesCProbit(slope_sd=0.2, slope_variance_prior=prior)
        for bad in ((3, 0.08), (shape=3,), (scale=0.08,), (shape=3, rate=1), (shape=3, scale=1, other=2))
            @test_throws ArgumentError BayesCProbit(slope_variance_prior=bad)
        end
        for bad in (0, -1, NaN, Inf, floatmax(Float64), "1", true, nothing)
            @test_throws ArgumentError BayesCProbit(slope_variance_prior=(shape=bad, scale=1))
            @test_throws ArgumentError BayesCProbit(slope_variance_prior=(shape=1, scale=bad))
        end
        @test_throws ArgumentError BayesCProbit(sampler=:invalid)
        @test_throws ArgumentError BayesCProbit(sweeps=0)
        @test_throws ArgumentError BayesCProbit(intercept_mean=Inf)
        for s in (-1, 0, Inf, NaN, 1e-300, 1e300)
            @test_throws ArgumentError BayesCProbit(intercept_sd=s)
            @test_throws ArgumentError BayesCProbit(slope_sd=s)
        end
        @test_throws ArgumentError get_genotypes(calls; annotation_sampler=c)
        for args in ((; method="BayesR"), (; estimatePi=false))
            @test_throws ArgumentError get_genotypes(calls; annotations=A, annotation_sampler=c, args...)
        end
        @test_throws r"collinear" get_genotypes(calls; annotations=A[:, [1, 1]], annotation_sampler=c)
        @test_throws r"binary" get_genotypes(calls; annotations=A/2, annotation_sampler=c)
        for pi in (NaN, -0.001, 1.1, [fill(0.8,17); Inf])
            @test_throws ArgumentError get_genotypes(calls; annotations=A, annotation_sampler=c, Pi=pi)
        end
        global probit_unsupported_rrm = get_genotypes(calls; annotations=A,annotation_sampler=c)
        @test_throws r"random regression" runMCMC(build_model("y = intercept + probit_unsupported_rrm"),
            copy(data); RRM=ones(18,1))
        liability = BayesCProbit(sampler=:liability, slope_sd=0.4)
        g = get_genotypes(calls; annotations=A/2, annotation_sampler=liability)
        @test g.annotations.variance == 0.4^2
        @test_throws r"single-trait" JWAS.model_genotype_term(g, "geno", [:y, :z])
    end

    # Condition on fixed inclusion indicators. No genotype or effect updates
    # enter the analytic targets, and each seed starts from a different state.
    function conditional_chain(design, delta, config, seed, start; n=10_000)
        Random.seed!(seed)
        ann = JWAS.MarkerAnnotations(design; probit=config)
        ann.coefficients[1] = start
        fill!(ann.mu, start)
        term = (; annotations=ann, δ=[delta], π=fill(ccdf(Normal(), start), length(delta)))
        draws = Matrix{Float64}(undef, n, length(ann.coefficients))
        for t in -499:n
            JWAS.update_bayesc_binary_annotation_model!(term)
            t > 0 && (draws[t, :] .= ann.coefficients)
        end
        @test ann.mu ≈ design * ann.coefficients
        @test term.π ≈ ccdf.(Normal(), ann.mu)
        return draws
    end

    @testset "Uniform inclusion prior and exact Beta posterior including empty models" begin
        # For b ~ N(0,1), Phi(b) is uniform. In particular, no selected
        # markers still gives a proper posterior with a nonzero mean.
        for sampler in (:liability, :slice, :mean), k in (0, 3)
            delta = Int.(1:10 .<= k)
            target = Beta(k + 1, 11 - k)
            probabilities = Float64[]
            for (seed, start) in ((481, -2.0), (781, 1.0))
                draws = conditional_chain(ones(10, 1), delta, BayesCProbit(; sampler), seed, start)
                append!(probabilities, cdf.(Normal(), vec(draws)))
            end
            @test abs(mean(probabilities) - mean(target)) < 0.1 * std(target)
            @test std(probabilities) ≈ std(target) rtol=0.1
        end
    end

    @testset "One binary slope against independent two-dimensional quadrature" begin
        # One inclusion among eight unannotated markers and five among nine
        # annotated markers. Use asymmetric priors to detect missing prior terms.
        delta = [1; zeros(Int, 7); ones(Int, 5); zeros(Int, 4)]
        design = hcat(ones(17), [zeros(8); ones(9)])
        prior_a = Normal(-1.5, 0.55)
        grid = -6.0:0.05:6.0
        # Integrating out the default slope variance 2 / chi²(2) gives
        # a Student t(2) marginal prior on the single slope.
        # IG(a,b) gives a marginal t(2a) with scale sqrt(b/a).
        for (slope_sd, slope_variance_prior, prior_b) in (
                (0.7, nothing, Normal(0, 0.7)), (nothing, nothing, TDist(2)),
                (nothing, (shape=2.5, scale=0.4), LocationScale(0.0, 0.4, TDist(5))))
            weights = [pdf(prior_a, a) * pdf(prior_b, b) *
                       pdf(Binomial(8, cdf(Normal(), a)), 1) *
                       pdf(Binomial(9, cdf(Normal(), a + b)), 5)
                       for a in grid, b in grid]
            weights ./= sum(weights)
            centers = [sum(weights .* grid), sum(weights .* grid')]
            da, db = grid .- centers[1], grid .- centers[2]
            variances = [sum(weights .* da.^2), sum(weights .* (db.^2)')]
            covariance = sum(weights .* (da * db'))
            for sampler in (:liability, :slice, :mean)
                config = BayesCProbit(; sampler, intercept_mean=-1.5, intercept_sd=0.55,
                                     slope_sd, slope_variance_prior)
                draws = vcat(conditional_chain(design, delta, config, 219, 1.5),
                             conditional_chain(design, delta, config, 327, -2.5))
                @test all(abs.(vec(mean(draws; dims=1)) .- centers) .< 0.1 .* sqrt.(variances))
                @test all(isapprox.(vec(var(draws; dims=1)), variances; rtol=0.1))
                @test cov(draws[:, 1], draws[:, 2]) ≈ covariance atol=0.012
            end
        end
    end

    @testset "Grouped slice log density equals the individual marker likelihood" begin
        # Compare log-density differences so terms constant in the updated
        # coordinate cancel. Interleave rows to exercise the marker mapping.
        perm = randperm(rng, 18)
        D = X[perm, :]
        delta = Int.(1:18 .<= 6)
        w = JWAS.ProbitGroups(D)
        @test_throws DimensionMismatch JWAS._group_response!(w, delta[1:17])
        @test_throws ArgumentError JWAS._group_response!(w, fill(2, 18))
        JWAS._group_response!(w, delta)
        coeff = [-1.7, 0.8, -0.3]
        for i in axes(D, 1)
            w.eta[w.group[i]] = sum(D[i, :] .* coeff)
        end
        for j in eachindex(coeff)
            function direct(x)
                c = copy(coeff)
                c[j] = x
                sum(logpdf.(Bernoulli.(cdf.(Normal(), D*c)), delta)) + logpdf(Normal(-0.3, 0.8), x)
            end
            grouped(x) = JWAS._probit_logdensity(w, w.columns[j], coeff[j], -0.3, inv(0.8^2), x)
            @test grouped(0.2) - grouped(-0.6) ≈ direct(0.2) - direct(-0.6) atol=1e-10
        end
    end

    @testset "Changing grouped counts, dense and hybrid storage, repeated sweeps" begin
        delta = Int.(1:18 .<= 4)
        hybrid = JWAS.HybridAnnotationDesign(A)
        for sampler in (:auto, :slice, :liability, :mean)
            # A two-sweep update must include both variance draws and match
            # two independent calls conditional on the same marker states.
            function step(design, sweeps, reps)
                config = BayesCProbit(; sampler, sweeps)
                ann = JWAS.MarkerAnnotations(design; probit=config, shuffle_annotations=true)
                term = (; annotations=ann, δ=[copy(delta)], π=fill(0.5, 18))
                Random.seed!(179)
                for response in (delta, 1 .- delta)
                    term.δ[1] .= response
                    for _ in 1:reps
                        JWAS.update_bayesc_binary_annotation_model!(term)
                    end
                    @test ann.mu ≈ X * ann.coefficients
                    @test term.π ≈ ccdf.(Normal(), ann.mu)
                    if sampler in (:auto,:slice,:mean)
                        @test ann.groups.total == [8, 8, 1, 1]
                        @test ann.groups.selected == (response == delta ? [4, 0, 0, 0] : [4, 8, 1, 1])
                    end
                end
                @test isfinite(ann.variance) && ann.variance > 0 && ann.variance != 1
                return [ann.coefficients; ann.variance]
            end
            @test step(X, 2, 1) ≈ step(hybrid, 1, 2) atol=1e-11
        end
    end

    @testset "Model isolation, coefficient draws, summaries and disk estimates" begin
        mktempdir() do tmp
            function fit(config, seed)
                global probit_test_geno = get_genotypes(calls, 0.2; annotations=A, Pi=0.8,
                    annotation_sampler=config, G_is_marker_variance=true, estimate_variance=false)
                equation = "y = intercept + probit_test_geno"
                model = build_model(equation, 1.0; estimate_variance=false)
                other = only(build_model(equation, 1.0; estimate_variance=false).M).annotations
                term = only(model.M)
                ann = term.annotations
                @test ann.coefficients !== other.coefficients
                if isnothing(config)
                    @test !hasproperty(ann, :probit) && !hasproperty(other, :groups)
                else
                    @test ann.probit === config
                end
                @test ann.coefficients[1] ≈ quantile(Normal(), 0.2)
                folder = tempname(tmp)
                output = runMCMC(model, copy(data); seed, chain_length=24, burnin=4,
                    output_samples_frequency=2, output_folder=folder, outputEBV=false,
                    output_heritability=false, output_marker_effect_samples=false,
                    printout_model_info=false)
                @test other.coefficients[1] ≈ quantile(Normal(), 0.2)
                if !isnothing(config)
                    @test isnothing(other.groups)
                end
                @test haskey(output, "pi_probit_test_geno")
                pi_path = joinpath(folder, "MCMC_samples_pi_probit_test_geno.txt")
                path = joinpath(folder, "MCMC_samples_annotation_probit_test_geno.txt")
                @test isfile(pi_path) == (isnothing(config) || !config.compact)
                @test isfile(path) == !isnothing(config)
                isnothing(config) && return nothing
                draws = CSV.read(path, DataFrame)
                @test names(draws) == ["intercept", "slope1", "slope2", "slope_variance", "mean_inclusion", "selected"]
                @test nrow(draws) == 10
                coeffs = Matrix(draws[:, 1:3])
                @test coeffs[end, :] ≈ ann.coefficients atol=1e-14 rtol=0
                @test all(draws.slope_variance .== config.slope_sd^2)
                @test draws.selected[end] == count(isone, term.δ[1])
                @test draws.mean_inclusion ≈ vec(mean(cdf.(Normal(), X * coeffs'); dims=1))
                table = output["annotation coefficients probit_test_geno"]
                @test table.Estimate ≈ vec(mean(coeffs; dims=1))
                @test table.SD ≈ vec(std(coeffs; dims=1, corrected=false))
                plan = model.MCMCinfo.marker_trace
                @test plan.parameter_bytes >= filesize(path) + (isfile(pi_path) ? filesize(pi_path) : 0)
                return (; draws, plan)
            end
            fit(nothing, 118)
            for sampler in (:auto, :slice, :liability, :mean)
                compact = fit(BayesCProbit(; sampler, slope_sd=0.5), 118)
                dual = fit(BayesCProbit(; sampler, slope_sd=0.5, compact=false), 118)
                @test compact.draws == dual.draws
                @test dual.plan.parameter_bytes - compact.plan.parameter_bytes == 10 * (26 * 18 + 1)
            end
        end
    end
end

@testset "BayesC mean inclusion transformation" begin
    X = [1. 1 0; 1 1 1; 1 0 0; 1 0 1; 1 1 0; 1 0 0]
    d = [1,0,0,1,1,0]
    cfg = BayesCProbit(sampler=:mean,intercept_mean=-1.7,intercept_sd=0.6,slope_sd=0.5)
    w = JWAS.ProbitGroups(X)
    JWAS._group_response!(w,d)
    for a in (-4.0,-1.2,1.1,3.5)
        c = [a,0.3,-0.4]
        JWAS._mean_predictors!(w,c)
        upper = a>0
        mass,D = JWAS._mean_mass(w,0.0,upper)
        @test D ≈ sum(pdf.(Normal(),X*c))
        sgn = upper ? -1 : 1
        @test mass ≈ sum(cdf.(Normal(),sgn.*(X*c)))
        # Independent density conditional on the sum of inclusion probabilities.
        function objective(v)
            z = X[:,2:end]*v
            lo,hi = -15.,15.
            for _ in 1:70
                t = (lo+hi)/2
                if sgn*(sum(cdf.(Normal(),sgn.*(z .+ t)))-mass)>0
                    hi=t
                else
                    lo=t
                end
            end
            z .+= lo
            ll = sum(logpdf.(Bernoulli.(cdf.(Normal(),z)),d))
            return ll - log(sum(pdf.(Normal(),z))) -
                (lo-cfg.intercept_mean)^2/(2*cfg.intercept_sd^2) - sum(abs2,v)/(2*cfg.slope_sd^2)
        end
        grad = zeros(3)
        l = JWAS._mean_loggradient!(grad,w,c,4.,cfg,similar(w.eta),similar(w.eta))
        @test l ≈ objective(c[2:end]) atol=1e-9
        for j in 1:2
            h = 1e-4
            v = c[2:end]
            step = [h*(k==j) for k in 1:2]
            @test grad[j+1] ≈ (objective(v+step)-objective(v-step))/(2*h) atol=2e-6
        end
        alt = copy(c)
        alt[2:3] .+= [0.5,-0.8]
        JWAS._mean_predictors!(w,alt)
        shift = JWAS._mean_shift(w,mass,upper,-0.5,0.8)
        @test first(JWAS._mean_mass(w,shift,upper)) ≈ mass rtol=5e-13
        @test -0.5 <= shift <= 0.8
    end
end
