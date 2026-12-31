using JWAS, Test, Distributions, Statistics, LinearAlgebra, Random

@testset "Centered BayesC probit update" begin
    # Two closely related binary annotations, with very different numbers
    # of copies of the four profiles. Inputs omit the intercept in hybrid form.
    A = [zeros(7,2); ones(5,2); 1 0; 0 1; 1 0]
    X = hcat(ones(size(A,1)), A)
    delta = [0,1,0,0,0,0,1, 1,1,0,1,0, 1,0,1]
    cfg = BayesCProbit(intercept_mean=-0.72, intercept_sd=0.52, slope_sd=0.35)
    groups = JWAS.ProbitGroups(X)
    @testset "Estimated ridge variance conditions on slopes, excluding the intercept" begin
        prior = BayesCProbit(intercept_mean=-0.72,intercept_sd=0.52)
        ann = JWAS.MarkerAnnotations(X; probit=prior)
        ann.groups = JWAS.ProbitGroups(X)
        st = JWAS.CenteredProbit(ann.groups, prior)
        mi = (; δ=[copy(delta)], π=zeros(length(delta)))
        transform = Matrix{Float64}(I,3,3)
        transform[1,2:end] .= .-st.shift
        for v in (0.04, 10., 0.03, 1.)
            ann.variance = v
            JWAS.centered_probit!(st, mi, ann)
            @test st.precision ≈ transform' * Diagonal([inv(0.52^2),inv(v),inv(v)]) * transform
            @test isfinite(ann.variance) && ann.variance > 0 && ann.variance != v
        end
        ann.coefficients .= [88., 1., -2.]
        Random.seed!(723)
        expected = 7.0 / rand(Chisq(4.0))
        Random.seed!(723)
        JWAS.sample_bayesc_binary_annotation_effect_variance!(ann)
        @test ann.variance == expected
        # The default follows the sampling path, while explicit pairs apply
        # to both. The large intercept never contributes to Q or K.
        for (override, improved, a, b) in ((nothing, true, 3.0, 0.08),
                                           ((shape=1, scale=1), true, 1.0, 1.0),
                                           ((shape=2.25, scale=0.5), true, 2.25, 0.5),
                                           ((shape=2.25, scale=0.5), false, 2.25, 0.5))
            testann = JWAS.MarkerAnnotations(X; probit=BayesCProbit(slope_variance_prior=override))
            testann.coefficients .= ann.coefficients
            Random.seed!(723)
            expected = (5 + 2b) / rand(Chisq(2 + 2a))
            Random.seed!(723)
            JWAS.sample_bayesc_binary_annotation_effect_variance!(testann; better_mixing=improved)
            @test testann.variance == expected
        end
        for v in (0., -1., Inf, NaN)
            ann.variance = v
            @test_throws ArgumentError JWAS.centered_probit!(st, mi, ann)
        end
    end
    @test_throws ArgumentError JWAS.CenteredProbit(groups, BayesCProbit(sweeps=2, slope_sd=0.5))
    @test_throws ArgumentError JWAS.CenteredProbit(JWAS.ProbitGroups(ones(8,2)), cfg)

    @testset "Grouped density preserves the raw prior and its gradient" begin
        st = JWAS.CenteredProbit(groups, cfg)
        @test st.shift == vec(mean(A; dims=1))
        @test st.design[groups.group,2:end] == A .- st.shift'
        JWAS._group_response!(groups, delta)
        @test groups.selected == [2,3,2,0]
        function direct(b)
            raw = [b[1] - dot(b[2:end], st.shift); b[2:end]]
            q = JWAS._probit_exclusion.(X * raw)
            ll = sum(delta .* log1p.(-q) .+ (1 .- delta) .* log.(q))
            return ll - 0.5*((raw[1]-cfg.intercept_mean)/cfg.intercept_sd)^2 -
                0.5 * sum(abs2, raw[2:end]) / cfg.slope_sd^2
        end
        # In the probability tails only the prior contributes to the score.
        for a in (-0.6, 14.0, -14.0)
            b = [a, 0.38, -0.54]
            grad = similar(b)
            @test JWAS._centered_loggradient!(grad, st, groups, b) ≈ direct(b) atol=1e-10
            for j in eachindex(b)
                h = zeros(3)
                h[j] = 1e-5
                @test grad[j] ≈ (direct(b+h) - direct(b-h)) / (2e-5) atol=1e-7
            end
        end
    end

    function chain(design, seed, start, n)
        ann = JWAS.MarkerAnnotations(design; probit=cfg)
        ann.groups = JWAS.ProbitGroups(design)
        st = JWAS.CenteredProbit(ann.groups, cfg)
        mi = (; δ=[copy(delta)], π=zeros(length(delta)))
        ann.coefficients[1] = start
        Random.seed!(seed)
        samples = Matrix{Float64}(undef, n, 3)
        for i in -249:n
            JWAS.centered_probit!(st, mi, ann)
            i > 0 && (samples[i,:] .= ann.coefficients)
        end
        @test ann.groups.moves[1] == n+250
        @test 0 < ann.groups.moves[2] <= n+250
        @test ann.mu ≈ X * ann.coefficients
        @test mi.π ≈ JWAS._probit_exclusion.(X * ann.coefficients)
        for d in (zeros(Int,length(delta)), 1 .- delta, ones(Int,length(delta)))
            only(mi.δ) .= d
            JWAS.centered_probit!(st, mi, ann)
            @test sum(ann.groups.selected) == sum(d)
            @test all(isfinite, ann.coefficients)
            @test mi.π ≈ JWAS._probit_exclusion.(X * ann.coefficients)
        end
        return samples
    end
    hybrid = JWAS.HybridAnnotationDesign(A)
    @test chain(X, 73, -1.2, 60) == chain(hybrid, 73, -1.2, 60)
    @testset "Raw coefficient means and covariances against independent quadrature" begin
        # Gauss-Hermite integration under the three independent raw Normal
        # priors. Compute each likelihood directly over individual indicators.
        function moments(order)
            nodes = eigen(SymTridiagonal(zeros(order), sqrt.(1.0:order-1)))
            w = nodes.vectors[1,:].^2
            z = nodes.values
            mass, first, second = 0.0, zeros(3), zeros(3,3)
            for i in eachindex(z), j in eachindex(z), k in eachindex(z)
                c = [cfg.intercept_mean + cfg.intercept_sd*z[i], cfg.slope_sd*z[j], cfg.slope_sd*z[k]]
                weight = w[i]*w[j]*w[k] * prod(cdf.(Normal(), (2delta .- 1) .* (X*c)))
                mass += weight
                first .+= weight .* c
                second .+= weight .* (c*c')
            end
            first ./= mass
            return first, second/mass - first*first'
        end
        m, V = moments(40)
        m0, V0 = moments(32)
        @test m ≈ m0 atol=1e-5
        @test V ≈ V0 atol=1e-5
        samples = vcat(chain(X, 441, 1.5, 8000), chain(hybrid, 732, -2.0, 8000))
        sd = sqrt.(diag(V))
        @test all(abs.(vec(mean(samples; dims=1)) - m) .< 0.08 .* sd)
        @test all(abs.(cov(samples) - V) .< 0.08 .* (sd*sd'))
    end
end
