using Test, DataFrames

@testset "Independent BayesC posterior reference" begin
    traits = ["y1", "y2"]
    G = [1.0 0.5; 0.5 1.0]

    @testset "Orthogonal SNPs with analytic inclusion odds" begin
        X = [-1 -1; -1 1; 1 -1; 1 1]
        Y = [1 5; 1 3; 3 1; 3 -1]
        Pi = Dict([0., 0.] => 0.5, [1., 0.] => 0.5, [1., 1.] => 0.)
        ids = ["m10", "m2"]
        ref = BayesCExact.posterior(X, Y, G, [4 0; 0 4], Pi; marker_ids=ids, traits)
        # Orthogonal least-squares slopes are 1 and 0, each with variance 1.
        # Inclusion adds one unit of prior variance to the slope likelihood.
        a, b = exp(0.25) / sqrt(2), 1 / sqrt(2)
        probabilities = Dict(r.State => r.probability for r in eachrow(ref.states))
        @test length(probabilities) == nrow(ref.states) == 4
        for (state, odds) in ("00|00" => 1, "10|00" => a, "00|10" => b, "10|10" => a*b)
            @test probabilities[state] ≈ odds / ((1 + a) * (1 + b))
        end
        rows = Dict((r.Trait, r.Marker_ID) => r for r in eachrow(ref.markers))
        @test length(rows) == nrow(ref.markers) == 4
        @test Set(keys(rows)) == Set(Iterators.product(traits, ids))
        for (id, odds, slope) in (("m10", a, 1), ("m2", b, 0))
            included = odds / (1 + odds)
            row = rows["y1", id]
            @test row.pip ≈ included
            @test row.mean ≈ included * slope / 2 atol=1e-13
            @test row.second ≈ included * (0.5 + (slope / 2)^2)
            inactive = rows["y2", id]
            @test inactive.pip == inactive.mean == inactive.second == 0
        end
    end

    @testset "Gaussian posterior with a partial record" begin
        X = reshape([-1, 1], 2, 1)
        Y = [1 4; 3 missing]
        R = [2.0 1.0; 1.0 2.0]
        ref = BayesCExact.posterior(X, Y, G, R, Dict([1., 1.] => 1.);
                                     marker_ids=["snp"], traits)
        # A free intercept absorbs the only observation of y2. The y1 contrast
        # gives b1 ~ N(1/2, 1/2), then b2 | b1 ~ N(b1/2, 3/4).
        effects = Dict((r.Trait, r.Marker_ID) => r for r in eachrow(ref.markers))
        @test length(effects) == nrow(ref.markers) == 2
        @test Set(keys(effects)) == Set([("y1", "snp"), ("y2", "snp")])
        @test all(==(1), ref.markers.pip)
        @test effects["y1", "snp"].mean ≈ 0.5
        @test effects["y1", "snp"].second ≈ 0.75
        @test effects["y2", "snp"].mean ≈ 0.25
        @test effects["y2", "snp"].second ≈ 0.9375
        # mu2 = 4 + b2 - (1 - mu1 + b1)/2 + N(0, 3/2).
        intercepts = Dict(r.Trait => r for r in eachrow(ref.intercepts))
        @test intercepts["y1"].mean ≈ 2
        @test intercepts["y1"].second ≈ 5
        @test intercepts["y2"].mean ≈ 4.5
        @test intercepts["y2"].second ≈ 22.75
    end
end
