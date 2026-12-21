using Test

@testset "Multi-chain BayesC mean diagnostics" begin
    diagnose = BayesCMixing.diagnostics

    # Four halves with within variance 10/9 and split means -0.5 and 0.5.
    # Paired correlations are (15, 1, 5, -1, 5)/12. Monotone truncation
    # gives (15, 1, 1)/12 and an integrated autocorrelation time of 11/6.
    path = repeat([-1, -1, -1, 1, 1, -1, 1, 1, 1, -1], 2)
    draws = hcat(path .- 0.5, path .+ 0.5)
    result = diagnose(draws, 7200)
    @test result.ess ≈ 40 * 6 / 11
    @test result.mcse ≈ sqrt((50 / 39) / result.ess)
    @test result.ess_per_hour ≈ result.ess / 2
    @test result.rhat ≈ sqrt(6 / 5)
    @test diagnose(vcat(draws[1:10, :], [17 21], draws[11:end, :]), 7200) == result

    # A shift halfway through each chain is visible only after splitting.
    shifted = repeat(path, 1, 2)
    shifted[11:end, :] .+= 8
    @test diagnose(shifted, 1).rhat > 3
    @test diagnose(shifted, 1).ess < result.ess
    @test diagnose(repeat([0, 1], 8, 2), 1).ess == 32
    @test all(isnan, diagnose(fill(0.1, 20, 2), 1))
    stuck = diagnose(hcat(zeros(20), ones(20)), 1)
    @test isinf(stuck.rhat) && isnan(stuck.ess) && isnan(stuck.mcse)
    @test_throws ArgumentError diagnose(zeros(10, 1), 1)
    @test_throws ArgumentError diagnose(zeros(7, 2), 1)
    @test_throws ArgumentError diagnose(fill(NaN, 8, 2), 1)
    @test_throws ArgumentError diagnose(draws, 0)
    @test_throws ArgumentError diagnose(draws, Inf)
end
