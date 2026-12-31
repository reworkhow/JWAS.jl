using JWAS, Test

# Exercise planning without reading genotypes, drawing samples or opening files.
@testset "Independent Gibbs blocks and exchange windows" begin
    m = 1001
    term = (storage_mode=:stream, method="BayesC", nMarkers=m, nObs=44211,
            stride_bytes=cld(44211,4))
    model = (M=[term], nModels=1, traits_type=["continuous"])
    config = JWAS.mixing_local_config(nothing,nothing)
    @test (config.width,config.rounds,config.every) == (384,8,1)
    @test JWAS.mixing_local_config(127,nothing) == LocalBayesC(width=127,rounds=8)
    @test JWAS.mixing_local_config(nothing,3) == LocalBayesC(width=384,rounds=3)
    for invalid in (false,true,0,-1,2.5,"8")
        @test_throws ArgumentError JWAS.mixing_local_config(invalid,nothing)
        @test_throws ArgumentError JWAS.mixing_local_config(nothing,invalid)
    end
    check(cfg, block) = JWAS.validate_local_bayesc(cfg,model,:cpu,block,false; mixing=true)
    @test_throws ArgumentError check(JWAS.mixing_local_config(m+1,8),16)
    for invalid in (false,0,-1,m,1.5,[1,3])
        @test_throws ArgumentError check(config,invalid)
    end
    for (requested,b) in ((true,210),(16,16),(192,192),(210,210),(235,235),(400,400))
        @test check(config,requested)
        plan = JWAS.resolve_mcmc_schedule(model,b*900,500,1,requested,false)
        @test plan.block_summary.width == b
        @test (plan.passes,plan.retained_draws) == (900,400)
        @test plan.fast_blocks == collect(1:b:m)
        first, shifted, fast = JWAS.local_bayesc_starts(m,config.width,b; mixing=true)
        @test first == [1,385,769]
        @test shifted == [1,193,577,961]
        @test b in (16,192) ? isnothing(fast) : fast == plan.fast_blocks
        # The exchange rounds affect neither partition nor the workspace size.
        bytes = JWAS.packed_local_bytes(term,config,b; mixing=true)
        @test bytes == JWAS.packed_local_bytes(term,LocalBayesC(width=384,rounds=2),b; mixing=true)
    end
    # Even if the unshifted windows align, the other origin can cut a block.
    a,c,f = JWAS.local_bayesc_starts(m,384,128; mixing=true)
    @test a == [1,385,769] && c == [1,193,577,961] && f == collect(1:128:m)
    @test JWAS.local_bayesc_starts(25,7,9; mixing=true) ==
          ([1,8,15,22],[1,4,11,18,25],[1,10,19])
    @test JWAS.local_bayesc_starts(25,8,4; mixing=true) ==
          ([1,9,17,25],[1,5,13,21],nothing)
end
