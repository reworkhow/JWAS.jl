using Test

@testset "Extended test resource limits" begin
    limits = ExtendedBudgets
    @test limits.check_limits(limits.SECONDS, limits.RAM, limits.SCRATCH)
    @test_throws r"time limit" limits.check_limits(limits.SECONDS + 1, 1, 1)
    @test_throws r"RAM limit" limits.check_limits(1, limits.RAM + 1, 1)
    @test_throws r"Scratch limit" limits.check_limits(1, 1, limits.SCRATCH + 1)
    mktempdir() do dir
        write(joinpath(mkdir(joinpath(dir, "fit")), "draws"), "12345")
        @test limits.tree_bytes(dir) == 5
        failing = `$(Base.julia_cmd()) --startup-file=no -e "println(stderr, 218); exit(9)"`
        @test_throws r"exit 9" limits.run_worker(failing, dir, "failure", time())
        @test occursin("218", read(joinpath(dir, "failure.log"), String))
        sleeping = `$(Base.julia_cmd()) --startup-file=no -e "sleep(60)"`
        @test_throws r"time limit" limits.run_worker(sleeping, dir, "timeout", time()-limits.SECONDS-1)
        rows = readlines(joinpath(dir, "resources.csv"))
        @test length(rows) == 2
        @test startswith(first(rows), "failure,failed,")
        @test startswith(last(rows), "timeout,failed,")
    end
end
