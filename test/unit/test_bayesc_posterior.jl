using Test, DataFrames

@testset "BayesC reference alignment" begin
    ids = ["snp10", "2", "snp1"]
    left = DataFrame(Marker_ID=ids, value=[11, 22, 33])
    right = DataFrame(Marker_ID=Any[2.0, "'snp1'", " \"snp10\" "], target=[22, 33, 11])
    joined = validation_join(left, right, ids)
    @test joined.value == joined.target
    @test_throws AssertionError validation_join(left, right[1:2, :], ids)
    for invalid in (["snp10", "002", "2.0"], ["snp10", "3", "snp1"])
        @test_throws AssertionError validation_join(left, DataFrame(Marker_ID=invalid), ids)
    end
end

@testset "Multi-trait BayesC against the observed-data posterior" begin
    backends = get(ENV, "RUN_METAL_TESTS", "false") == "true" ? (:dense, :cpu, :metal) : (:dense, :cpu)
    for scenario in (:complete, :partial, :gaussian)
        mktempdir() do dir
            panel = tiny_bayesc_panel(dir, scenario)
            for backend in backends, width in (1, 2)
                @testset "$scenario, $backend, width $width" begin
                    rows = validate_posterior(panel, scenario, backend, width)
                    @test nrow(rows) == 22
                    @test isempty(filter(:passed => !, rows))
                end
            end
        end
    end
end
