using Test, JWAS

# #205: the low-memory path computed each centered SNP norm by subtracting two
# large Float32 moments, which loses the whole norm for a nearly constant
# dosage column. The column below is 999_999 dosages of 1 and one dosage of 2:
# its centered sum of squares is 0.999999, and the old Float32 moments gave
# 1.0625.
@testset "Packed marker norms are stable for nearly constant dosage (#205)" begin
    mktempdir() do tmpdir
        n = 1_000_000
        genotype_file = joinpath(tmpdir, "genotypes.csv")
        open(genotype_file, "w") do io
            println(io, "ID,snp1")
            for i in 1:(n - 1)
                println(io, i, ",1")
            end
            println(io, n, ",2")
        end

        prefix = JWAS.prepare_streaming_genotypes(genotype_file;
            output_prefix = joinpath(tmpdir, "packed"),
            quality_control = false, center = true)
        backend = JWAS.load_streaming_backend(prefix)
        try
            # The stored norm must match the decoded column: one 1 and the rest 0.
            @test backend.centered
            @test backend.xpRinvx[1] ≈ 0.999999 rtol = 1e-4
            @test backend.marker_means[1] ≈ 1.000001f0 rtol = 1e-6
        finally
            JWAS.close_streaming_backend!(backend)
        end
    end
end
