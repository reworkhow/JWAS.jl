using Test, JWAS, DataFrames, Mmap

@testset "Dense matrix ownership and conversion (#177)" begin
    calls = [9 1 2; 1 0 2; 2 1 0; 0 2 1; 1 2 0; 2 0 1]
    for T in (Int32, Int64, Float32, Float64, Any), double_precision in (false, true)
        input = Matrix{T}(calls)
        target = double_precision ? Float64 : Float32
        first_import = get_genotypes(input; double_precision)
        second_import = get_genotypes(input; double_precision)
        @test input == calls
        @test !Base.mightalias(input, first_import.genotypes)
        @test first_import.genotypes isa Matrix{target}
        @test first_import.genotypes == second_import.genotypes
        @test first_import.genotypes[1, 1] ≈ 0 atol=1e-6
        @test first_import.genotypes[:, 2] == calls[:, 2] .- 1
        if T !== target
            @test_throws r"copy_genotypes=false requires" get_genotypes(input; double_precision, copy_genotypes=false)
        end
    end

    mktemp() do path, io
        original = Float32.(calls)
        write(io, original)
        seekstart(io)
        mapped = Mmap.mmap(io, Matrix{Float32}, size(original))
        imported = get_genotypes(mapped)
        Mmap.sync!(mapped)
        @test mapped == original
        @test read!(path, similar(original)) == original
        @test imported.genotypes != original
        adopted = get_genotypes(mapped; copy_genotypes=false)
        @test adopted.genotypes === mapped
        @test mapped == imported.genotypes
    end
end

function dense_alignment_fit(training, prediction; kwargs...)
    calls = Float32[0 1 2; 1 0 2; 2 1 0; 0 2 1; 1 2 0; 2 0 1]
    global compat_geno = get_genotypes(calls, 0.4; Pi=0.5)
    panel = compat_geno.genotypes
    model = build_model("y = intercept + compat_geno", 1.0)
    outputEBV(model, string.(prediction))
    pheno = DataFrame(ID=string.(training), y=sin.(1:length(training)))
    mktempdir() do dir
        runMCMC(model, pheno; chain_length=12, burnin=2, output_samples_frequency=2,
            seed=73, printout_model_info=false, output_heritability=false,
            output_folder=joinpath(dir, "mcmc"), kwargs...)
    end
    term = only(model.M)
    @test term.obsID == string.(training)
    @test model.output_ID == string.(prediction)
    @test term.genotypes == panel[training, :]
    @test term.output_genotypes == panel[prediction, :]
    @test compat_geno.genotypes === panel
    return (; term, panel, storage=JWAS.genotype_storage_report(term))
end

@testset "Automatic training and prediction alignment (#178)" begin
    ordinary = dense_alignment_fit([1, 3, 5], [2, 4, 6])
    @test ordinary.term.genotypes isa Matrix
    @test ordinary.term.output_genotypes isa Matrix
    @test ordinary.storage.backing_matrix_bytes == sizeof(ordinary.panel)

    mixed = dense_alignment_fit([5, 1, 3, 1], [3, 4]; shared_genotypes=:auto)
    @test mixed.term.genotypes isa Matrix
    @test parent(mixed.term.output_genotypes) === mixed.panel
    @test mixed.storage.backing_matrix_count == 2
    @test mixed.storage.backing_matrix_bytes == sizeof(mixed.panel) + sizeof(mixed.term.genotypes)

    reverse_mixed = dense_alignment_fit([2, 3, 4], [6, 1])
    @test parent(reverse_mixed.term.genotypes) === reverse_mixed.panel
    @test reverse_mixed.term.output_genotypes isa Matrix
    @test reverse_mixed.storage.backing_matrix_bytes == sizeof(reverse_mixed.panel) + sizeof(reverse_mixed.term.output_genotypes)

    shared = dense_alignment_fit([1, 2, 3], [4, 5, 6]; shared_genotypes=true)
    @test shared.storage.output_shares_training_parent
    @test shared.storage.backing_matrix_count == 1
    copied = dense_alignment_fit([1, 2, 3], [4, 5, 6]; shared_genotypes=false)
    @test copied.term.genotypes isa Matrix
    @test copied.term.output_genotypes isa Matrix
    @test !copied.storage.output_shares_training_parent

    @test_throws r"requires contiguous rows" dense_alignment_fit([1, 3, 4], [5, 6]; shared_genotypes=true)
    @test_throws r"requires contiguous rows" dense_alignment_fit([1, 2, 3], [6, 5]; shared_genotypes=true)
    @test_throws ArgumentError dense_alignment_fit([1, 2, 3], [4, 5, 6]; shared_genotypes=:unknown)
    @test_throws r"unique genotype IDs" JWAS.genotype_row_indices(["a"], ["a", "a"])
    @test_throws r"not found" JWAS.genotype_row_indices(["c"], ["a", "b"])
    @test_throws r"nonempty" JWAS.genotype_row_indices(String[], ["a", "b"])
end
