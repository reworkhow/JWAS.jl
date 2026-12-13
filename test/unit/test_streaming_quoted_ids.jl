using Test
using JWAS
using CSV
using DataFrames

# Issue #204: the packed converter split text on delimiters without CSV quoting
# rules, so quoted sample and marker IDs kept their quotation marks.
const QUOTED_GENOTYPE_CSV = """
id,"m1","m2"
"a",0,2
"b",1,1
"c",2,0
"""

const QUOTED_TRICKY_CSV = """
id,"m,1","m""2"
"a, b",0,2
c,1,1
"""

function _write_quoted(path::AbstractString, text::AbstractString)
    open(path, "w") do io
        write(io, text)
    end
    return path
end

@testset "Quoted CSV sample and marker IDs in packed conversion" begin
    mktempdir() do tmpdir
        cd(tmpdir) do
            @testset "quoted IDs match a CSV.jl parse in both modes" begin
                _write_quoted("quoted.csv", QUOTED_GENOTYPE_CSV)
                reference = CSV.read("quoted.csv", DataFrame; header=1)
                reference_obs = string.(reference[!, 1])
                reference_markers = names(reference)[2:end]

                for mode in (:dense, :lowmem)
                    prefix = "quoted_$(mode)"
                    JWAS.prepare_streaming_genotypes("quoted.csv";
                                                     output_prefix=prefix,
                                                     separator=',',
                                                     header=true,
                                                     quality_control=false,
                                                     conversion_mode=mode)
                    backend = JWAS.load_streaming_backend(prefix)
                    @test backend.obsID == reference_obs
                    @test backend.markerID == reference_markers
                end

                # The two modes must agree on row and marker identity too.
                dense = JWAS.load_streaming_backend("quoted_dense")
                lowmem = JWAS.load_streaming_backend("quoted_lowmem")
                @test lowmem.obsID == dense.obsID
                @test lowmem.markerID == dense.markerID
            end

            @testset "embedded separator and escaped quotes" begin
                _write_quoted("tricky.csv", QUOTED_TRICKY_CSV)
                reference = CSV.read("tricky.csv", DataFrame; header=1)
                reference_obs = string.(reference[!, 1])
                reference_markers = names(reference)[2:end]
                @test reference_obs == ["a, b", "c"]
                @test reference_markers == ["m,1", "m\"2"]

                for mode in (:dense, :lowmem)
                    prefix = "tricky_$(mode)"
                    JWAS.prepare_streaming_genotypes("tricky.csv";
                                                     output_prefix=prefix,
                                                     separator=',',
                                                     header=true,
                                                     quality_control=false,
                                                     conversion_mode=mode)
                    backend = JWAS.load_streaming_backend(prefix)
                    @test backend.obsID == reference_obs
                    @test backend.markerID == reference_markers
                end
            end

            @testset "unquoted input is unchanged" begin
                open("plain.csv", "w") do io
                    println(io, "id,m1,m2")
                    println(io, "a,0,2")
                    println(io, "b,1,1")
                    println(io, "c,2,0")
                end
                prefix = JWAS.prepare_streaming_genotypes("plain.csv";
                                                          output_prefix="plain_lowmem",
                                                          header=true,
                                                          quality_control=false,
                                                          conversion_mode=:lowmem)
                backend = JWAS.load_streaming_backend(prefix)
                @test backend.obsID == ["a", "b", "c"]
                @test backend.markerID == ["m1", "m2"]
            end
        end
    end
end

# Review on #212: a quote opens a quoted field only at the start of a field, and
# multi-character separators must keep splitting as `eachsplit(..., separator)` did.
@testset "a quote inside a field stays literal (review)" begin
    @test JWAS._csv_split_record("id,m\"1\",m2", ',') == ["id", "m\"1\"", "m2"]
    @test JWAS._csv_split_record("id,m\"1,m2", ',') == ["id", "m\"1", "m2"]
end

@testset "multi-character separators still split (review)" begin
    @test JWAS._csv_split_record("id||m1||m2", "||") == ["id", "m1", "m2"]
    @test JWAS._csv_split_record("id, m1, m2", ", ") == ["id", "m1", "m2"]
end
