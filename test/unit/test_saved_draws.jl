using Test
using JWAS

# #200: an ordinary schedule can retain no draw and still report success. These
# tests pin the retired-draw boundaries for both schedules, including the
# boundary values and the numeric block width that resolves to outer passes.
@testset "Saved draws: every schedule retains at least one draw" begin
    @testset "ordinary schedule: the issue's case is rejected" begin
        # chain_length=3, burnin=2, output_samples_frequency=2 leaves one
        # post-burn-in iteration, which the save interval never reaches.
        @test_throws ArgumentError JWAS.saved_draw_count(3, 2, 2)
    end

    @testset "ordinary schedule: boundaries" begin
        @test JWAS.saved_draw_count(3, 2, 1) == 1          # one draw, exact boundary
        @test JWAS.saved_draw_count(5, 2, 3) == 1          # 3 passes, interval 3
        @test JWAS.saved_draw_count(100, 0, 1) == 100
        @test JWAS.saved_draw_count(100, 0, 7) == 14
        @test JWAS.saved_draw_count(10, 0, 10) == 1        # interval equals the chain

        @test_throws ArgumentError JWAS.saved_draw_count(3, 3, 1)   # burnin eats the chain
        @test_throws ArgumentError JWAS.saved_draw_count(3, 4, 1)
        @test_throws ArgumentError JWAS.saved_draw_count(5, 2, 4)   # interval past the passes
        @test_throws ArgumentError JWAS.saved_draw_count(5, 0, 0)   # interval below one
    end

    @testset "fast blocks: boundaries in outer passes" begin
        @test JWAS.saved_draw_count(8, 2, 2; fast_blocks = true) == 3
        @test JWAS.saved_draw_count(8, 2, 6; fast_blocks = true) == 1
        @test_throws ArgumentError JWAS.saved_draw_count(8, 2, 7; fast_blocks = true)
        @test_throws ArgumentError JWAS.saved_draw_count(2, 2, 1; fast_blocks = true)
    end

    @testset "numeric block width resolves to outer passes first" begin
        # JWAS divides chain_length by the block width to get the outer passes:
        # a chain of 12 with a width of 4 is 3 passes, so burnin=1 leaves 2 and
        # an interval of 2 saves one draw, while an interval of 3 saves none.
        outer_passes = Int(floor(12 / 4))
        @test outer_passes == 3
        @test JWAS.saved_draw_count(outer_passes, 1, 2; fast_blocks = true) == 1
        @test_throws ArgumentError JWAS.saved_draw_count(outer_passes, 1, 3; fast_blocks = true)
        # An explicit block-start vector behaves the same once its width is known.
        width = 7 - 1                     # block starts [1, 7] => width 6
        explicit = Int(floor(14 / width)) # 2 outer passes
        @test explicit == 2
        @test JWAS.saved_draw_count(explicit, 1, 1; fast_blocks = true) == 1
        @test_throws ArgumentError JWAS.saved_draw_count(explicit, 1, 2; fast_blocks = true)
    end
end

@testset "runMCMC keeps its docstring (#211 review)" begin
    # The helper above runMCMC's docstring took it: Julia attaches a docstring to
    # the next definition, so @doc runMCMC reported no documentation.
    doc = string(@doc JWAS.runMCMC)
    @test !occursin("No documentation found", doc)
    @test occursin("printout_model_info", doc)
end
