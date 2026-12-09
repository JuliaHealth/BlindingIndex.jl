using BlindingIndex
using Test

@testset "BlindingIndex.jl" begin

    x = [48 22; 4 30; 330 319]

    @test addmargins(x) == [48 22 70; 4 30 34; 330 319 649; 382 371 753]
    @test BlindingIndex.nrow(x) == 3
    @test BlindingIndex.ncol(x) == 2
    @test :nrow ∉ names(BlindingIndex)
    @test :ncol ∉ names(BlindingIndex)
    @test bijames(x) == (bi_est = 0.896, bi_se = 0.011, bi_lcl = 0.875, bi_ucl = 0.918)
    @test bibang(x) == (bi_est = [0.115, 0.022], bi_se = [0.018, 0.019], bi_lcl = [0.08, -0.016], bi_ucl = [0.15, 0.06])
    y = [30 10; 12 28]
    @test bijames(y) == bijames(vcat(y, [0 0]))
    @test bibang(y) == bibang(vcat(y, [0 0]))
    @test bijames([0 0; 0 0; 50 50]) == (bi_est = 1.0, bi_se = 0.0, bi_lcl = 1.0, bi_ucl = 1.0)
    @test bijames([0 10; 10 0; 40 40]) == (bi_est = 1.0, bi_se = 0.0, bi_lcl = 1.0, bi_ucl = 1.0)
    @test_throws AssertionError bijames([-5 22; 4 30; 330 319])
    @test_throws AssertionError bibang([-5 22; 4 30; 330 319])
    
end
