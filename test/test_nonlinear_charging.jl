# Unit tests for src/nonlinear_charging.jl.
# Run from the repo root: julia --project=. test/test_nonlinear_charging.jl

using Test
using ElectricRouting

# Concave piecewise-linear charging function: slopes 5.2, 3.4, 1.5 on
# time intervals of length 2, 5, 3 (breakpoints at t = 0, 2, 7, 10).
const f = PiecewiseLinearIncreasingConcaveFunction([2, 5, 3], [5.2, 3.4, 1.5])

@testset "nonlinear charging" begin
    @testset "evaluation" begin
        @test f(0) == 0
        @test f(2) == 10.4
        @test f(7) == 27.4
        @test f(10) == 31.9
    end

    @testset "inverse" begin
        finv = invert(f)
        @test finv(0) == 0
        @test finv(f.inv_max_val) == f.x_breakpoints[end]
    end

    @testset "compute_charging_duration" begin
        finv = invert(f)
        @test compute_charging_duration(f, 5, 25) ≈ finv(25) - finv(5)
        @test compute_charging_duration(f, 5, 6) ≈ finv(6) - finv(5)
        @test compute_charging_duration(f, 0, 31.9) ≈ finv(31.9) - finv(0)
        @test compute_charging_duration(f, 10, 8) ≈ 0    # no charging needed
    end

    @testset "convex constructor and inverse" begin
        # slopes 1, 2, 4 on time intervals of length 2, 5, 3 (breakpoints at t = 0, 2, 7, 10)
        c = PiecewiseLinearIncreasingConvexFunction([2, 5, 3], [1, 2, 4])
        @test c(0) == 0
        @test c(2) == 2
        @test c(7) == 12
        @test c(10) == 24
        @test c.max_val == 10
        cinv = invert(c)
        @test cinv(12) ≈ 7
        @test cinv(24) ≈ 10
    end

    @testset "compute_end_charge(g, charging_duration, initial_charge)" begin
        finv = invert(f)
        @test compute_end_charge(f, 0, 3) ≈ 3
        @test compute_end_charge(f, 5, 3) ≈ f(finv(3) + 5)
        @test compute_end_charge(f, -5, 3) ≈ f(finv(3) - 5)
    end

    @testset "montoya_charging_function" begin
        B = 4000
        g = montoya_charging_function(B)
        @test g(0) == 0
        @test g(0.6B) ≈ 0.84B
        @test g(0.8B) ≈ 0.96B
        @test g(B) ≈ B
        @test compute_charging_duration(g, 0, B) ≈ B
        @test compute_charging_duration(g, 0.84B, 0.96B) ≈ 0.2B
        @test compute_end_charge(g, 0.2B, 0.96B) ≈ B
        @test all(g(t) ≥ t for t in 0:100:B)    # from empty, at least as much charge as linear charging at every time
    end

    @testset "LinearCharging agrees with a one-segment slope-1 function" begin
        l = LinearCharging()
        g1 = PiecewiseLinearIncreasingConcaveFunction([100], [1])
        @test compute_charging_duration(l, 5, 25) === 20
        @test compute_charging_duration(l, 10, 8) === 0
        @test compute_end_charge(l, 7, 3) === 10
        for (lo, hi) in [(5, 25), (0, 100), (10, 8)]
            @test compute_charging_duration(l, lo, hi) ≈ compute_charging_duration(g1, lo, hi)
        end
        for (τ, y0) in [(0, 3), (7, 3), (50, 20)]
            @test compute_end_charge(l, τ, y0) ≈ compute_end_charge(g1, τ, y0)
        end
    end
end
