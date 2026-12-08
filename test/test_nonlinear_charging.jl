# Unit tests for src/nonlinear_charging.jl.
# Run from the repo root: julia --project=. test/test_nonlinear_charging.jl

using Test
using ElectricRouting
using ElectricRouting: shift, clamp_time_window_forward, charge_envelope_forward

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

    @testset "PiecewiseLinearFunction" begin
        h = PiecewiseLinearFunction([0, 2, 5], [1, 1, 4])
        @test h(0) == 1
        @test h(1) == 1
        @test h(3.5) == 2.5
        @test h(-1) == 1     # outside the domain: value at the nearest end
        @test h(10) == 4

        # conversions
        F = PiecewiseLinearFunction(f, 10)
        @test all(F(x) ≈ f(x) for x in 0:0.5:10)
        finv = invert(f)
        Finv = PiecewiseLinearFunction(finv, f.inv_max_val)
        @test all(Finv(y) ≈ finv(y) for y in 0:0.5:f.inv_max_val)
        @test_throws ErrorException PiecewiseLinearFunction(finv, 40)
        L = PiecewiseLinearFunction(invert(LinearCharging()), 7)
        @test L(3) == 3 && L.xs[end] == 7

        # travel: y ↦ h(y + 2) + 10 on [0, 3]
        s = shift(h, 2, 10)
        @test s.xs[end] == 3
        @test s(0) == 11 && s(1.5) == 12.5 && s(3) == 14
        @test isnothing(shift(h, 6, 0))

        # time window [3, 8] on y ↦ y: max(3, y) on [0, 8]
        c = clamp_time_window_forward(PiecewiseLinearFunction([0, 10], [0, 10]), 3, 8)
        @test c.xs[end] ≈ 8
        @test c(0) == 3 && c(5) == 5
        @test isnothing(clamp_time_window_forward(PiecewiseLinearFunction([0, 1], [9, 10]), 3, 8))

        # charging, linear: depart at time 5 with any charge up to 4,
        # then y ↦ y + 5 - min(y, 4) on [0, 10]
        e = charge_envelope_forward(PiecewiseLinearFunction([0, 4], [5, 5]),
            PiecewiseLinearFunction(LinearCharging(), 10), 10)
        @test e.xs[end] == 10
        @test e(2) ≈ 5 && e(4) ≈ 5 && e(7) ≈ 8 && e(10) ≈ 11

        # charging from empty at time 0 with the Montoya function
        B = 4000
        G = PiecewiseLinearFunction(invert(montoya_charging_function(B)), B)
        e = charge_envelope_forward(PiecewiseLinearFunction([0], [0]), G, B)
        @test e(0.84B) ≈ 0.6B && e(0.96B) ≈ 0.8B && e(B) ≈ B
    end
end
