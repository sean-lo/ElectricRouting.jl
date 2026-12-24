# Unit tests for src/nonlinear_charging.jl.
# Run from the repo root: julia --project=. test/test_nonlinear_charging.jl

using Test
using ElectricRouting
using ElectricRouting: shift_along_arc, clamp_time_window_forward,
    compute_charging_envelope_forward, reflect_charging_time, check_PWL_dominates,
    compute_min_join_time, reverse_data

const DATA_DIR = joinpath(@__DIR__, "..", "data", "evrptw_multidepot")

"Feasibility of the node sequence `nodes` by the forward recursion, under the charging-time function `G`, starting at the first node's window opening."
function route_feasible(nodes, data, G)
    f = PiecewiseLinearFunction([0.0, data.B], fill(Float64(data.α[nodes[1]]), 2))
    for (i, j) in zip(nodes[1:end-1], nodes[2:end])
        f = shift_along_arc(f, data.q[i, j], data.t[i, j])
        isnothing(f) && return false
        f = clamp_time_window_forward(f, data.α[j], data.β[j])
        isnothing(f) && return false
        if j in data.N_charging
            f = clamp_time_window_forward(compute_charging_envelope_forward(f, G, data.B), data.α[j], data.β[j])
            isnothing(f) && return false
        end
    end
    return true
end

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
        s = shift_along_arc(h, 2, 10)
        @test s.xs[end] == 3
        @test s(0) == 11 && s(1.5) == 12.5 && s(3) == 14
        @test isnothing(shift_along_arc(h, 6, 0))

        # time window [3, 8] on y ↦ y: max(3, y) on [0, 8]
        c = clamp_time_window_forward(PiecewiseLinearFunction([0, 10], [0, 10]), 3, 8)
        @test c.xs[end] ≈ 8
        @test c(0) == 3 && c(5) == 5
        @test isnothing(clamp_time_window_forward(PiecewiseLinearFunction([0, 1], [9, 10]), 3, 8))

        # charging, linear: depart at time 5 with any charge up to 4,
        # then y ↦ y + 5 - min(y, 4) on [0, 10]
        e = compute_charging_envelope_forward(PiecewiseLinearFunction([0, 4], [5, 5]),
            PiecewiseLinearFunction(LinearCharging(), 10), 10)
        @test e.xs[end] == 10
        @test e(2) ≈ 5 && e(4) ≈ 5 && e(7) ≈ 8 && e(10) ≈ 11

        # charging from empty at time 0 with the Montoya function
        B = 4000
        G = PiecewiseLinearFunction(invert(montoya_charging_function(B)), B)
        e = compute_charging_envelope_forward(PiecewiseLinearFunction([0], [0]), G, B)
        @test e(0.84B) ≈ 0.6B && e(0.96B) ≈ 0.8B && e(B) ≈ B
    end

    @testset "dominance and joining" begin
        # f1 ≤ f2 on [0, 3] and f1 is defined on [0, 4]
        f1 = PiecewiseLinearFunction([0, 4], [1, 3])
        f2 = PiecewiseLinearFunction([0, 3], [2, 3])
        @test check_PWL_dominates(f1, f2)
        @test !check_PWL_dominates(f2, f1)                  # smaller domain
        @test check_PWL_dominates(f1, f1)
        # crossing functions: neither dominates
        f3 = PiecewiseLinearFunction([0, 4], [0, 5])
        f4 = PiecewiseLinearFunction([0, 2, 4], [2, 2, 3])
        @test !check_PWL_dominates(f3, f4) && !check_PWL_dominates(f4, f3)
        # a breakpoint of f1 alone decides
        @test !check_PWL_dominates(PiecewiseLinearFunction([0, 1, 4], [1, 2.6, 3]), f2)

        # B = 10, f(y) = y, f_rev(ỹ) = -20 + 2ỹ, q = 2, t = 1:
        # gap(y) = (y + 2) + 1 + (-20 + 2(10 - y)) = 3 - y on y ∈ [0, 8]
        f = PiecewiseLinearFunction([0, 10], [0, 10])
        f_rev = PiecewiseLinearFunction([0, 10], [-20, 0])
        @test compute_min_join_time(f, f_rev, 2, 1, 10) ≈ -5
        # f_rev defined on [0, 4] only: y ≥ 6
        @test compute_min_join_time(f, PiecewiseLinearFunction([0, 4], [-20, -12]), 2, 1, 10) ≈ -5
        # no common arrival charge
        @test compute_min_join_time(PiecewiseLinearFunction([0, 1], [0, 1]), f_rev, 2, 1, 10) == Inf
        @test compute_min_join_time(f, PiecewiseLinearFunction([0, 1], [-20, -18]), 2, 1, 10) == Inf
    end

    @testset "reflected charging time" begin
        B = 4000
        G = PiecewiseLinearFunction(invert(montoya_charging_function(B)), B)
        Gt = reflect_charging_time(G, B)
        @test Gt(0) == 0 && Gt(B) ≈ G(B)
        @test all(Gt(B - a) - Gt(B - b) ≈ G(b) - G(a) for a in 0:250:B for b in a:250:B)
        slopes = diff(Gt.ys) ./ diff(Gt.xs)
        @test issorted(slopes; rev = true)          # concave
        Gtt = reflect_charging_time(Gt, B)
        @test all(Gtt(y) ≈ G(y) for y in 0:100:B)
        L = PiecewiseLinearFunction(LinearCharging(), B)
        @test all(reflect_charging_time(L, B)(y) ≈ y for y in 0:500:B)

        # Route o-1-r-2-o: the vehicle leaves o full, reaches r with 100 and
        # needs 3800 to finish, so it charges at r from 100 to 3800, into the
        # slow part of the charging function. The earliest arrival at 2 is
        # 6000 + G(3800) - G(100); feasible iff customer 2's window closes
        # later. The reversed route charges from 200 to 3900 under G̃, which
        # takes as long; under G it would take longer.
        base = read_evrptw_instance("024_4_3_4_8_big_01", 1; multidepot = true, data_dir = DATA_DIR)
        @test base.B == B
        o, r = first(base.N_depots), first(base.N_charging)
        nodes = [o, 1, r, 2, o]
        t, q = copy(base.t), copy(base.q)
        for ((i, j), tij, qij) in zip(zip(nodes[1:end-1], nodes[2:end]), [3000, 1000, 2000, 1000], [3000, 900, 2500, 1300])
            t[i, j] = t[j, i] = tij
            q[i, j] = q[j, i] = qij
        end
        earliest_2 = 6000 + G(3800) - G(100)
        n_feasible = 0
        n_disagree_unreflected = 0
        for β_2 in 8500:50:9600
            α, β = copy(base.α), copy(base.β)
            α[1], β[1] = 0, base.T
            α[2], β[2] = 0, β_2
            data = ElectricRouting.EVRPData(base; t = t, q = q, α = α, β = β)
            feasible = route_feasible(nodes, data, G)
            @test feasible == (β_2 ≥ earliest_2)
            @test route_feasible(reverse(nodes), reverse_data(data), Gt) == feasible
            n_feasible += feasible
            n_disagree_unreflected += route_feasible(reverse(nodes), reverse_data(data), G) != feasible
        end
        @test 0 < n_feasible < length(8500:50:9600)
        @test n_disagree_unreflected > 0
    end
end
