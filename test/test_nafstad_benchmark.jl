# Unit tests for src/nafstad_benchmark.jl (path labels for nonlinear charging).
# Run from the repo root: julia --project=. test/test_nafstad_benchmark.jl

using Test
using ElectricRouting
using ElectricRouting: create_new_npath_label, compute_new_npath, check_npath_dominates,
    convert_npath_label_to_path, NoCuts, reverse_data, reflect_charging_time,
    compute_min_join_time

const DATA_DIR = joinpath(@__DIR__, "..", "data", "evrptw_multidepot")

"The label of the route `nodes`, extended arc by arc, or `nothing` if infeasible."
function npath_label(nodes, data, G, settings)
    ng = falses(data.n_nodes, data.n_nodes)
    costs = zeros(data.n_nodes, data.n_nodes)
    p = create_new_npath_label(nodes[1], data)
    for (i, j) in zip(nodes[1:end-1], nodes[2:end])
        (feasible, p) = compute_new_npath(p, data, costs, G, i, j, settings, ng, NoCuts())
        feasible || return nothing
    end
    return p
end

@testset "Nafstad et al. path labels" begin
    # Route o-1-r-2-o, as in test_nonlinear_charging.jl: the vehicle leaves o
    # full, reaches r with 100 and needs 3800 to finish, so it charges at r
    # from 100 to 3800. The earliest arrival at 2 is 6000 + G(3800) - G(100).
    base = read_evrptw_instance("024_4_3_4_8_big_01", 1; multidepot = true, data_dir = DATA_DIR)
    B = base.B
    g = montoya_charging_function(B)
    G = PiecewiseLinearFunction(invert(g), B)
    settings = ProblemSettings(use_load = true, use_time_windows = true, charging_function = g)
    o, r = first(base.N_depots), first(base.N_charging)
    nodes = [o, 1, r, 2, o]
    t, q = copy(base.t), copy(base.q)
    for ((i, j), tij, qij) in zip(zip(nodes[1:end-1], nodes[2:end]), [3000, 1000, 2000, 1000], [3000, 900, 2500, 1300])
        t[i, j] = t[j, i] = tij
        q[i, j] = q[j, i] = qij
    end
    earliest_2 = 6000 + G(3800) - G(100)
    function instance(β_2)
        α, β = copy(base.α), copy(base.β)
        α[1], β[1] = 0, base.T
        α[2], β[2] = 0, β_2
        return ElectricRouting.EVRPData(base; t = t, q = q, α = α, β = β)
    end

    @testset "extension and conversion" begin
        n_feasible = 0
        for β_2 in 8500:50:9600
            data = instance(β_2)
            p = npath_label(nodes, data, G, settings)
            @test isnothing(p) == (β_2 < earliest_2)
            isnothing(p) && continue
            n_feasible += 1
            # earliest arrival at o; at most 4000 - 2500 - 1300 left, if
            # charging full at r still reaches 2 in time
            @test p.f.ys[1] ≈ earliest_2 + 1000
            y_max = p.f.xs[end]
            @test 0 ≤ y_max ≤ 200 + 1e-6
            @test 6000 + G(y_max + 3800) - G(100) ≈ min(β_2, 6000 + G(B) - G(100))
            path = convert_npath_label_to_path(p, data, settings)
            @test ElectricRouting.get_nodes(path) == nodes
            @test check_path_feasibility(path, data; charging_function = g)[1]
            @test length(path.charging_arcs) == 1
            a = only(path.charging_arcs)
            @test a.node == r
            @test a.charge_start ≈ 100 && a.charge_end ≈ 3800
            @test a.time_diff ≈ G(3800) - G(100)
            @test path.subpaths[end].current_time ≈ earliest_2 + 1000
        end
        @test 0 < n_feasible < length(8500:50:9600)
    end

    @testset "charging only what is needed" begin
        # With a closer customer 2, the vehicle needs only 3300 after r and
        # charges from 100 to 3300; reaching o empty.
        q2 = copy(q)
        q2[2, o] = q2[o, 2] = 800
        α, β = copy(base.α), copy(base.β)
        α[1], β[1] = 0, base.T
        α[2], β[2] = 0, base.T
        data = ElectricRouting.EVRPData(base; t = t, q = q2, α = α, β = β)
        p = npath_label(nodes, data, G, settings)
        path = convert_npath_label_to_path(p, data, settings)
        a = only(path.charging_arcs)
        @test a.charge_start ≈ 100 && a.charge_end ≈ 3300
        @test path.subpaths[end].current_charge ≈ 0 atol = 1e-6
        @test check_path_feasibility(path, data; charging_function = g)[1]
    end

    @testset "joining forward and reversed labels" begin
        # Joining the forward label of nodes[1:k] with the reversed-instance
        # label of the rest (under the reflected G) along arc (nodes[k],
        # nodes[k+1]) gives a feasible route exactly when the route is.
        Gt = reflect_charging_time(G, B)
        m = length(nodes)
        for β_2 in 8500:50:9600
            data = instance(β_2)
            rdata = reverse_data(data)
            feasible = !isnothing(npath_label(nodes, data, G, settings))
            for k in 1:m-1
                p = npath_label(nodes[1:k], data, G, settings)
                b = npath_label(reverse(nodes)[1:m-k], rdata, Gt, settings)
                (i, j) = (nodes[k], nodes[k+1])
                joined = (
                    !isnothing(p) && !isnothing(b)
                    && compute_min_join_time(p.f, b.f, data.q[i, j], data.t[i, j], B) ≤ 1e-6
                )
                @test joined == feasible
            end
        end
    end

    @testset "dominance" begin
        data = instance(base.T)
        p1 = npath_label(nodes[1:3], data, G, settings)
        @test check_npath_dominates(p1, p1, settings, NoCuts())
        # Arriving later at r, with the same charge, is dominated
        t_late = copy(t)
        t_late[1, r] += 500
        data_late = ElectricRouting.EVRPData(data; t = t_late)
        p2 = npath_label(nodes[1:3], data_late, G, settings)
        @test check_npath_dominates(p1, p2, settings, NoCuts())
        @test !check_npath_dominates(p2, p1, settings, NoCuts())
        # A higher cost is not compensated by an earlier time
        p1.cost = 1.0
        @test !check_npath_dominates(p1, p2, settings, NoCuts())
    end
end
