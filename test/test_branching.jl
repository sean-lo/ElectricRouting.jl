# Unit test for the branching decisions of branch-and-price
# (src/branch_and_price.jl): arc flows of an LP solution, the choice of
# branching level and candidate, how each decision is imposed (rows or
# removed arcs), node graphs, including that every pricing method
# generates no path using a removed arc, moving the master between nodes,
# and the load bound on the number of routes.
# Run from the repo root: julia --project=. test/test_branching.jl

using Test
using Gurobi
using ElectricRouting
using ElectricRouting: ColumnPool, add_column!, generate_artificial_paths, add_empty_paths!,
    build_restricted_master, run_column_generation!,
    solve_master_linear_relaxation!, compute_arc_modified_costs,
    ArcSetRow, BranchingDecision, branching_constraints, select_branching_decisions,
    build_node_graph, DESAULNIERS_BRANCHING_LEVELS, STATION_AND_ARC_BRANCHING_LEVELS,
    arcs_out_of_depots, arcs_out_of_depot, arcs_into_depot, arcs_into_charging_station,
    compute_arc_flows, path_uses_any_arc_from,
    BPNode, activate_node_in_master!, check_master_matches_node, solve_node!, get_active_column_ids,
    max_feasible_route_load, min_routes_by_load,
    get_paths_by_recombining_subpaths_at_charging_stations,
    convert_node_sequence_to_path, check_node_sequence_feasibility,
    check_node_sequence_is_ngroute_feasible, get_nodes,
    solve_integer_master_over_lp_routes_and_recombined_routes!,
    add_paths_to_master!, add_path_to_generated_paths!, find_active_column_id_with_arcs,
    compute_path_cost, StatePair, Path
using JuMP: has_upper_bound, set_normalized_rhs

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GRB_ENV = Gurobi.Env()

data = read_evrptw_instance(
    "024_4_3_4_8_small_03", 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)

(d, d2) = data.N_depots[1:2]
s = first(data.N_charging)
(c1, c2, c3) = data.N_customers[1:3]

"A path through `nodes`, with only the fields that branching reads."
function route(nodes...; artificial = false)
    served = zeros(Int, data.n_customers)
    for i in nodes
        if i in data.N_customers
            served[i] += 1
        end
    end
    return Path(
        subpaths = Subpath[], charging_arcs = ChargingArc[],
        served = served, load = 0,
        arcs = collect(zip(nodes[1:end-1], nodes[2:end])),
        artificial = artificial,
    )
end

@testset "Arc flows" begin
    flows = compute_arc_flows([
        (0.5, route(d, c1, c2, d)),
        (0.25, route(d, c1, c2, c1, d)),
        (1.0, route(d, c1, d; artificial = true)),
    ])
    @test flows[(d, c1)] == 0.75
    @test flows[(c1, c2)] == 0.75
    @test flows[(c2, c1)] == 0.25
    @test flows[(c2, d)] == 0.5
    @test flows[(c1, d)] == 0.25
    @test length(flows) == 5
end

@testset "Branching candidate" begin
    # Levels of Desaulniers et al. (2016): route counts first
    levels = DESAULNIERS_BRANCHING_LEVELS

    # Fractional number of routes (1.5)
    fractional_routes = [
        (0.5, route(d, c1, d)), (0.5, route(d, c1, c2, d)), (0.5, route(d, c2, d)),
        (1.0, route(d, d)),
    ]
    (le, ge) = select_branching_decisions(fractional_routes, data; levels = levels)
    @test le == BranchingDecision(:routes_used, arcs_out_of_depots(data), :le, 1)
    @test ge == BranchingDecision(:routes_used, arcs_out_of_depots(data), :ge, 2)
    # Without the route-count levels, route counts are not branched on: an
    # arc with flow 0.5 ((d, c1) and (c2, d) have flow 1)
    (le, ge) = select_branching_decisions(
        fractional_routes, data,
        ;
        levels = STATION_AND_ARC_BRANCHING_LEVELS,
    )
    @test le.level == :arc_flow && ge.level == :arc_flow
    @test only(le.arcs) in [(c1, d), (c1, c2), (d, c2)]
    @test (le.rhs, ge.rhs) == (0, 1)

    # Integral routes, fractional routes from d and d2 (0.5 each): the first
    (le, ge) = select_branching_decisions([
        (0.5, route(d, c1, d)), (0.5, route(d2, c1, d)),
    ], data; levels = levels)
    @test le == BranchingDecision(:routes_from_depot, arcs_out_of_depot(d, data), :le, 0)
    @test ge == BranchingDecision(:routes_from_depot, arcs_out_of_depot(d, data), :ge, 1)

    # Integral routes and routes from each depot, fractional routes to d
    (le, ge) = select_branching_decisions([
        (0.5, route(d, c1, d)), (0.5, route(d, c1, d2)),
    ], data; levels = levels)
    @test le == BranchingDecision(:routes_to_depot, arcs_into_depot(d, data), :le, 0)
    @test ge == BranchingDecision(:routes_to_depot, arcs_into_depot(d, data), :ge, 1)

    # Integral routes, fractional visits to station s (0.5): the same with
    # both sets of levels
    for kwargs in (
        (; levels = levels),
        (; levels = STATION_AND_ARC_BRANCHING_LEVELS),
    )
        (le, ge) = select_branching_decisions([
            (0.5, route(d, c1, s, c2, d)), (0.5, route(d, c1, c2, d)),
        ], data; kwargs...)
        @test le == BranchingDecision(:station_visits, arcs_into_charging_station(s, data), :le, 0)
        @test ge == BranchingDecision(:station_visits, arcs_into_charging_station(s, data), :ge, 1)
    end

    # Integral routes and station visits, fractional arc flows: the most
    # fractional arc, (c1, c2) with flow 0.4, not those with flow 0.6
    (le, ge) = select_branching_decisions([
        (0.4, route(d, c1, c2, c3, d)), (0.6, route(d, c1, c3, c2, d)),
    ], data)
    @test le == BranchingDecision(:arc_flow, [(c1, c2)], :le, 0)
    @test ge == BranchingDecision(:arc_flow, [(c1, c2)], :ge, 1)

    # Same arc flows from two routes with different values: no branching
    @test isnothing(select_branching_decisions([
        (0.3, route(d, c1, c2, d)), (0.7, route(d, c1, c2, d)), (1.0, route(d, d)),
    ], data))
    # Fractional only within the tolerance: no branching
    @test isnothing(select_branching_decisions([(1.0 - 1e-8, route(d, c1, d))], data))

    # Levels must be known, distinct, and include :arc_flow
    @test_throws ArgumentError select_branching_decisions(fractional_routes, data; levels = [:routes, :arc_flow])
    @test_throws ArgumentError select_branching_decisions(fractional_routes, data; levels = [:arc_flow, :arc_flow])
    @test_throws ArgumentError select_branching_decisions(fractional_routes, data; levels = [:routes_used, :station_visits])
end

@testset "Recombining subpaths at charging stations" begin
    # An LP solution of 030_5_3_5_8_small_03 (path_monodirectional, no SR3
    # cuts), at the child of the root with at least 2 visits to station 49:
    # 4 routes at 0.5 from depot 35 that swap subpaths at stations 47, 48
    # and 49. Their arc flows are integral, but no 2 of them cover each
    # customer once.
    rec_data = read_evrptw_instance(
        "030_5_3_5_8_small_03", 1;
        multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
    )
    rec_settings = ProblemSettings(use_load = true, use_time_windows = true)
    A = [35, 3, 18, 47]
    B = [35, 17, 47]
    C = [47, 21, 6, 48]
    D = [47, 5, 20, 48]
    E = [48, 23, 8, 49]
    F = [48, 24, 49]
    G = [49, 9, 12, 27, 54, 30, 38]
    H = [49, 11, 50, 15, 36]
    join_subpaths(
        s1::Vector{Int},
        s2::Vector{Int},
        s3::Vector{Int},
        s4::Vector{Int},
    ) = vcat(s1, s2[2:end], s3[2:end], s4[2:end])
    lp_routes = [
        join_subpaths(A, C, E, G),
        join_subpaths(B, D, E, G),
        join_subpaths(A, D, F, H),
        join_subpaths(B, C, F, H),
    ]
    lp_paths = [
        (0.5, convert_node_sequence_to_path(nodes, rec_data, rec_settings))
        for nodes in lp_routes
    ]
    @test isnothing(select_branching_decisions(lp_paths, rec_data))

    recombined = get_paths_by_recombining_subpaths_at_charging_stations(lp_paths, rec_data)
    expected = [
        join_subpaths(s1, s2, s3, s4)
        for s1 in (A, B), s2 in (C, D), s3 in (E, F), s4 in (G, H)
    ]
    @test Set(recombined) == Set(expected)
    feasible = Set(
        nodes
        for nodes in recombined
            if check_node_sequence_feasibility(
                nodes, rec_data;
                use_load = true, use_time_windows = true,
            )[1]
    )
    # Every route with F and G exceeds the load capacity; ADEG and BCFH
    # together cover each customer once
    @test all(
        !(join_subpaths(s1, s2, F, G) in feasible)
        for s1 in (A, B), s2 in (C, D)
    )
    @test join_subpaths(A, D, E, G) in feasible
    @test join_subpaths(B, C, F, H) in feasible

    # The IP over the LP's routes and the recombined ones has the LP value,
    # even when every feasible recombined route is a column already, with LP
    # value 0 (row 241 of experiments/branch_price/03). Excluding them, the 2
    # vehicles of depot 35 cannot cover these customers with LP routes.
    recombined_routes = [
        nodes
        for nodes in feasible
            if !(nodes in lp_routes)
    ]
    @test length(recombined_routes) == 8
    initial_paths = generate_artificial_paths(rec_data)
    add_empty_paths!(initial_paths, rec_data)
    rec_pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(rec_pool, rec_data, p, state_pair)
    end
    rec_rmp = build_restricted_master(rec_data, rec_pool; Env = GRB_ENV)
    new_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
    for nodes in vcat(lp_routes, recombined_routes)
        p = convert_node_sequence_to_path(nodes, rec_data, rec_settings)
        add_path_to_generated_paths!(
            new_paths,
            Float64(compute_path_cost(rec_data, p)), p,
        )
    end
    add_paths_to_master!(rec_rmp, new_paths, rec_data)
    # Only the customers of the 4 routes need covering, and no depot needs
    # routes ending at it
    lp_customers = Set(
        i
        for nodes in lp_routes
            for i in nodes
                if i in rec_data.N_customers
    )
    for j in rec_data.N_customers
        if !(j in lp_customers)
            set_normalized_rhs(rec_rmp.model[:ν][j], 0.0)
        end
    end
    for d in rec_data.N_depots
        set_normalized_rhs(rec_rmp.model[:μ][d], 0.0)
    end
    # The LP solution: the 4 routes at 0.5, and empty routes for the other
    # vehicles
    lp_z = zeros(length(rec_pool.columns))
    for nodes in lp_routes
        arcs = [(nodes[k-1], nodes[k]) for k in 2:length(nodes)]
        lp_z[find_active_column_id_with_arcs(rec_pool, arcs)] = 0.5
    end
    for id in get_active_column_ids(rec_pool)
        p = rec_pool.columns[id].path
        if (
            !p.artificial
            && length(p.arcs) == 1
            && p.arcs[1][1] == p.arcs[1][2]
        )
            depot = p.arcs[1][1]
            lp_z[id] = rec_data.v_start[depot] - count(nodes -> nodes[1] == depot, lp_routes) / 2
        end
    end
    @test all(lp_z .≥ 0)
    lp_value = sum(lp_z[id] * rec_pool.columns[id].cost for id in eachindex(lp_z))
    z_values = solve_integer_master_over_lp_routes_and_recombined_routes!(
        rec_rmp, lp_z, lp_paths,
        rec_data, rec_settings,
    )
    @test !isnothing(z_values)
    @test all(abs(v - round(v)) ≤ 1e-6 for v in z_values)
    ip_value = sum(round(z_values[id]) * rec_pool.columns[id].cost for id in eachindex(z_values))
    @test ip_value ≈ lp_value
end

@testset "Load bound on routes" begin
    # Demands are multiples of 10: with C = 55, a route carries at most 50
    @test all(data.d[data.N_customers] .% 10 .== 0)
    total_demand = sum(data.d[data.N_customers])
    for (C, max_load) in [(data.C, data.C), (55, 50), (5, 0)]
        C_data = ElectricRouting.setproperties(data, (C = C,))
        @test max_feasible_route_load(C_data) == max_load
        if max_load > 0
            @test min_routes_by_load(C_data) == cld(total_demand, max_load)
        else
            @test_throws ErrorException min_routes_by_load(C_data)
        end
    end
    # No subset of the demands sums to more than the total
    big_data = ElectricRouting.setproperties(data, (C = total_demand + 7,))
    @test max_feasible_route_load(big_data) == total_demand
    @test min_routes_by_load(big_data) == 1
end

@testset "Branching decision printout" begin
    @test repr(BranchingDecision(:routes_used, arcs_out_of_depots(data), :le, 1)) == "routes_used ≤ 1"
    @test repr(BranchingDecision(:routes_from_depot, arcs_out_of_depot(d, data), :ge, 1)) == "routes_from_depot $d ≥ 1"
    @test repr(BranchingDecision(:routes_to_depot, arcs_into_depot(d2, data), :le, 0)) == "routes_to_depot $d2 ≤ 0"
    @test repr(BranchingDecision(:station_visits, arcs_into_charging_station(s, data), :le, 0)) == "station_visits $s ≤ 0"
    @test repr(BranchingDecision(:arc_flow, [(c1, c2)], :ge, 1)) == "arc_flow ($c1, $c2) ≥ 1"
end

@testset "Branching constraints" begin
    # Rows
    for decision in [
        BranchingDecision(:routes_used, arcs_out_of_depots(data), :le, 1),
        BranchingDecision(:routes_used, arcs_out_of_depots(data), :ge, 2),
        BranchingDecision(:routes_from_depot, arcs_out_of_depot(d, data), :ge, 1),
        BranchingDecision(:routes_to_depot, arcs_into_depot(d, data), :le, 2),
        BranchingDecision(:station_visits, arcs_into_charging_station(s, data), :ge, 1),
        BranchingDecision(:arc_flow, [(s, d)], :ge, 1),
        BranchingDecision(:arc_flow, [(d, s)], :ge, 1),
        BranchingDecision(:arc_flow, [(c1, s)], :le, 1),
        BranchingDecision(:arc_flow, [(c1, c2)], :ge, 2),
    ]
        (rows, removed) = branching_constraints(decision, data)
        @test rows == [ArcSetRow(decision.arcs, decision.sense, decision.rhs)]
        @test isempty(removed)
    end

    # Bounds ≤ 0 remove their arcs
    for decision in [
        BranchingDecision(:routes_from_depot, arcs_out_of_depot(d, data), :le, 0),
        BranchingDecision(:routes_to_depot, arcs_into_depot(d, data), :le, 0),
        BranchingDecision(:station_visits, arcs_into_charging_station(s, data), :le, 0),
        BranchingDecision(:arc_flow, [(c1, c2)], :le, 0),
        BranchingDecision(:arc_flow, [(d, c1)], :le, 0),
    ]
        (rows, removed) = branching_constraints(decision, data)
        @test isempty(rows)
        @test removed == decision.arcs
    end

    # x_{c1 c2} ≥ 1 removes the other arcs out of c1 and into c2
    (rows, removed) = branching_constraints(BranchingDecision(:arc_flow, [(c1, c2)], :ge, 1), data)
    @test isempty(rows)
    @test removed == union(
        Set((c1, j) for j in data.N_nodes if j != c2),
        Set((i, c2) for i in data.N_nodes if i != c1),
    )
    @test !((c1, c2) in removed) && !((c2, c1) in removed) && !((c3, c1) in removed)

    # With one customer endpoint, only that endpoint's other arcs are removed:
    # x_{c1 s} ≥ 1 removes the other arcs out of c1, and x_{d c1} ≥ 1 the
    # other arcs into c1
    (rows, removed) = branching_constraints(BranchingDecision(:arc_flow, [(c1, s)], :ge, 1), data)
    @test isempty(rows)
    @test removed == Set((c1, j) for j in data.N_nodes if j != s)
    (rows, removed) = branching_constraints(BranchingDecision(:arc_flow, [(d, c1)], :ge, 1), data)
    @test isempty(rows)
    @test removed == Set((i, c1) for i in data.N_nodes if i != d)
end

@testset "Node graph" begin
    @test build_node_graph(graph, data, Set{Tuple{Int, Int}}()) === graph
    removed = union(
        branching_constraints(BranchingDecision(:station_visits, arcs_into_charging_station(s, data), :le, 0), data)[2],
        branching_constraints(BranchingDecision(:arc_flow, [(c1, c2)], :ge, 1), data)[2],
    )
    g = build_node_graph(graph, data, removed)
    @test g.A == setdiff(graph.A, removed)
    @test Set((e.src, e.dst) for e in ElectricRouting.edges(g.G)) == g.A
    @test !isinf(g.min_q[c1])

    @test !path_uses_any_arc_from(route(d, c1, c2, d), removed)
    @test path_uses_any_arc_from(route(d, c1, c3, d), removed)
    @test path_uses_any_arc_from(route(d, c1, s, c2, d), removed)
end

@testset "Pricing on a node graph, $(nameof(typeof(method))), $(nonlinear ? "nonlinear" : "linear")" for
    (method, nonlinear) in [
        (method, nonlinear)
        for method in [SubpathMonodirectional(), SubpathBidirectional(), PathMonodirectional(), PathBidirectional()]
        for nonlinear in [false, true]
            if !(method isa SubpathBidirectional && nonlinear)
    ]

    settings = ProblemSettings(
        use_load = true, use_time_windows = true,
        charging_function = nonlinear ? montoya_charging_function(data.B) : LinearCharging(),
    )
    options = CGOptions(pricing_method = method, ngroute_neighborhood_size = 5, verbose = false, max_iters = 3.0)
    ng_neighborhoods = compute_ngroute_neighborhoods(data, options)

    # Duals after a few column generation iterations, so that pricing finds many paths
    initial_paths = generate_artificial_paths(data)
    add_empty_paths!(initial_paths, data)
    pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(pool, data, p, state_pair)
    end
    rmp = build_restricted_master(data, pool; Env = GRB_ENV)
    run_column_generation!(rmp, data, graph, settings, options, String[]; ng_neighborhoods)
    lp = solve_master_linear_relaxation!(
        rmp, Dict{String, Any}(k => [] for k in ["objective", "κ", "μ", "ν", "λ", "lp_relaxation_solution_time_taken"]),
        String[], data; verbose = false,
    )
    modified_costs = compute_arc_modified_costs(data, lp["duals"])

    # Remove, from the graph, the arcs used by the most negative path found on the full graph
    result = solve_pricing_problem(method, data, graph, settings, modified_costs, lp["duals"].λ; ng_neighborhoods)
    generated = [(c, p) for paths in values(result.paths) for (c, p) in paths]
    (_, best) = generated[argmin(first.(generated))]
    removed = Set(a for a in best.arcs if a[1] != a[2])
    g = build_node_graph(graph, data, removed)
    result = solve_pricing_problem(method, data, g, settings, modified_costs, lp["duals"].λ; ng_neighborhoods)
    generated = [p for paths in values(result.paths) for (_, p) in paths]
    @test !isempty(generated)
    @test !any(path_uses_any_arc_from(p, removed) for p in generated)
end

@testset "ng-route feasibility of a node sequence" begin
    ng = falses(data.n_nodes, data.n_nodes)
    @test check_node_sequence_is_ngroute_feasible([d, d], ng)
    @test check_node_sequence_is_ngroute_feasible([d, c1, c2, c1, d], ng)
    # c1 in the neighborhood of c2: c2 remembers c1
    ng[c1, c2] = true
    @test !check_node_sequence_is_ngroute_feasible([d, c1, c2, c1, d], ng)
    @test check_node_sequence_is_ngroute_feasible([d, c1, c3, c2, c1, d], ng)
    # The station forgets c1, unless c1 is also in its neighborhood
    @test check_node_sequence_is_ngroute_feasible([d, c1, s, c2, c1, d], ng)
    ng[c1, s] = true
    @test !check_node_sequence_is_ngroute_feasible([d, c1, s, c2, c1, d], ng)
end

@testset "Node activation" begin
    settings = ProblemSettings(use_load = true, use_time_windows = true)
    options = CGOptions(pricing_method = SubpathMonodirectional(), ngroute_neighborhood_size = 5, verbose = false)
    ng_neighborhoods = compute_ngroute_neighborhoods(data, options)
    initial_paths = generate_artificial_paths(data)
    add_empty_paths!(initial_paths, data)
    pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(pool, data, p, state_pair)
    end
    rmp = build_restricted_master(data, pool; Env = GRB_ENV)
    n_fixed() = count(has_upper_bound(rmp.z[id]) for id in get_active_column_ids(pool))

    # Root, then its children, solved with at most 2 rounds of cuts each. As
    # in `branch_and_price`, each node grows a copy of the neighborhoods it
    # starts with, and its children start with the copy
    root = BPNode(1, 0, 0, BranchingDecision[], Set{NTuple{3, Int}}(), ng_neighborhoods, -Inf)
    @test activate_node_in_master!(rmp, root, graph, data) === graph
    root_ng = copy(root.ng_neighborhoods)
    root_result = solve_node!(rmp, data, graph, settings, options, root_ng; max_SR3_rounds = 2)
    @test root_result.status == :optimal && root_result.elementary
    @test root_result.n_ngroute_expansion_rounds > 0
    # Growing the neighborhoods deletes no column, but bars those they no
    # longer allow: the master is that of the root with its grown
    # neighborhoods
    @test !any(pool.removed)
    @test check_master_matches_node(
        rmp,
        BPNode(1, 0, 0, BranchingDecision[], Set(keys(rmp.SR3_constraints)), root_ng, -Inf),
        data,
    )
    @test n_fixed() > 0
    root_cuts = Set(keys(rmp.SR3_constraints))
    @test !isempty(root_cuts)
    (le, ge) = select_branching_decisions(root_result.paths, data; levels = DESAULNIERS_BRANCHING_LEVELS)
    @test le.level == :routes_used
    @test root_ng != root.ng_neighborhoods
    left = BPNode(2, 1, 1, [le], root_cuts, root_ng, root_result.objective)
    right = BPNode(3, 1, 1, [ge], root_cuts, root_ng, root_result.objective)

    # The left child (fewer routes) is infeasible on this instance
    g = activate_node_in_master!(rmp, left, graph, data)
    @test check_master_matches_node(rmp, left, data)
    @test solve_node!(rmp, data, g, settings, options, copy(left.ng_neighborhoods); max_SR3_rounds = 2).status == :infeasible

    g = activate_node_in_master!(rmp, right, graph, data)
    @test check_master_matches_node(rmp, right, data)
    right_ng = copy(right.ng_neighborhoods)
    right_result = solve_node!(rmp, data, g, settings, options, right_ng; max_SR3_rounds = 2)
    @test right_result.status == :optimal
    @test right_result.objective ≥ root_result.objective - 1e-6
    right_cuts = Set(keys(rmp.SR3_constraints))

    # A node below the right child with decisions of every kind, which its LP
    # solution satisfies, so that it stays feasible: removed arcs (visits ≤ 0
    # to an unvisited station, x_ij ≥ 1 on a used customer–customer arc) and
    # rows (its parent's, and visits ≥ 1 to a station visited at least once)
    flows = compute_arc_flows(right_result.paths)
    unvisited = first(t for t in data.N_charging if !any(a[2] == t && f > 1e-6 for (a, f) in flows))
    customer_arc = first(a for (a, f) in flows if f > 1 - 1e-6 && a[1] in data.N_customers && a[2] in data.N_customers)
    visited = first(
        t
        for t in data.N_charging
            if sum(f for (a, f) in flows if a[2] == t; init = 0.0) > 1 - 1e-6
    )
    deep = BPNode(4, 3, 2, [
        ge,
        BranchingDecision(:station_visits, arcs_into_charging_station(unvisited, data), :le, 0),
        BranchingDecision(:arc_flow, [customer_arc], :ge, 1),
        BranchingDecision(:station_visits, arcs_into_charging_station(visited, data), :ge, 1),
    ], right_cuts, right_ng, right_result.objective)

    for node in [left, deep, root, deep, right, root]
        g = activate_node_in_master!(rmp, node, graph, data)
        @test check_master_matches_node(rmp, node, data)
        (rows, removed_arcs) = ElectricRouting.node_branching_constraints(node, data)
        @test length(rmp.arc_set_rows) == length(rows)
        @test g.A == setdiff(graph.A, removed_arcs)
        if node === root
            # No arc is removed at the root: the columns barred there are
            # those generated after its neighborhoods grew, which its
            # starting neighborhoods do not allow
            @test isempty(rmp.SR3_constraints)
            @test n_fixed() == count(
                !check_node_sequence_is_ngroute_feasible(
                    get_nodes(pool.columns[id].path),
                    root.ng_neighborhoods,
                )
                for id in get_active_column_ids(pool)
                    if !pool.columns[id].path.artificial
            )
        end
        if node === deep
            @test length(rows) == 2
            @test n_fixed() > 0
            @test !check_master_matches_node(rmp, right, data)
        end
    end

    # Solving at the deep node generates no column using its removed arcs, and
    # its LP value is at least its parent's
    g = activate_node_in_master!(rmp, deep, graph, data)
    n_columns = length(pool.columns)
    deep_result = solve_node!(rmp, data, g, settings, options, copy(deep.ng_neighborhoods); max_SR3_rounds = 0)
    @test deep_result.status == :optimal
    (_, removed_arcs) = ElectricRouting.node_branching_constraints(deep, data)
    @test !any(path_uses_any_arc_from(pool.columns[id].path, removed_arcs) for id in n_columns+1:length(pool.columns))
    @test deep_result.objective ≥ right_result.objective - 1e-6

    # A child of the root whose neighborhoods contain every customer, so that
    # they allow no route visiting a customer twice: every cyclic column is
    # barred there, and no other, and its LP solution is elementary without
    # growing them
    elementary_ng = copy(root_ng)
    elementary_ng[data.N_customers, :] .= true
    elementary = BPNode(5, 1, 1, BranchingDecision[], root_cuts, elementary_ng, root_result.objective)
    activate_node_in_master!(rmp, elementary, graph, data)
    @test check_master_matches_node(rmp, elementary, data)
    cyclic = [
        id
        for id in get_active_column_ids(pool)
            if any(>(1), pool.columns[id].path.served)
    ]
    @test !isempty(cyclic)
    @test all(has_upper_bound(rmp.z[id]) for id in cyclic)
    @test n_fixed() == length(cyclic)
    elementary_result = solve_node!(
        rmp, data, graph, settings, options, copy(elementary_ng),
        ;
        max_SR3_rounds = 0,
    )
    @test elementary_result.status == :optimal
    @test elementary_result.elementary
    @test elementary_result.n_ngroute_expansion_rounds == 0
    @test elementary_result.objective ≥ root_result.objective - 1e-6
end
