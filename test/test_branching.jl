# Unit test for the branching decisions of branch-and-price
# (src/branch_and_price.jl): arc flows of an LP solution, the choice of
# branching level and candidate, how each decision is imposed (rows or
# removed arcs), and node graphs, including that every pricing method
# generates no path using a removed arc.
# Run from the repo root: julia --project=. test/test_branching.jl

using Test
using Gurobi
using ElectricRouting
using ElectricRouting: ColumnPool, add_column!, generate_artificial_paths, add_empty_paths!,
    path_formulation_build_model, path_formulation_column_generation!,
    path_formulation_column_generation_solve_linear_relaxation!, compute_arc_modified_costs,
    ArcSetRow, BranchingDecision, branching_constraints, branching_candidate, node_graph,
    route_arcs, station_arcs, arc_flows, uses_arcs

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GRB_ENV = Gurobi.Env()

data = read_evrptw_instance(
    "016_08_small_02", 10, 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)

d = first(data.N_depots)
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
    flows = arc_flows([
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
    # Fractional number of routes (1.5)
    (le, ge) = branching_candidate([
        (0.5, route(d, c1, d)), (0.5, route(d, c1, c2, d)), (0.5, route(d, c2, d)),
        (1.0, route(d, d)),
    ], data)
    @test le == BranchingDecision(:routes_used, route_arcs(data), :le, 1)
    @test ge == BranchingDecision(:routes_used, route_arcs(data), :ge, 2)

    # Integral routes, fractional visits to station s (0.5)
    (le, ge) = branching_candidate([
        (0.5, route(d, c1, s, c2, d)), (0.5, route(d, c1, c2, d)),
    ], data)
    @test le == BranchingDecision(:station_visits, station_arcs(s, data), :le, 0)
    @test ge == BranchingDecision(:station_visits, station_arcs(s, data), :ge, 1)

    # Integral routes and station visits, fractional arc flows: the most
    # fractional arc, (c1, c2) with flow 0.4, not those with flow 0.6
    (le, ge) = branching_candidate([
        (0.4, route(d, c1, c2, c3, d)), (0.6, route(d, c1, c3, c2, d)),
    ], data)
    @test le == BranchingDecision(:arc_flow, [(c1, c2)], :le, 0)
    @test ge == BranchingDecision(:arc_flow, [(c1, c2)], :ge, 1)

    # Same arc flows from two routes with different values: no branching
    @test isnothing(branching_candidate([
        (0.3, route(d, c1, c2, d)), (0.7, route(d, c1, c2, d)), (1.0, route(d, d)),
    ], data))
    # Fractional only within the tolerance: no branching
    @test isnothing(branching_candidate([(1.0 - 1e-8, route(d, c1, d))], data))
end

@testset "Branching constraints" begin
    # Rows
    for decision in [
        BranchingDecision(:routes_used, route_arcs(data), :le, 1),
        BranchingDecision(:routes_used, route_arcs(data), :ge, 2),
        BranchingDecision(:station_visits, station_arcs(s, data), :ge, 1),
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
        BranchingDecision(:station_visits, station_arcs(s, data), :le, 0),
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
    @test node_graph(graph, data, Set{Tuple{Int, Int}}()) === graph
    removed = union(
        branching_constraints(BranchingDecision(:station_visits, station_arcs(s, data), :le, 0), data)[2],
        branching_constraints(BranchingDecision(:arc_flow, [(c1, c2)], :ge, 1), data)[2],
    )
    g = node_graph(graph, data, removed)
    @test g.A == setdiff(graph.A, removed)
    @test Set((e.src, e.dst) for e in ElectricRouting.edges(g.G)) == g.A
    @test !isinf(g.min_q[c1])

    @test !uses_arcs(route(d, c1, c2, d), removed)
    @test uses_arcs(route(d, c1, c3, d), removed)
    @test uses_arcs(route(d, c1, s, c2, d), removed)
end

@testset "Pricing on a node graph, $(nameof(typeof(method))), $(nonlinear ? "nonlinear" : "linear")" for
    method in [SubpathStitching(), Monodirectional(), Bidirectional()],
    nonlinear in [false, true]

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
    rmp = path_formulation_build_model(data, pool; Env = GRB_ENV)
    path_formulation_column_generation!(rmp, data, graph, settings, options, String[]; ng_neighborhoods)
    lp = path_formulation_column_generation_solve_linear_relaxation!(
        rmp, Dict{String, Any}(k => [] for k in ["objective", "κ", "μ", "ν", "λ", "lp_relaxation_solution_time_taken"]),
        String[], data; verbose = false,
    )
    modified_costs = compute_arc_modified_costs(data, lp["duals"])

    # Remove, from the graph, the arcs used by the most negative path found on the full graph
    result = solve_pricing_problem(method, data, graph, settings, modified_costs, lp["duals"].λ; ng_neighborhoods)
    generated = [(c, p) for paths in values(result.paths) for (c, p) in paths]
    (_, best) = generated[argmin(first.(generated))]
    removed = Set(a for a in best.arcs if a[1] != a[2])
    g = node_graph(graph, data, removed)
    result = solve_pricing_problem(method, data, g, settings, modified_costs, lp["duals"].λ; ng_neighborhoods)
    generated = [p for paths in values(result.paths) for (_, p) in paths]
    @test !isempty(generated)
    @test !any(uses_arcs(p, removed) for p in generated)
end
