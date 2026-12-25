# Unit test for the tree search of branch-and-price
# (`branch_and_price` in src/branch_and_price.jl). On 024_4_3_4_8_big_01
# with 13 vehicles the root LP keeps a gap with or without SR3 cuts
# (360977), so the instance needs branching. (With the file's 8 vehicles,
# every vehicle must end at one of the 8 required end slots, the route
# counts are integral, and the root LP has no gap.) Every
# pricing method, with linear and nonlinear charging, must prove the same
# optimum with a valid elementary solution, with and without 2-path and SR3
# cuts, and with the branching levels of Desaulniers et al. (2016) as well
# as the default ones; "subpath_bidirectional" runs with linear charging
# only, and must reject nonlinear charging. A time limit must stop the search
# with consistent bounds. The insertion heuristic must run at the root, skip
# the nodes that a known solution fits, and leave the optimum unchanged when
# turned off.
# Run from the repo root: julia --project=. test/test_branch_and_price.jl

using Test
using Gurobi
using ElectricRouting
using ElectricRouting: compute_path_cost, DESAULNIERS_BRANCHING_LEVELS, describe_branching_levels

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GRB_ENV = Gurobi.Env()
const OPTIMUM = 361162.0

data = read_evrptw_instance(
    "024_4_3_4_8_big_01", 1;
    n_vehicles = 13,
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)

function run_branch_and_price(; method, nonlinear = false, kwargs...)
    charging = nonlinear ? (charging_function = montoya_charging_function(data.B),) : (;)
    return branch_and_price(
        data, graph;
        Env = GRB_ENV, method = method,
        use_time_windows = true, use_load = true,
        use_nonlinear_charging = nonlinear,
        ngroute_neighborhood_size = 5,
        verbose = false,
        charging...,
        kwargs...,
    )
end

@testset "Optimum, $method, $(nonlinear ? "nonlinear" : "linear"), $(use_two_path_cuts ? "2-path" : "no 2-path"), $(use_SR3_cuts ? "SR3" : "no SR3")" for
    (method, nonlinear) in [
        (method, nonlinear)
        for method in ["subpath_monodirectional", "subpath_bidirectional", "path_monodirectional", "path_bidirectional"]
        for nonlinear in [false, true]
            if !(method == "subpath_bidirectional" && nonlinear)
    ],
    use_two_path_cuts in [false, true],
    use_SR3_cuts in [true, false]

    r = run_branch_and_price(; method, nonlinear, use_two_path_cuts, use_SR3_cuts)
    @test r.status == :optimal
    @test r.upper_bound ≈ OPTIMUM
    @test r.lower_bound ≈ OPTIMUM
    @test r.gap ≈ 0.0 atol = 1e-12
    @test r.n_nodes > 1
    @test r.n_open == 0
    # The root needs branching: its LP is below the optimum.
    @test r.node_log[1].objective < OPTIMUM - 1.0
    @test (sum(e.n_two_path_rounds for e in r.node_log) > 0) == use_two_path_cuts
    # The incumbent is a valid solution of that cost, with elementary routes,
    # under the charging function it was solved with: a route feasible with
    # nonlinear charging may not be with linear charging.
    charging_function = (
        nonlinear
        ? montoya_charging_function(data.B)
        : LinearCharging()
    )
    (valid, _, _) = check_solution_feasibility(
        r.paths, data;
        use_load = true, use_time_windows = true,
        charging_function = charging_function,
    )
    @test valid
    @test all(all(<=(1), p.served) for (_, p) in r.paths)
    @test sum(val * compute_path_cost(data, p) for (val, p) in r.paths) ≈ r.upper_bound
    # Node lower bounds never decrease from parent to child.
    objective = Dict(e.id => e.objective for e in r.node_log)
    @test all(
        e.objective ≥ objective[e.parent_id] - 1e-6
        for e in r.node_log
        if e.status == :optimal && haskey(objective, e.parent_id)
    )
end

@testset "Branching levels of Desaulniers et al., $method" for
    method in ["subpath_monodirectional", "subpath_bidirectional", "path_monodirectional", "path_bidirectional"]

    r = run_branch_and_price(; method, branching_levels = DESAULNIERS_BRANCHING_LEVELS)
    @test r.status == :optimal
    @test r.upper_bound ≈ OPTIMUM
    @test r.lower_bound ≈ OPTIMUM
    @test r.n_nodes > 1
end

@testset "subpath_bidirectional rejects nonlinear charging" begin
    @test_throws ArgumentError run_branch_and_price(; method = "subpath_bidirectional", nonlinear = true)
end

@testset "Branching levels option" begin
    # Invalid levels are rejected before the root is solved
    @test_throws ArgumentError run_branch_and_price(; method = "subpath_monodirectional", branching_levels = [:station_visits])
    @test describe_branching_levels(DESAULNIERS_BRANCHING_LEVELS, data) ==
        "routes used, then routes from and to each depot, then station visits, then arc flows"
    @test describe_branching_levels([:station_visits, :arc_flow], data) ==
        "station visits, then arc flows"
end

@testset "Insertion heuristic" begin
    r = run_branch_and_price(; method = "subpath_monodirectional", use_insertion_heuristic = true)
    root = r.node_log[1]
    # The root has no known solution, so it runs the heuristic, before any IP
    @test root.ran_insertion_heuristic
    @test isfinite(root.insertion_heuristic_cost)
    @test root.insertion_heuristic_cost ≥ OPTIMUM - 1e-6
    # Children that a known solution (the incumbent here) fits skip it
    @test r.n_nodes > 1
    @test !all(e.ran_insertion_heuristic for e in r.node_log)
    @test all(
        isnan(e.insertion_heuristic_cost)
        for e in r.node_log
            if !e.ran_insertion_heuristic
    )

    r_off = run_branch_and_price(; method = "subpath_monodirectional", use_insertion_heuristic = false)
    @test r_off.status == :optimal
    @test r_off.upper_bound ≈ OPTIMUM
    @test !any(e.ran_insertion_heuristic for e in r_off.node_log)
end

@testset "Time limit" begin
    r = run_branch_and_price(; method = "subpath_monodirectional", use_SR3_cuts = false, time_limit = 0.01)
    @test r.status == :time_limit
    @test r.n_open ≥ 1
    @test r.lower_bound ≤ r.upper_bound
end
