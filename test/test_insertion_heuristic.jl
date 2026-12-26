# Unit test for the insertion heuristic (`run_insertion_heuristic` in
# src/insertion_heuristic.jl) on 024_4_3_4_8_small_03 with 14 vehicles,
# whose optimum with time windows and load is 371873 under both charging
# models. Some of its customers have no arc from the depots where vehicles
# start, and some none to the depots where they end, so insertion must go
# through stations. The heuristic must return a valid solution with elementary
# routes under every combination of charging model, time windows and load,
# and must respect the branching decisions of a node: its removed arcs and its
# `≤` arc-set rows, and, where feasible, a station-visits `≥` row.
# Run from the repo root: julia --project=. test/test_insertion_heuristic.jl

using Test
using ElectricRouting
using ElectricRouting:
    ArcSetRow, arcs_into_charging_station, build_node_graph,
    check_solution_fits_node, compute_path_cost, get_nodes

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OPTIMUM = 371873.0

data = read_evrptw_instance(
    "024_4_3_4_8_small_03", 1;
    n_vehicles = 14,
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)

function build_settings(; nonlinear::Bool, use_time_windows::Bool, use_load::Bool)
    return ProblemSettings(
        use_load = use_load,
        use_time_windows = use_time_windows,
        charging_function = (
            nonlinear
            ? montoya_charging_function(data.B)
            : LinearCharging()
        ),
    )
end

"Stations that the routes `paths` visit."
get_visited_stations(paths::Vector{Tuple{Float64, Path}}) = Set(
    j
    for (_, p) in paths
        for (_, j) in p.arcs
            if j in data.N_charging
)

@testset "Valid solution, $(nonlinear ? "nonlinear" : "linear"), time windows $use_time_windows, load $use_load" for
    nonlinear in [false, true],
    use_time_windows in [true, false],
    use_load in [true, false]

    settings = build_settings(; nonlinear, use_time_windows, use_load)
    result = run_insertion_heuristic(data, graph, settings)
    @test !isnothing(result)
    (cost, paths) = result
    (valid, _, _) = check_solution_feasibility(
        paths, data;
        use_load = use_load,
        use_time_windows = use_time_windows,
        charging_function = settings.charging_function,
    )
    @test valid
    @test all(all(<=(1), p.served) for (_, p) in paths)
    @test cost ≈ sum(val * compute_path_cost(data, p) for (val, p) in paths)
    # Every customer is served exactly once
    @test sum(val .* p.served for (val, p) in paths) == ones(Int, data.n_customers)
    # Routes use only arcs of the graph (empty self-loop routes aside)
    @test all(
        a in graph.A
        for (_, p) in paths
            for a in p.arcs
                if a[1] != a[2]
    )
    if (
        use_time_windows
        && use_load
    )
        @test cost ≥ OPTIMUM - 1e-6
    end
end

@testset "Reproducible" begin
    settings = build_settings(; nonlinear = false, use_time_windows = true, use_load = true)
    (cost_1, paths_1) = run_insertion_heuristic(data, graph, settings; seed = 3)
    (cost_2, paths_2) = run_insertion_heuristic(data, graph, settings; seed = 3)
    @test cost_1 == cost_2
    @test [get_nodes(p) for (_, p) in paths_1] == [get_nodes(p) for (_, p) in paths_2]
    # One deterministic start is never better than the best of several
    (cost_single, _) = run_insertion_heuristic(data, graph, settings; n_starts = 1)
    @test cost_1 ≤ cost_single
end

@testset "Branching decisions" begin
    settings = build_settings(; nonlinear = false, use_time_windows = true, use_load = true)
    (_, root_paths) = run_insertion_heuristic(data, graph, settings)
    used_stations = get_visited_stations(root_paths)
    @test !isempty(used_stations)

    # A removed arc is not used
    used_arc = first(
        a
        for (_, p) in root_paths
            for a in p.arcs
                if (
                    a[1] in data.N_customers
                    && a[2] in data.N_customers
                )
    )
    removed_arcs = Set([used_arc])
    node_graph = build_node_graph(graph, data, removed_arcs)
    result = run_insertion_heuristic(data, node_graph, settings)
    @test !isnothing(result)
    (_, paths) = result
    @test !any(used_arc in p.arcs for (_, p) in paths)
    @test check_solution_fits_node(paths, Set{ArcSetRow}(), removed_arcs)

    # A `≤ 0` row on the visits to a station used at the root is respected
    s = minimum(used_stations)
    row = ArcSetRow(arcs_into_charging_station(s, data), :le, 0)
    result = run_insertion_heuristic(data, graph, settings; rows = Set([row]))
    @test !isnothing(result)
    (_, paths) = result
    @test !(s in get_visited_stations(paths))
    @test check_solution_fits_node(paths, Set([row]), Set{Tuple{Int, Int}}())

    # A `≥ 1` row on the visits to a station unused at the root is met
    unused_stations = setdiff(Set(data.N_charging), used_stations)
    @test !isempty(unused_stations)
    met_any = false
    for s in sort(collect(unused_stations))
        row = ArcSetRow(arcs_into_charging_station(s, data), :ge, 1)
        result = run_insertion_heuristic(data, graph, settings; rows = Set([row]))
        @test !isnothing(result)
        (_, paths) = result
        if check_solution_fits_node(paths, Set([row]), Set{Tuple{Int, Int}}())
            met_any = true
            @test s in get_visited_stations(paths)
        end
    end
    @test met_any
end

@testset "Fit of a solution to a node" begin
    settings = build_settings(; nonlinear = false, use_time_windows = true, use_load = true)
    (_, paths) = run_insertion_heuristic(data, graph, settings)
    used_arc = first(a for (_, p) in paths for a in p.arcs if a[1] != a[2])
    no_rows = Set{ArcSetRow}()
    no_arcs = Set{Tuple{Int, Int}}()
    @test check_solution_fits_node(paths, no_rows, no_arcs)
    @test !check_solution_fits_node(Tuple{Float64, Path}[], no_rows, no_arcs)
    @test !check_solution_fits_node(paths, no_rows, Set([used_arc]))
    @test !check_solution_fits_node(paths, Set([ArcSetRow([used_arc], :le, 0)]), no_arcs)
    @test check_solution_fits_node(paths, Set([ArcSetRow([used_arc], :ge, 1)]), no_arcs)
end

@testset "Depots too far apart for one charge" begin
    # On 042_7_3_7_8_big_01, vehicles start at four depots on one side of the
    # strip, routes must end at the four on the other, and no start depot can
    # reach an end depot on one charge: every route goes through a chain of at
    # least three stations
    far_data = read_evrptw_instance(
        "042_7_3_7_8_big_01", 1;
        multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
    )
    far_graph = generate_graph_from_data(far_data)
    start_depots = [
        d
        for d in far_data.N_depots
            if far_data.v_start[d] > 0
    ]
    end_depots = [
        d
        for d in far_data.N_depots
            if far_data.v_end[d] > 0
    ]
    @test !any(
        (a, b) in far_graph.A
        for a in start_depots
            for b in end_depots
    )
    settings = ProblemSettings(use_load = true, use_time_windows = true)
    result = run_insertion_heuristic(far_data, far_graph, settings; n_starts = 1)
    @test !isnothing(result)
    (_, paths) = result
    (valid, _, _) = check_solution_feasibility(
        paths, far_data;
        use_load = true, use_time_windows = true,
    )
    @test valid
end

@testset "Time limit" begin
    settings = build_settings(; nonlinear = false, use_time_windows = true, use_load = true)
    @test isnothing(run_insertion_heuristic(data, graph, settings; time_limit = 0.0))
end
