# Unit test for the duals of the restricted master: with arc-set rows of both
# senses, 2-path cut rows and SR3 rows in the master, the reduced cost of a
# path rebuilt from the modified arc costs
# (`compute_arc_modified_costs(data, duals)`) and the SR3 duals must equal
#   - the reduced cost each pricing method reports for the paths it generates,
#   - Gurobi's reduced cost of every column of the master.
# This checks the coefficients and dual signs of every row type, and that the
# labeling algorithms charge each arc its modified cost.
# Run from the repo root: julia --project=. test/test_master_duals.jl

using Test
using JuMP
using Gurobi
using ElectricRouting
using ElectricRouting: ColumnPool, add_column!, get_active_column_ids,
    generate_artificial_paths, add_empty_paths!, build_restricted_master,
    run_column_generation!, solve_master_linear_relaxation!,
    collect_path_solution_support, separate_SR3_cuts, add_SR3_constraints_to_master!,
    ArcSetRow, compute_arc_set_coefficient, add_arc_set_row!, remove_arc_set_row!, remove_SR3_constraint!,
    compute_two_path_coefficient, add_two_path_cuts!,
    Duals, compute_arc_modified_costs, compute_SR3_coefficient

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GRB_ENV = Gurobi.Env()

data = read_evrptw_instance(
    "016_08_small_01", 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)
linear_settings = ProblemSettings(use_load = true, use_time_windows = true)
nonlinear_settings = ProblemSettings(
    use_load = true, use_time_windows = true,
    charging_function = montoya_charging_function(data.B),
)
options = CGOptions(
    pricing_method = SubpathMonodirectional(),
    ngroute_neighborhood_size = 5,
    max_SR3_cuts = 3,
    verbose = false,
)
ng_neighborhoods = compute_ngroute_neighborhoods(data, options)

"Reduced cost of `p` rebuilt from the modified arc costs and the SR3 duals."
function rebuilt_reduced_cost(p, modified_costs, duals)
    return (
        sum(modified_costs[i, j] for (i, j) in p.arcs)
        - sum((λ * compute_SR3_coefficient(p, S) for (S, λ) in pairs(duals.λ)); init = 0.0)
    )
end

"Solve the master's LP and return its duals."
function solve_lp!(rmp)
    results = solve_master_linear_relaxation!(
        rmp, Dict{String, Any}(k => [] for k in ["objective", "κ", "μ", "ν", "λ", "lp_relaxation_solution_time_taken"]),
        String[], data; verbose = false,
    )
    @assert !results["errored"]
    return results
end

function run_cg!(rmp)
    (timed_out, results, params) = run_column_generation!(
        rmp, data, graph, linear_settings, options, String[];
        ng_neighborhoods = ng_neighborhoods,
    )
    @assert !timed_out && params["converged"]
    return results
end

# Master with the artificial and empty routes, solved by column generation
initial_paths = generate_artificial_paths(data)
add_empty_paths!(initial_paths, data)
pool = ColumnPool()
for (state_pair, paths) in pairs(initial_paths), p in paths
    add_column!(pool, data, p, state_pair)
end
rmp = build_restricted_master(data, pool; Env = GRB_ENV)
lp = run_cg!(rmp)
lp_paths = collect_path_solution_support(lp, pool, data)

# Arc-set rows that cut off the LP solution: fewer routes than it uses, and
# more visits than it makes to the station it visits least (rounded down)
route_arcs = [(n, j) for n in data.N_depots for j in data.N_nodes if j != n && (n, j) in graph.A]
station = first(data.N_charging)
station_arcs = [(i, station) for i in data.N_nodes if (i, station) in graph.A]
route_count = sum(val * count(in(Set(route_arcs)), p.arcs) for (val, p) in lp_paths)
station_count = sum(val * count(in(Set(station_arcs)), p.arcs) for (val, p) in lp_paths)
rows = [
    ArcSetRow(route_arcs, :le, ceil(Int, route_count - 1e-6) - 1),
    ArcSetRow(station_arcs, :ge, floor(Int, station_count + 1e-6) + 1),
]
for row in rows
    add_arc_set_row!(rmp, row)
end
# 2-path rows that cut off the LP solution: on each pair of customers
# visited one after the other by a route of the LP solution, if fewer than
# two units of flow enter it. They need not be valid inequalities: only
# their duals are checked.
two_path_inflow(W) = sum(val * compute_two_path_coefficient(W, p) for (val, p) in lp_paths)
two_path_Ws = unique([
    sort([i, j])
    for (_, p) in lp_paths if !p.artificial
    for (i, j) in p.arcs if i in data.N_customers && j in data.N_customers
])
filter!(W -> two_path_inflow(W) < 2 - 1e-6, two_path_Ws)
@assert !isempty(two_path_Ws)
add_two_path_cuts!(rmp, [(2 - two_path_inflow(W), W) for W in two_path_Ws])
SR3_cuts = separate_SR3_cuts(lp_paths, data, options, String[])
add_SR3_constraints_to_master!(rmp, SR3_cuts)

@testset "ArcSetRow" begin
    @test ArcSetRow([(1, 2), (3, 4)], :ge, 1) == ArcSetRow([(3, 4), (1, 2), (1, 2)], :ge, 1)
    @test hash(ArcSetRow([(1, 2), (3, 4)], :ge, 1)) == hash(ArcSetRow([(3, 4), (1, 2)], :ge, 1))
    @test ArcSetRow([(1, 2)], :ge, 1) != ArcSetRow([(1, 2)], :le, 1)
    @test_throws ArgumentError ArcSetRow([(1, 2)], :eq, 1)
    @test_throws ArgumentError add_arc_set_row!(rmp, rows[1])
end

@testset "2-path coefficient" begin
    (d, s) = (first(data.N_depots), first(data.N_charging))
    (c1, c2, c3) = data.N_customers[1:3]
    path(nodes...) = Path(
        subpaths = Subpath[], charging_arcs = ChargingArc[], served = zeros(Int, data.n_customers),
        load = 0, arcs = [(nodes[k], nodes[k+1]) for k in 1:length(nodes)-1],
    )
    W = sort([c1, c2, s])
    @test compute_two_path_coefficient(W, path(d, c1, c2, d)) == 1
    @test compute_two_path_coefficient(W, path(d, c1, s, c2, d)) == 1
    @test compute_two_path_coefficient(W, path(d, c1, c3, c2, d)) == 2
    @test compute_two_path_coefficient(W, path(d, c3, d)) == 0
    @test_throws ArgumentError add_two_path_cuts!(rmp, [(0.0, two_path_Ws[1])])
end

@testset "Pricing reduced costs, $(nameof(typeof(method))), $(nonlinear ? "nonlinear" : "linear")" for
    (method, nonlinear) in [
        (method, nonlinear)
        for method in [SubpathMonodirectional(), SubpathBidirectional(), PathMonodirectional(), PathBidirectional()]
        for nonlinear in [false, true]
            if !(method isa SubpathBidirectional && nonlinear)
    ]

    lp = solve_lp!(rmp)
    duals = lp["duals"]
    modified_costs = compute_arc_modified_costs(data, duals)
    result = solve_pricing_problem(
        method, data, graph, nonlinear ? nonlinear_settings : linear_settings,
        modified_costs, duals.λ; ng_neighborhoods = ng_neighborhoods,
    )
    generated = [(c, p) for paths in values(result.paths) for (c, p) in paths]
    @test !isempty(generated)
    for (c, p) in generated
        @test c ≈ rebuilt_reduced_cost(p, modified_costs, duals) atol = 1e-4 rtol = 1e-9
    end
end

@testset "Master reduced costs and coefficients" begin
    # Columns added after the rows get their coefficients in add_paths_to_master!
    n_before = length(pool.columns)
    run_cg!(rmp)
    @test length(pool.columns) > n_before
    lp = solve_lp!(rmp)
    duals = lp["duals"]
    @test all(abs(duals.arc_set[row]) > 1e-6 for row in rows)
    @test duals.arc_set[rows[1]] < 0 && duals.arc_set[rows[2]] > 0
    @test all(duals.two_path[W] ≥ -1e-6 for W in two_path_Ws)
    @test any(duals.two_path[W] > 1e-6 for W in two_path_Ws)
    modified_costs = compute_arc_modified_costs(data, duals)
    for id in get_active_column_ids(pool)
        p = pool.columns[id].path
        for row in rows
            (con, _) = rmp.arc_set_rows[row]
            @test normalized_coefficient(con, rmp.z[id]) == compute_arc_set_coefficient(row, p)
        end
        for W in two_path_Ws
            (con, _) = rmp.two_path_cuts[W]
            @test normalized_coefficient(con, rmp.z[id]) == compute_two_path_coefficient(W, p)
        end
        p.artificial && continue
        @test reduced_cost(rmp.z[id]) ≈ rebuilt_reduced_cost(p, modified_costs, duals) atol = 1e-4 rtol = 1e-9
    end
end

@testset "Removing rows" begin
    for row in rows
        remove_arc_set_row!(rmp, row)
    end
    for (_, S) in SR3_cuts
        remove_SR3_constraint!(rmp, S)
    end
    @test isempty(rmp.arc_set_rows) && isempty(rmp.SR3_constraints)
    # 2-path cuts are valid everywhere, so they are never removed
    @test num_constraints(rmp.model; count_variable_in_set_constraints = false) ==
        2 * data.n_depots + data.n_customers + length(rmp.two_path_cuts)
    lp = solve_lp!(rmp)
    @test isempty(lp["duals"].arc_set) && isempty(lp["duals"].λ)
end
