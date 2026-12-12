# Unit test for the duals of the restricted master: with arc-set rows of both
# senses and SR3 rows in the master, the reduced cost of a path rebuilt from
# the modified arc costs (`compute_arc_modified_costs(data, duals)`) and the
# SR3 duals must equal
#   - the reduced cost each pricing method reports for the paths it generates,
#   - Gurobi's reduced cost of every column of the master.
# This checks the coefficients and dual signs of every row type, and that the
# labeling algorithms charge each arc its modified cost.
# Run from the repo root: julia --project=. test/test_master_duals.jl

using Test
using JuMP
using Gurobi
using ElectricRouting
using ElectricRouting: ColumnPool, add_column!, active_column_ids,
    generate_artificial_paths, add_empty_paths!, path_formulation_build_model,
    path_formulation_column_generation!, path_formulation_column_generation_solve_linear_relaxation!,
    collect_path_solution_support, separate_SR3_cuts, add_SR3_constraints_to_path_model!,
    ArcSetRow, arc_set_coefficient, add_arc_set_row!, remove_arc_set_row!, remove_SR3_constraint!,
    Duals, compute_arc_modified_costs, check_path_in_SR3_constraint

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GRB_ENV = Gurobi.Env()

data = read_evrptw_instance(
    "016_08_small_01", 10, 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)
linear_settings = ProblemSettings(use_load = true, use_time_windows = true)
nonlinear_settings = ProblemSettings(
    use_load = true, use_time_windows = true,
    charging_function = montoya_charging_function(data.B),
)
options = CGOptions(
    pricing_method = SubpathStitching(),
    ngroute_neighborhood_size = 5,
    max_SR3_cuts = 3,
    verbose = false,
)
ng_neighborhoods = compute_ngroute_neighborhoods(data, options)

"Reduced cost of `p` rebuilt from the modified arc costs and the SR3 duals."
function rebuilt_reduced_cost(p, modified_costs, duals)
    return (
        sum(modified_costs[i, j] for (i, j) in p.arcs)
        - sum((λ * check_path_in_SR3_constraint(p, S) for (S, λ) in pairs(duals.λ)); init = 0.0)
    )
end

"Solve the master's LP and return its duals."
function solve_lp!(rmp)
    results = path_formulation_column_generation_solve_linear_relaxation!(
        rmp, Dict{String, Any}(k => [] for k in ["objective", "κ", "μ", "ν", "λ", "lp_relaxation_solution_time_taken"]),
        String[], data; verbose = false,
    )
    @assert !results["errored"]
    return results
end

function run_cg!(rmp)
    (timed_out, results, params) = path_formulation_column_generation!(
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
rmp = path_formulation_build_model(data, pool; Env = GRB_ENV)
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
SR3_cuts = separate_SR3_cuts(lp_paths, data, options, String[])
add_SR3_constraints_to_path_model!(rmp, SR3_cuts)

@testset "ArcSetRow" begin
    @test ArcSetRow([(1, 2), (3, 4)], :ge, 1) == ArcSetRow([(3, 4), (1, 2), (1, 2)], :ge, 1)
    @test hash(ArcSetRow([(1, 2), (3, 4)], :ge, 1)) == hash(ArcSetRow([(3, 4), (1, 2)], :ge, 1))
    @test ArcSetRow([(1, 2)], :ge, 1) != ArcSetRow([(1, 2)], :le, 1)
    @test_throws ArgumentError ArcSetRow([(1, 2)], :eq, 1)
    @test_throws ArgumentError add_arc_set_row!(rmp, rows[1])
end

@testset "Pricing reduced costs, $(nameof(typeof(method))), $(nonlinear ? "nonlinear" : "linear")" for
    method in [SubpathStitching(), Monodirectional(), Bidirectional()],
    nonlinear in [false, true]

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
    # Columns added after the rows get their coefficients in add_paths_to_path_model!
    n_before = length(pool.columns)
    run_cg!(rmp)
    @test length(pool.columns) > n_before
    lp = solve_lp!(rmp)
    duals = lp["duals"]
    @test all(abs(duals.arc_set[row]) > 1e-6 for row in rows)
    @test duals.arc_set[rows[1]] < 0 && duals.arc_set[rows[2]] > 0
    modified_costs = compute_arc_modified_costs(data, duals)
    for id in active_column_ids(pool)
        p = pool.columns[id].path
        for row in rows
            (con, _) = rmp.arc_set_rows[row]
            @test normalized_coefficient(con, rmp.z[id]) == arc_set_coefficient(row, p)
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
    @test num_constraints(rmp.model; count_variable_in_set_constraints = false) ==
        2 * data.n_depots + data.n_customers
    lp = solve_lp!(rmp)
    @test isempty(lp["duals"].arc_set) && isempty(lp["duals"].λ)
end
