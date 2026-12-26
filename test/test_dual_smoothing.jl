# Unit test for dual smoothing (Neame, Wentges) and the Lagrangian bound in
# column generation (`run_column_generation!` in src/path_formulation.jl).
# With fixed ng-neighborhoods and no cuts, column generation solves a fixed
# LP, so every smoothing scheme must converge to the same LP value as
# pricing at the master's duals, for every pricing method, with linear and
# nonlinear charging ("subpath_bidirectional": linear only), with and without
# heuristic pricing on pruned graphs. Wentges smoothing with α = 0.99 forces
# mispricings. Every Lagrangian bound must be at most the LP value, and the
# last one, from exact pricing at the master's duals, equal to it. With
# `stop_on_lagrangian_bound`, column generation must give the same LP value,
# and stop a node as soon as the bound reaches a cutoff below it.
# Branch-and-price with smoothing must prove the optimum of the instance of
# test_branch_and_price.jl.
# Run from the repo root: julia --project=. test/test_dual_smoothing.jl

using Test
using Gurobi
using ElectricRouting
using ElectricRouting: ColumnPool, add_column!, generate_artificial_paths, add_empty_paths!,
    build_restricted_master, run_column_generation!, solve_node!,
    Duals, ArcSetRow, combine_duals, parse_dual_smoothing

const ROOT = normpath(joinpath(@__DIR__, ".."))
const DATA_DIR = joinpath(ROOT, "data", "evrptw_multidepot")
const GRB_ENV = Gurobi.Env()

"A master with the artificial and empty routes only."
function build_initial_master(data)
    initial_paths = generate_artificial_paths(data)
    add_empty_paths!(initial_paths, data)
    pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(pool, data, p, state_pair)
    end
    return build_restricted_master(data, pool; Env = GRB_ENV)
end

function build_settings(data, nonlinear)
    return ProblemSettings(
        use_load = true, use_time_windows = true,
        charging_function = nonlinear ? montoya_charging_function(data.B) : LinearCharging(),
    )
end

const PRICING_CASES = [
    (method, nonlinear)
    for method in [SubpathMonodirectional(), SubpathBidirectional(), PathMonodirectional(), PathBidirectional()]
    for nonlinear in [false, true]
        if !(method isa SubpathBidirectional && nonlinear)
]

@testset "Options" begin
    @test CGOptions().dual_smoothing isa NoSmoothing
    @test !CGOptions().stop_on_lagrangian_bound
    @test_throws ArgumentError NeameSmoothing(1.0)
    @test_throws ArgumentError WentgesSmoothing(-0.1)
    @test parse_dual_smoothing("none", 0.5) isa NoSmoothing
    @test parse_dual_smoothing("neame", 0.5) == NeameSmoothing(0.5)
    @test parse_dual_smoothing("wentges", 0.5) == WentgesSmoothing(0.5)
    @test_throws ArgumentError parse_dual_smoothing("foo", 0.5)
end

@testset "combine_duals" begin
    center = Duals(
        Dict(1 => 2.0), Dict(1 => 4.0), [1.0, 3.0],
        Dict((1, 2, 3) => -2.0), Dict{ArcSetRow, Float64}(), Dict([1, 2] => 6.0),
    )
    duals = Duals(
        Dict(1 => 0.0), Dict(1 => 0.0), [3.0, 5.0],
        Dict((1, 2, 3) => 0.0, (2, 3, 4) => -4.0), Dict{ArcSetRow, Float64}(), Dict{Vector{Int}, Float64}(),
    )
    combined = combine_duals(center, duals, 0.75)
    @test combined.κ == Dict(1 => 1.5)
    @test combined.μ == Dict(1 => 3.0)
    @test combined.ν == [1.5, 3.5]
    # Rows of `duals` only, with dual 0 at the center for a row it lacks
    @test combined.λ == Dict((1, 2, 3) => -1.5, (2, 3, 4) => -1.0)
    @test isempty(combined.two_path)
end

@testset "Column generation, $instance, $(nameof(typeof(method))), $(nonlinear ? "nonlinear" : "linear"), $(use_pruned_graph ? "pruned" : "exact")" for
    instance in ["024_4_3_4_8_small_01", "024_4_3_4_8_big_01"],
    (method, nonlinear) in PRICING_CASES,
    use_pruned_graph in [true, false]

    data = read_evrptw_instance(instance, 1; multidepot = true, data_dir = DATA_DIR)
    graph = generate_graph_from_data(data)
    settings = build_settings(data, nonlinear)
    function run_cg(dual_smoothing; stop_on_lagrangian_bound = false)
        options = CGOptions(
            pricing_method = method, ngroute_neighborhood_size = 5, verbose = false,
            use_pruned_graph = use_pruned_graph, dual_smoothing = dual_smoothing,
            stop_on_lagrangian_bound = stop_on_lagrangian_bound,
        )
        ng_neighborhoods = compute_ngroute_neighborhoods(data, options)
        (timed_out, lp, params) = run_column_generation!(
            build_initial_master(data), data, graph, settings, options, String[];
            ng_neighborhoods = ng_neighborhoods,
        )
        @test !timed_out
        @test params["converged"]
        @test !params["cycled"]
        return (lp["objective"], params)
    end

    (objective, params) = run_cg(NoSmoothing())
    @test params["n_mispricings"] == 0
    @test all(==(0.0), params["smoothing_α"])
    # The last iteration prices exactly at the master's duals and finds nothing
    @test params["lagrangian_bound"][end] ≈ objective rtol = 1e-6
    for dual_smoothing in [NoSmoothing(), NeameSmoothing(0.8), WentgesSmoothing(0.8), WentgesSmoothing(0.99)]
        (smoothed_objective, smoothed_params) = run_cg(dual_smoothing)
        @test smoothed_objective ≈ objective rtol = 1e-6
        @test all(
            bound ≤ objective + 1e-6 * abs(objective)
            for bound in smoothed_params["lagrangian_bound"]
                if !isnan(bound)
        )
        (stopped_objective, stopped_params) = run_cg(dual_smoothing; stop_on_lagrangian_bound = true)
        @test stopped_objective ≈ objective rtol = 1e-6
        @test stopped_params["converged_by_lagrangian_bound"]
    end
    # With exact pricing, Wentges smoothing gets a center at once, and α = 0.99
    # forces mispricings
    if !use_pruned_graph
        (_, wentges_params) = run_cg(WentgesSmoothing(0.99))
        @test wentges_params["n_mispricings"] > 0
        @test any(>(0.0), wentges_params["smoothing_α"])
    end
end

@testset "Cutoff, $(nameof(typeof(dual_smoothing)))" for
    dual_smoothing in [NoSmoothing(), NeameSmoothing(0.5), WentgesSmoothing(0.5)]

    data = read_evrptw_instance("036_4_3_4_8_big_01", 1; multidepot = true, data_dir = DATA_DIR)
    graph = generate_graph_from_data(data)
    settings = build_settings(data, false)
    function run_node(; stop_on_lagrangian_bound, cutoff)
        options = CGOptions(
            pricing_method = SubpathMonodirectional(), ngroute_neighborhood_size = 5, verbose = false,
            use_pruned_graph = false, dual_smoothing = dual_smoothing,
            stop_on_lagrangian_bound = stop_on_lagrangian_bound,
        )
        return solve_node!(
            build_initial_master(data), data, graph, settings, options,
            compute_ngroute_neighborhoods(data, options);
            max_SR3_rounds = 0, cutoff = cutoff,
        )
    end

    exact = run_node(; stop_on_lagrangian_bound = false, cutoff = Inf)
    @test exact.status == :optimal
    cutoff = exact.objective - 0.01 * abs(exact.objective)
    stopped = run_node(; stop_on_lagrangian_bound = true, cutoff = cutoff)
    # The bound reached the cutoff: it is the node's objective, a lower bound
    # on its LP value
    @test stopped.status == :optimal
    @test cutoff ≤ stopped.objective ≤ exact.objective + 1e-6 * abs(exact.objective)
    @test stopped.n_CG_iterations < exact.n_CG_iterations
end

@testset "Branch-and-price, $dual_smoothing, $(stop_on_lagrangian_bound ? "" : "no ")stop on bound" for
    dual_smoothing in ["neame", "wentges"],
    stop_on_lagrangian_bound in [false, true]

    # The instance and optimum of test_branch_and_price.jl, which needs branching
    data = read_evrptw_instance(
        "024_4_3_4_8_big_01", 1;
        n_vehicles = 13,
        multidepot = true, data_dir = DATA_DIR,
    )
    graph = generate_graph_from_data(data)
    r = branch_and_price(
        data, graph;
        Env = GRB_ENV, method = "path_monodirectional",
        use_time_windows = true, use_load = true,
        ngroute_neighborhood_size = 5,
        dual_smoothing = dual_smoothing, dual_smoothing_alpha = 0.5,
        stop_on_lagrangian_bound = stop_on_lagrangian_bound,
        verbose = 0,
    )
    @test r.status == :optimal
    @test r.upper_bound ≈ 361162.0
    @test r.lower_bound ≈ 361162.0
    @test r.n_nodes > 1
    (valid, _, _) = check_solution_feasibility(r.paths, data; use_load = true, use_time_windows = true)
    @test valid
end
