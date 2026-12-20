"""
    ElectricRouting

Subpath-based column generation for electric vehicle routing problems
(Jacquillat & Lo, arXiv:2407.02640), with the path-based labeling benchmarks
of Desaulniers et al. (2016) and Nafstad, Desaulniers & Stålhane (2025), and
an arc-based MIP baseline.

The source files can still be `include`d directly, in the order below.
"""
module ElectricRouting

include("utils_core.jl")
include("utils_labeling.jl")
include("nonlinear_charging.jl")
include("feasibility.jl")
include("read_evrptw_data.jl")
include("instance_generation.jl")
include("two_path_cuts.jl")
include("path_formulation.jl")
include("subpath_stitching.jl")
include("desaulniers_benchmark.jl")
include("nafstad_benchmark.jl")
include("insertion_heuristic.jl")
include("branch_and_price.jl")
include("arc_formulation.jl")
include("plotting.jl")

# Core types
export EVRPData, EVRPGraph, Path, Subpath, ChargingArc

# Charging functions
export LinearCharging,
    PiecewiseLinearIncreasingConcaveFunction,
    montoya_charging_function,
    PiecewiseLinearIncreasingConvexFunction,
    PiecewiseLinearFunction,
    invert, compute_charging_duration, compute_end_charge

# Problem settings
export ProblemSettings, CGOptions
export PricingMethod, SubpathMonodirectional, SubpathBidirectional,
    PathMonodirectional, PathBidirectional,
    PricingResult, solve_pricing_problem
export ExplorationMethod, BestFirst, BreadthFirst
export DualSmoothing, NoSmoothing, NeameSmoothing, WentgesSmoothing

# Instances and graphs
export generate_instance, generate_graph_from_data, prune_graph,
    compute_ngroute_neighborhoods, write_instance_evrptw_format, plot_instance,
    set_vehicles, set_n_vehicles
export read_evrptw_instance, stretch_time_windows!, remove_time_windows!,
    duplicate_time_horizon!, scale_and_round_to_int

# Column generation (path formulation)
export solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts,
    get_path_solution_metrics, write_path_solution_metrics

# Primal heuristic
export run_insertion_heuristic

# Branch-and-price
export branch_and_price, BPResult

# Feasibility checks
export check_path_feasibility, check_paths_feasibility, check_solution_feasibility

# Arc formulation baseline
export solve_arc_formulation, preprocess_graph_for_arc_formulation

end # module
