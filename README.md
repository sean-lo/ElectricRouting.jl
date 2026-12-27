# Subpath-based Column Generation for Electric Vehicle Routing Problems

This repository implements the algorithm and experiment suite for the paper: "Subpath-based Column Generation for Electric Vehicle Routing Problems" by Alexandre Jacquillat and Sean Lo. The paper can be found [here](https://arxiv.org/abs/2407.02640).

Please cite this paper as:
```
@misc{jacquillat2024subpath,
      title={Subpath-Based Column Generation for Electric Vehicle Routing Problems}, 
      author={Alexandre Jacquillat and Sean Lo},
      year={2024},
      eprint={2407.02640},
      archivePrefix={arXiv},
      primaryClass={math.OC},
      url={https://arxiv.org/abs/2407.02640}, 
}
```
<!-- TODO: add links to paper -->

## Usage

1) Create an instance `data::EVRPData` (found in `src/utils_core.jl`), either:
- by reading an instance from [Desaulniers et al (2016)](https://pubsonline.informs.org/doi/10.1287/opre.2016.1535) via `read_evrptw_instance()` in `src/read_evrptw_data.jl`,
- or via `generate_instance()` in `src/instance_generation.jl`.
2) Create a graph `graph::EVRPGraph` from the problem instance using `generate_graph_from_data()`.
3) Implement column generation on the set-partitioning formulation, augmented with *ng*-routes and subset-row cuts, via the function `solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts()` (found in `src/path_formulation.jl`)

Important arguments:
- `method::String = "subpath_monodirectional"`: `"subpath_monodirectional"` (our subpath-based labeling), `"subpath_bidirectional"` (our subpath-based labeling, with partial paths labeled forward from start depots and backward from end depots, then joined at a charging station; linear charging only), `"path_monodirectional"` or `"path_bidirectional"`, where the last two implement the path-based labeling methods of [Desaulniers et al (2016)](https://pubsonline.informs.org/doi/10.1287/opre.2016.1535) for linear charging and of Nafstad, Desaulniers & Stålhane (2025) for nonlinear charging
- `use_time_windows::Bool = false`: whether to include time window constraints.
- `use_load::Bool = false`: whether to include vehicle capacity constraints.
- Nonlinear charging:
    - `use_nonlinear_charging::Bool = false`: whether to use a nonlinear charging schedule $g$ (otherwise charging is linear, one unit of charge per unit of time).
    - `charging_function::PiecewiseLinearIncreasingConcaveFunction = montoya_charging_function(data.B)`: the concave charging schedule $g$, used when `use_nonlinear_charging = true` (only piecewise linear functions currently supported). The default has the shape of the 22 kW charger of [Montoya et al (2017)](https://doi.org/10.1016/j.trb.2017.02.004), scaled so that a full charge takes as long as with linear charging.
- `use_pruned_graph::Bool = true`: whether to attempt heuristic pricing on a subset of arcs (number of arcs entering/leaving each node controlled in `prune_graph_outdegree_sequence`)
- `pricing_exploration_method::String = "bestfirst"`: in what order to retrieve unexplored, nondominated subpaths / paths from queue.
- Dual smoothing and the Lagrangian bound:
    - `dual_smoothing::String = "none"`: `"none"` prices at the optimal duals $\pi_{\text{out}}$ of the master; `"neame"` (Neame 1999) or `"wentges"` (Wentges 1997) price at $\alpha \bar\pi + (1 - \alpha) \pi_{\text{out}}$, where the stability center $\bar\pi$ is the previous smoothed point (Neame) or the one with the best Lagrangian bound from exact pricing (Wentges). After a mispricing, $\alpha$ is decreased as in [Pessoa et al (2018)](https://doi.org/10.1287/ijoc.2017.0784), so column generation still ends by pricing at $\pi_{\text{out}}$. Smoothing starts once no artificial column is in the LP solution.
    - `dual_smoothing_alpha::Float64 = 0.8`: the smoothing parameter $\alpha \in [0, 1)$.
    - `stop_on_lagrangian_bound::Bool = false`: stop column generation once the Lagrangian bound from exact pricing is within a relative $10^{-6}$ of the LP value, or (in branch-and-price) reaches the value needed to improve on the incumbent, which prunes the node.
- Path elementarity: pricing always solves the *ng*-route relaxation [(Baldacci et al 2011)](https://pubsonline.informs.org/doi/10.1287/opre.1110.0975). For elementary routes, use full neighborhoods: `ng_neighborhoods = compute_ngroute_neighborhoods(data, data.n_customers, data.n_customers)`.
    - `ngroute_neighborhood_size::Union{Int, Nothing} = nothing`: the number of customer nodes to include in the *ng*-set of each node; `nothing` means `Int(ceil(sqrt(data.n_customers)))`
    - `ngroute_neighborhood_charging_size::Int = 1`: the number of (nearest) customer nodes to include in the *ng*-set of each charging station, between `0` and `data.n_customers` (each charging station is always in its own *ng*-set)
    - `ng_neighborhoods::Union{BitMatrix, Nothing} = nothing`: the *ng*-neighborhoods at each node: `ng_neighborhoods[i, j] = 1` iff node `i` is in the *ng*-neighborhood of node `j`. `nothing` means the neighborhoods given by the two sizes above.
    - `use_adaptive_ngroute::Bool = true`: whether to adaptively grow *ng*-relaxations according to [Martinelli et al (2014)](https://www.sciencedirect.com/science/article/abs/pii/S0377221714004123)
- Cutting planes
    - `use_SR3_cuts::Bool = true`: whether to use subset-row inequalities, first introduced in [Jepsen et al (2008)](https://pubsonline.informs.org/doi/10.1287/opre.1070.0449)
    - `max_SR3_cuts::Int = 5`: how many cuts to add after each cut separation procedure; recommended to be a small number since cuts increase the pricing problem complexity
    - `randomize_cuts::Bool = false`: if `true`, selects which cuts to add in a random manner (weighted by violation of incumbent solution); if `false`, adds cuts greedily according to violation.
- `verbose::Bool = true`: whether to print output as the algorithm progresses
- `time_limit::Float64 = Inf`: time limit in seconds for the overall algorithm.

4) Solve the problem exactly by branch-and-price via `branch_and_price()` (found in `src/branch_and_price.jl`), which solves the LP relaxation at each node by the column generation above and returns a `BPResult` (status, best solution, bounds, gap and a log of the nodes). It takes most of the arguments above (adaptive *ng*-routes are always used, and `verbose` is a level from 0 to 4), plus branch-and-price options documented in `BPOptions`, among which:
- Primal heuristics:
    - `use_IP_heuristic::Bool = false`: solve the master problem as an integer program over its columns at the root, then at the first fractional node solved at least `IP_heuristic_every` nodes after the last time.
    - `IP_heuristic_every::Int = 1`: how many nodes apart the IP heuristic runs, if used.
    - `use_insertion_heuristic::Bool = false`: before column generation, at the root and at each node that no known solution satisfies (the incumbent, or the solution inherited from its parent), build a solution by regret insertion with one deterministic start (`run_insertion_heuristic()` in `src/insertion_heuristic.jl`). It uses only the node's arcs and keeps its branching constraints as satisfied as it can. Its routes are added to the master problem, and its solution may become the incumbent.
    - `insertion_heuristic_time_limit::Float64 = 10.0`: time limit in seconds for the insertion heuristic at each node.

The insertion heuristic can also be run on its own: `run_insertion_heuristic(data, graph, ProblemSettings(use_load = true, use_time_windows = true))` returns `(cost, paths)`, or `nothing` if it finds no solution.
