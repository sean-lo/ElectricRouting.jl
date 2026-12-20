using Graphs

"""
Path-based labeling for linear charging, after Desaulniers, Errico, Irnich &
Schneider (2016), Section 4.1.2 (EVRPTW with multiple partial recharges): the
benchmark for methods `"path_monodirectional"` and `"path_bidirectional"`
when charging is linear (`ProblemSettings{LinearCharging}`). With a concave
charging function these methods follow Nafstad, Desaulniers & Stålhane
(2025), in `nafstad_benchmark.jl`.

A label carries the resources T^tMin, T^tMax, T^rtMax and T^rch of the paper
and extends them with its resource extension functions (7)
(`extend_bpath_time_charge`). Recharging is decided a posteriori: the label
records, for each arc, the recharging time added at the last station visited
(slack and excess), from which `convert_bpath_label_to_path` rebuilds the
schedule. Dominance compares the three time resources together with cost,
load and ng-route resources. Under linear charging, charge is measured in
time units (one unit of charge per unit of time).
"""

"""
    BPathLabel

Path label of Desaulniers et al. (2016) for linear charging, from the start
node through `nodes`:
- `cost`: reduced cost, including the cut duals;
- `excesses`, `slacks`: for each arc, the recharging time added at the last
  station visited before it, to have enough charge (X_ij) and while waiting
  for a time window (S_ij);
- `recharged`: number of stations visited (T^rch; only whether it is 0 matters);
- `time_mincharge`: earliest service start time at the last node (T^tMin);
- `time_maxcharge`: earliest service start time at the last node if the
  vehicle recharges as much as possible at the last station (T^tMax);
- `time_maxrecharge`: maximum recharging time that the rest of the route may
  still ask of the last station (T^rtMax), or, before any station, the charge
  used so far;
- `load`, `ng_fset` (ng-route memory), `cut_flabels` (SR3 cut states);
- `dominated`: whether a dominating label removed it from its node's labels.
"""
Base.@kwdef mutable struct BPathLabel <: Label
    cost::Float64
    nodes::Vector{Int}
    excesses::Vector{Float64}
    slacks::Vector{Float64}
    recharged::Int
    time_mincharge::Float64
    time_maxcharge::Float64
    time_maxrecharge::Float64
    load::Int
    ng_fset::BitVector
    cut_flabels::BitVector
    dominated::Bool = false
end

# Priority of a label in best-first labeling: smallest first
get_label_priority_key(p::BPathLabel) = (
    # Necessary for sorting purposes
    p.cost,
    # Helpful for sorting purposes: the three time resources compared by dominance
    p.time_mincharge,
    p.time_mincharge + p.time_maxrecharge,
    p.time_mincharge + p.time_maxrecharge - p.time_maxcharge,
    p.load,
    # Breaks the remaining ties deterministically
    p.nodes,
)

const BPATH_PRIORITY_KEY_TYPE = Tuple{
    Float64,
    Float64,
    Float64,
    Float64,
    Int,
    Vector{Int},
}

"""
    create_new_bpath_label(starting_node, data; n_cuts = 0)

The label of the empty path at `starting_node`: zero cost and load, service
starting at α[starting_node] with a full battery and no station visited.
"""
function create_new_bpath_label(
    starting_node::Int,
    data::EVRPData,
    ;
    n_cuts::Int = 0,
)
    ng_fset = falses(data.n_nodes)
    ng_fset[starting_node] = true
    α = Float64(data.α[starting_node])
    return BPathLabel(
        cost = 0.0,
        nodes = [starting_node],
        excesses = Float64[],
        slacks = Float64[],
        recharged = 0,
        time_mincharge = α,
        time_maxcharge = α,
        time_maxrecharge = 0.0,
        load = 0,
        ng_fset = ng_fset,
        cut_flabels = falses(n_cuts),
    )
end

"""
    extend_bpath_time_charge(p::BPathLabel, data, current_node, next_node)

Time and charge part of extending `p` along arc `(current_node, next_node)`:
the resource extension functions (7a)-(7c) of Desaulniers et al. (2016) for
partial recharges, with `time_mincharge`, `time_maxcharge`,
`time_maxrecharge` and `recharged` as their T^tMin, T^tMax, T^rtMax and
T^rch. Returns a named tuple with `feasible`, the three new resources, and the
slack and excess used to rebuild the schedule; it allocates nothing.
"""
@inline function extend_bpath_time_charge(
    p::BPathLabel,
    data::EVRPData,
    current_node::Int,
    next_node::Int,
)
    infeasible = (
        feasible = false,
        time_mincharge = 0.0,
        time_maxcharge = 0.0,
        time_maxrecharge = 0.0,
        slack = 0.0,
        excess = 0.0,
    )
    t_ij = data.t[current_node, next_node]
    q_ij = data.q[current_node, next_node]
    at_station = current_node in data.N_charging

    # Recharging time that fits in the wait for the time window at next_node
    if at_station
        slack = max(
            0,
            min(
                data.α[next_node] - p.time_mincharge - t_ij,
                p.time_maxrecharge,
            )
        )
    else
        slack = max(
            0,
            min(
                data.α[next_node] - p.time_mincharge - t_ij,
                p.time_maxcharge - p.time_mincharge,
            )
        )
    end

    # Recharging time to add so that the battery suffices
    excess = max(
        0,
        max(
            0,
            p.time_maxrecharge - slack,
        )
        - (data.B - q_ij),
    )

    time_mincharge = max(
        data.α[next_node],
        p.time_mincharge + t_ij
    )
    if p.recharged > 0
        time_mincharge += excess
    end

    if at_station
        time_maxcharge = min(
            data.β[next_node],
            max(
                data.α[next_node],
                p.time_mincharge + p.time_maxrecharge + t_ij,
            )
        )
    else
        time_maxcharge = min(
            data.β[next_node],
            max(
                data.α[next_node],
                p.time_maxcharge + t_ij,
            )
        )
    end

    # Time windows
    if time_mincharge > data.β[next_node] + TIME_CHARGE_TOL
        return infeasible
    end
    if time_mincharge > time_maxcharge + TIME_CHARGE_TOL
        return infeasible
    end

    # Battery capacity
    if p.recharged == 0
        time_maxrecharge = p.time_maxrecharge + q_ij
        if time_maxrecharge > data.B + TIME_CHARGE_TOL
            return infeasible
        end
    else
        time_maxrecharge = min(
            data.B,
            max(
                0,
                p.time_maxrecharge - slack,
            )
            + q_ij
        )
    end

    return (
        feasible = true,
        time_mincharge = Float64(time_mincharge),
        time_maxcharge = Float64(time_maxcharge),
        time_maxrecharge = Float64(time_maxrecharge),
        slack = Float64(slack),
        excess = Float64(excess),
    )
end

"""
    compute_new_bpath(current_path, data, modified_costs, current_node,
        next_node, settings, ng_neighborhoods, cuts)

Extend `current_path`, at `current_node`, along arc `(current_node,
next_node)`. Returns `(true, new_label)`, or `(false, current_path)` if the
extension violates the ng-route memory, the capacity, a time window or the
battery capacity; the label is copied only when the extension is feasible.
"""
function compute_new_bpath(
    current_path::BPathLabel,
    data::EVRPData,
    modified_costs::Matrix{Float64},
    current_node::Int,
    next_node::Int,
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    # customer service
    if current_path.ng_fset[next_node]
        return (false, current_path)
    end

    # load feasibility
    if settings.use_load
        if current_path.load + data.d[next_node] > data.C
            return (false, current_path)
        end
    end

    # Time and charge, before copying the label
    tc = extend_bpath_time_charge(current_path, data, current_node, next_node)
    if !tc.feasible
        return (false, current_path)
    end

    # The extension is feasible: create the new label
    new_path = BPathLabel(
        cost = current_path.cost + modified_costs[current_node, next_node],
        nodes = push_copy(current_path.nodes, next_node),
        excesses = push_copy(current_path.excesses, tc.excess),
        slacks = push_copy(current_path.slacks, tc.slack),
        recharged = current_path.recharged + (next_node in data.N_charging ? 1 : 0),
        time_mincharge = tc.time_mincharge,
        time_maxcharge = tc.time_maxcharge,
        time_maxrecharge = tc.time_maxrecharge,
        load = current_path.load + (settings.use_load ? data.d[next_node] : 0),
        ng_fset = copy(current_path.ng_fset),
        cut_flabels = copy(current_path.cut_flabels),
    )
    update_ngroute_fset!(new_path, next_node, ng_neighborhoods)
    update_cut_labels!(new_path, next_node, cuts)

    return (true, new_path)
end

"""
    check_bpath_dominates(p1, p2, settings, cuts)

Whether `p1` dominates `p2` (both at the same node): no larger reduced cost
(cut-aware), load and ng-route memory, and no larger T^tMin, T^tMin + T^rtMax
and T^tMin + T^rtMax - T^tMax (Desaulniers et al. 2016, Section 4.1.2).
Cheaper tests come first.
"""
function check_bpath_dominates(
    p1::BPathLabel,
    p2::BPathLabel,
    settings::ProblemSettings,
    cuts::CutFamily,
)
    # Reduced cost comparison (depends on cuts)
    if !check_cost_dominates(p1, p2, cuts)
        return false
    end
    # Load
    if settings.use_load
        if p1.load > p2.load
            return false
        end
    end
    # Time and charge
    if p1.time_mincharge > p2.time_mincharge + TIME_CHARGE_TOL
        return false
    end
    if (
        p1.time_mincharge + p1.time_maxrecharge
        > p2.time_mincharge + p2.time_maxrecharge + TIME_CHARGE_TOL
    )
        return false
    end
    if (
        p1.time_mincharge + p1.time_maxrecharge - p1.time_maxcharge
        > p2.time_mincharge + p2.time_maxrecharge - p2.time_maxcharge + TIME_CHARGE_TOL
    )
        return false
    end
    # ng-route resources
    return check_bitvector_dominates(p1.ng_fset, p2.ng_fset)
end

"""
    BPathExtension

Extension of linear-charging path labels along graph arcs, for
`run_label_setting!`. Labels whose earliest time `time_mincharge` exceeds
`time_threshold` are kept but not extended (the midpoint of bidirectional
labeling; `Inf` for monodirectional labeling).
"""
struct BPathExtension{S <: ProblemSettings, C <: CutFamily} <: LabelExtension
    data::EVRPData
    graph::EVRPGraph
    modified_costs::Matrix{Float64}
    settings::S
    ng_neighborhoods::BitMatrix
    cuts::C
    time_threshold::Float64
end

function get_label_successors(
    ext::BPathExtension,
    node::Int,
    ::BPathLabel,
)
    return (
        j
        for j in outneighbors(ext.graph.G, node)
            if j != node
    )
end

function extend_label(
    ext::BPathExtension,
    p::BPathLabel,
    node::Int,
    next_node::Int,
)
    return compute_new_bpath(
        p,
        ext.data,
        ext.modified_costs,
        node, next_node,
        ext.settings, ext.ng_neighborhoods, ext.cuts,
    )
end

function check_label_dominates(
    ext::BPathExtension,
    p1::BPathLabel,
    p2::BPathLabel,
)
    return check_bpath_dominates(p1, p2, ext.settings, ext.cuts)
end

function check_keep_extending(
    ext::BPathExtension,
    node::Int,
    p::BPathLabel,
)
    return (
        !(node in ext.data.N_depots)
        && p.time_mincharge ≤ ext.time_threshold
    )
end

"""
    generate_bpath_labels_from_node(data, graph, modified_costs, starting_node,
        settings, ng_neighborhoods, cuts; ...)

Labeling from `starting_node`: the nondominated labels at each node, as
`(timed_out, labels)` with `labels[node]` sorted by reduced cost. Labels at
depots, and labels beyond `time_threshold`, are not extended.
"""
function generate_bpath_labels_from_node(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    starting_node::Int,
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    time_limit::Float64 = Inf,
    time_threshold::Float64 = Inf,
)
    start_time = time()

    path_labels = Dict(
        current_node => BPathLabel[]
        for current_node in data.N_nodes
    )
    unexplored_states = initialize_unexplored_states(
        pricing_exploration_method,
        BPATH_PRIORITY_KEY_TYPE, BPathLabel,
    )

    p = create_new_bpath_label(starting_node, data; n_cuts = count_cuts(cuts))
    push!(path_labels[starting_node], p)
    push_unexplored_label!(unexplored_states, p)
    ext = BPathExtension(
        data, graph,
        modified_costs,
        settings, ng_neighborhoods, cuts,
        time_threshold,
    )
    timed_out = run_label_setting!(
        path_labels, unexplored_states, ext;
        start_time = start_time, time_limit = time_limit,
    )
    return (timed_out, path_labels)
end

"""
    generate_all_bpath_labels(data, graph, modified_costs, settings,
        ng_neighborhoods, cuts; ...)

Monodirectional labeling from every start depot (`get_start_depots`): the
master fixes the routes from the other depots to 0. Returns `(timed_out,
time taken, labels)` with `labels[start_depot][end_depot]` the nondominated
labels of complete routes; the empty route at a depot has nodes
`[depot, depot]`.
"""
function generate_all_bpath_labels(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    time_limit::Float64 = Inf,
)
    start_time = time()

    all_path_labels = Dict{
        Int,
        Dict{
            Int,
            Vector{BPathLabel},
        },
    }()

    for starting_node in get_start_depots(data)
        (
            timed_out,
            all_path_labels[starting_node],
        ) = generate_bpath_labels_from_node(
            data, graph, modified_costs, starting_node,
            settings, ng_neighborhoods, cuts,
            ;
            pricing_exploration_method = pricing_exploration_method,
            time_limit = time_limit - (time() - start_time),
        )
        if timed_out
            return (true, time() - start_time, all_path_labels)
        end
    end

    # Keep only the labels at depots
    for starting_node in keys(all_path_labels)
        for end_node in setdiff(data.N_nodes, data.N_depots)
            pop!(all_path_labels[starting_node], end_node)
        end
    end

    # Empty depot-to-depot paths have two nodes
    for depot in keys(all_path_labels)
        for path in all_path_labels[depot][depot]
            if length(path.nodes) == 1
                path.nodes = [depot, depot]
                path.excesses = [0]
                path.slacks = [0]
            end
        end
    end

    return (false, time() - start_time, all_path_labels)
end

"""
    get_negative_bpath_labels(path_labels)

The labels of complete routes, `path_labels[start_depot][end_depot]`, with
negative reduced cost (below -1e-3 per arc), as `(reduced cost, label)`.
"""
function get_negative_bpath_labels(
    path_labels::Dict{
        Int,
        Dict{
            Int,
            Vector{BPathLabel},
        },
    },
)
    return Tuple{Float64, BPathLabel}[
        (path_label.cost, path_label)
        for depot_labels in values(path_labels)
        for bucket in values(depot_labels)
        for path_label in bucket
            if path_label.cost < -1e-3 * (length(path_label.nodes) - 1)
    ]
end

"""
    convert_bpath_label_to_path(path_label::BPathLabel, data, settings)

Converts a `BPathLabel` into a `Path`, with the schedule the label records:
start at time 0 with a full battery, and recharge at each station for the
slacks and excesses of the arcs up to the next station.
"""
function convert_bpath_label_to_path(
    path_label::BPathLabel,
    data::EVRPData,
    settings::ProblemSettings{LinearCharging},
)
    p = Path(
        subpaths = Subpath[],
        charging_arcs = ChargingArc[],
        served = zeros(Int, data.n_customers),
        load = 0,
        arcs = NTuple{2, Int}[],
    )
    states = State[]
    current_subpath = Subpath(
        n_customers = data.n_customers,
        starting_node = path_label.nodes[1],
        starting_time = 0,
        starting_charge = data.B,
    )
    i = path_label.nodes[1]
    for (j, e, s) in zip(path_label.nodes[2:end], path_label.excesses, path_label.slacks)
        current_subpath.current_node = j
        push!(current_subpath.arcs, (i, j))
        current_subpath.starting_time += (e + s)
        current_subpath.starting_charge += (e + s)
        current_subpath.current_time += (data.t[i,j] + e + s)
        current_subpath.current_charge += (- data.q[i,j] + e + s)
        if settings.use_load
            current_subpath.load += data.d[j]
        end
        if j in data.N_charging
            @assert (
                - TIME_CHARGE_TOL
                <= current_subpath.current_charge
                <= data.B + TIME_CHARGE_TOL
            )
            @assert (
                - TIME_CHARGE_TOL
                <= current_subpath.current_time
                <= data.T + TIME_CHARGE_TOL
            )
            push!(
                states,
                (
                    current_subpath.starting_node,
                    current_subpath.starting_time,
                    current_subpath.starting_charge,
                ),
                (
                    current_subpath.current_node,
                    current_subpath.current_time,
                    current_subpath.current_charge,
                ),
            )
            push!(p.subpaths, current_subpath)
            current_subpath = Subpath(
                n_customers = data.n_customers,
                starting_node = j,
                starting_time = current_subpath.current_time,
                starting_charge = current_subpath.current_charge,
            )
        elseif j in data.N_customers
            current_subpath.served[j] += 1
        end
        i = j
    end
    push!(
        states,
        (
            current_subpath.starting_node,
            current_subpath.starting_time,
            current_subpath.starting_charge,
        ),
        (
            current_subpath.current_node,
            current_subpath.current_time,
            current_subpath.current_charge,
        ),
    )
    push!(p.subpaths, current_subpath)
    for i in 1:(length(states)÷2)-1
        push!(
            p.charging_arcs,
            ChargingArc(
                states[2*i][1],
                states[2*i][2],
                states[2*i+1][2],
                states[2*i+1][2] - states[2*i][2],
                states[2*i][3],
                states[2*i+1][3],
                states[2*i+1][3] - states[2*i][3],
            )
        )
    end
    p.served = sum(s.served for s in p.subpaths)
    p.load = sum(s.load for s in p.subpaths)
    p.arcs = vcat([s.arcs for s in p.subpaths]...)
    return p
end

"""
    get_paths_from_negative_bpath_labels(data, settings, path_labels)

The `Path`s of the labels `path_labels`, given as `(reduced cost, label)`,
keyed by their start and end states.
"""
function get_paths_from_negative_bpath_labels(
    data::EVRPData,
    settings::ProblemSettings,
    path_labels::Vector{Tuple{Float64, BPathLabel}},
)
    generated_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
    for (c, path_label) in path_labels
        p = convert_bpath_label_to_path(path_label, data, settings)
        add_path_to_generated_paths!(generated_paths, c, p)
    end
    return generated_paths
end

"""
    solve_pricing_problem(::PathMonodirectional, data, graph, settings, modified_costs, λ; ...)

Monodirectional labeling of Desaulniers et al. (2016, Section 4.1.2) for
partial recharges with linear charging: forward labels from each start depot,
extended until they reach a depot. Returns the routes with negative reduced
cost among the nondominated labels at the end depots.
"""
function solve_pricing_problem(
    ::PathMonodirectional,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings{LinearCharging},
    modified_costs::Matrix{Float64},
    λ::Dict{NTuple{3, Int}, Float64},
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    ng_neighborhoods::BitMatrix,
    time_limit::Float64 = Inf,
)
    start_time = time()

    # The labels read time windows from data
    if !settings.use_time_windows
        data = relax_time_windows(data)
    end

    cuts = prepare_cuts(λ, data.n_nodes)

    (timed_out, path_labels_time, path_labels) = generate_all_bpath_labels(
        data, graph, modified_costs,
        settings, ng_neighborhoods, cuts,
        ;
        pricing_exploration_method = pricing_exploration_method,
        time_limit = time_limit - (time() - start_time),
    )
    path_labels_time = round(path_labels_time, digits = 3)
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{StatePair, Vector{Tuple{Float64, Path}}}(),
            0, # n_negative_path_labels
            0.0, # subpath_labels_time
            path_labels_time,
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end

    negative_path_labels = get_negative_bpath_labels(path_labels)
    generated_paths = get_paths_from_negative_bpath_labels(
        data, settings,
        negative_path_labels,
    )

    return PricingResult(
        false, # timed_out
        generated_paths,
        length(negative_path_labels),
        0.0, # subpath_labels_time
        path_labels_time,
        compute_min_reduced_costs(path_labels),
    )
end

"""
    check_bpath_merge_feasible(tc, b::BPathLabel, data, j)

Time and charge conditions (10d) and (10e) of Desaulniers et al. (2016) for
joining, at node `j`, a forward label extended to `j` (resources `tc`, from
`extend_bpath_time_charge`) with a label `b` of the reversed instance at `j`.
In original time, `b` has W^tMin = -`b.time_mincharge`, W^tMax =
-`b.time_maxcharge` and W^rtMax = `b.time_maxrecharge`; Z is the minimum
recharging time to add so that the battery suffices along the whole route.
"""
@inline function check_bpath_merge_feasible(
    tc::NamedTuple,
    b::BPathLabel,
    data::EVRPData,
    j::Int,
)
    W_tmin = -b.time_mincharge
    W_tmax = -b.time_maxcharge
    Z = max(0.0, tc.time_maxrecharge + b.time_maxrecharge - data.B)
    # (10d)
    if tc.time_mincharge + Z > W_tmin + TIME_CHARGE_TOL
        return false
    end
    # (10e)
    return (
        j in data.N_charging
        || Z ≤ (
            (tc.time_maxcharge - tc.time_mincharge)
            + (W_tmin - W_tmax)
            + TIME_CHARGE_TOL
        )
    )
end

"""
    merge_bpath_labels(data, graph, modified_costs, settings, cuts,
        fwd_labels, bwd_labels, time_threshold)

Join forward labels `fwd_labels[start_depot][i]` with labels of the reversed
instance `bwd_labels[end_depot][j]` along arcs `(i, j)` of `graph`, into
routes from a start depot to an end depot. A backward label at `j` includes
`j`, so joining along an arc counts every node once. A route is joined only
at the arc where its forward labels pass `time_threshold` (or at its last
arc), so each route is found once. Forward labels beyond the threshold were
not extended and take no part. The time and charge test is
`check_bpath_merge_feasible`.

Returns the minimum reduced cost of the routes from each start depot (at
most 0, the empty route), over all joined routes, and, for each forward
label, its cheapest joined route if that has negative reduced cost, as
`(reduced cost, nodes)`. Returning every joined route would give far more
columns than monodirectional labeling, whose labels at the end depot are
pruned by dominance.
"""
function merge_bpath_labels(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    settings::ProblemSettings,
    cuts::CutFamily,
    fwd_labels::Dict{Int, Dict{Int, Vector{BPathLabel}}},
    bwd_labels::Dict{Int, Dict{Int, Vector{BPathLabel}}},
    time_threshold::Float64,
)
    min_reduced_cost = Dict{Int, Float64}(o => 0.0 for o in keys(fwd_labels))
    routes = Tuple{Float64, Vector{Int}}[]
    for (o, fwd) in pairs(fwd_labels)
        for i in data.N_nodes
            # labels at a depot other than o are complete routes
            if (
                i in data.N_depots
                && i != o
            )
                continue
            end
            fwd_i = fwd[i]
            if isempty(fwd_i)
                continue
            end
            successors = [j for j in outneighbors(graph.G, i) if j != i]
            # lower bound on c_ij + b.cost over the arcs out of i: buckets are
            # sorted by cost, and cuts only add to the cost
            min_completion_cost = minimum(
                (
                    modified_costs[i, j] + first(bwd[j]).cost
                    for j in successors
                    for (d, bwd) in pairs(bwd_labels)
                        if (
                            !(
                                j in data.N_depots
                                && j != d
                            )
                            && !isempty(bwd[j])
                        )
                );
                init = Inf,
            )
            for p in fwd_i
                if p.cost + min_completion_cost ≥ 0
                    break
                end
                # at o, only the initial label; the others are complete routes
                if (
                    i == o
                    && length(p.nodes) > 1
                )
                    continue
                end
                if p.time_mincharge > time_threshold
                    continue
                end
                best_cost = 0.0
                best_b = nothing
                for j in successors
                    tc = extend_bpath_time_charge(p, data, i, j)
                    if !tc.feasible
                        continue
                    end
                    if (
                        tc.time_mincharge ≤ time_threshold
                        && !(j in data.N_depots)
                    )
                        continue
                    end
                    c_ij = modified_costs[i, j]
                    for (d, bwd) in pairs(bwd_labels)
                        if (
                            j in data.N_depots
                            && j != d
                        )
                            continue
                        end
                        for b in bwd[j]
                            cost = p.cost + c_ij + b.cost
                            if cost ≥ 0
                                break
                            end
                            # at d, only the initial label
                            if (
                                j == d
                                && length(b.nodes) > 1
                            )
                                continue
                            end
                            if (
                                settings.use_load
                                && p.load + b.load > data.C
                            )
                                continue
                            end
                            if check_bitvectors_intersect(p.ng_fset, b.ng_fset)
                                continue
                            end
                            cost += compute_concat_cut_cost(p, b, cuts)
                            if cost ≥ best_cost
                                continue
                            end
                            if !check_bpath_merge_feasible(tc, b, data, j)
                                continue
                            end
                            best_cost = cost
                            best_b = b
                        end
                    end
                end
                if !isnothing(best_b)
                    min_reduced_cost[o] = min(min_reduced_cost[o], best_cost)
                    n_arcs = length(p.nodes) + length(best_b.nodes) - 1
                    if best_cost < -1e-3 * n_arcs
                        push!(routes, (best_cost, vcat(p.nodes, reverse(best_b.nodes))))
                    end
                end
            end
        end
    end
    return (min_reduced_cost, routes)
end

"""
    replay_bpath(nodes, data, modified_costs, settings, ng_neighborhoods, cuts)

The forward label of the route `nodes`, built arc by arc with
`compute_new_bpath`. Errors if the route is infeasible.
"""
function replay_bpath(
    nodes::Vector{Int},
    data::EVRPData,
    modified_costs::Matrix{Float64},
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    p = create_new_bpath_label(nodes[1], data; n_cuts = count_cuts(cuts))
    for k in 2:length(nodes)
        (feasible, p) = compute_new_bpath(
            p, data, modified_costs, nodes[k-1], nodes[k],
            settings, ng_neighborhoods, cuts,
        )
        if !feasible
            error("Route $nodes is infeasible at arc ($(nodes[k-1]), $(nodes[k])).")
        end
    end
    return p
end

"""
    solve_pricing_problem(::PathBidirectional, data, graph, settings, modified_costs, λ; ...)

Bidirectional labeling of Desaulniers et al. (2016, Section 4.1.2) for
partial recharges with linear charging. Forward labels from each start depot
(`get_start_depots`) are extended while their earliest time is at most the
midpoint T/2; backward labels are forward labels of the reversed instance
(`reverse_data`, `reverse_graph`, transposed modified costs) from every
depot, as `v_end` only bounds the routes ending at a depot from below, and
are extended while their earliest reversed time is at most -T/2. They are
joined by `merge_bpath_labels`, and each route with negative reduced cost is
rebuilt forward by `replay_bpath`, which checks its feasibility and reduced
cost.
"""
function solve_pricing_problem(
    ::PathBidirectional,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings{LinearCharging},
    modified_costs::Matrix{Float64},
    λ::Dict{NTuple{3, Int}, Float64},
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    ng_neighborhoods::BitMatrix,
    time_limit::Float64 = Inf,
)
    start_time = time()

    # The labels read time windows from data
    if !settings.use_time_windows
        data = relax_time_windows(data)
    end

    cuts = prepare_cuts(λ, data.n_nodes)

    # Midpoint of the planning horizon (depots have time windows [0, T])
    midpoint = data.T / 2
    reversed_data = reverse_data(data)
    reversed_graph = reverse_graph(graph, reversed_data)
    reversed_costs = permutedims(modified_costs)

    fwd_labels = Dict{Int, Dict{Int, Vector{BPathLabel}}}()
    bwd_labels = Dict{Int, Dict{Int, Vector{BPathLabel}}}()
    timed_out = false
    for depot in get_start_depots(data)
        (timed_out, fwd_labels[depot]) = generate_bpath_labels_from_node(
            data, graph, modified_costs, depot,
            settings, ng_neighborhoods, cuts,
            ;
            pricing_exploration_method = pricing_exploration_method,
            time_limit = time_limit - (time() - start_time),
            time_threshold = midpoint,
        )
        if timed_out
            break
        end
    end
    if !timed_out
        for depot in data.N_depots
            (timed_out, bwd_labels[depot]) = generate_bpath_labels_from_node(
                reversed_data, reversed_graph, reversed_costs, depot,
                settings, ng_neighborhoods, cuts,
                ;
                pricing_exploration_method = pricing_exploration_method,
                time_limit = time_limit - (time() - start_time),
                time_threshold = -midpoint,
            )
            if timed_out
                break
            end
        end
    end
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{StatePair, Vector{Tuple{Float64, Path}}}(),
            0, # n_negative_path_labels
            0.0, # subpath_labels_time
            round(time() - start_time, digits = 3),
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end

    (min_reduced_cost, routes) = merge_bpath_labels(
        data, graph, modified_costs, settings, cuts,
        fwd_labels, bwd_labels, midpoint,
    )
    path_labels_time = round(time() - start_time, digits = 3)

    negative_path_labels = Tuple{Float64, BPathLabel}[]
    for (cost, nodes) in routes
        p = replay_bpath(nodes, data, modified_costs, settings, ng_neighborhoods, cuts)
        # Duals can reach the artificial cost (1e10), and then arc costs that
        # cancel leave rounding errors in the two sums well above 1e-6.
        arc_cost_scale = sum(
            abs(modified_costs[nodes[k], nodes[k+1]])
            for k in 1:length(nodes)-1
        )
        if !isapprox(p.cost, cost; rtol = 1e-9, atol = 1e-6 + 1e-12 * arc_cost_scale)
            error("Route $nodes: reduced cost $(p.cost) when rebuilt, $cost when joined.")
        end
        push!(negative_path_labels, (p.cost, p))
    end
    generated_paths = get_paths_from_negative_bpath_labels(
        data, settings,
        negative_path_labels,
    )

    return PricingResult(
        false, # timed_out
        generated_paths,
        length(negative_path_labels),
        0.0, # subpath_labels_time
        path_labels_time,
        min_reduced_cost,
    )
end
