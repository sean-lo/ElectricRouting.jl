using Graphs

"""
Path-based labeling for nonlinear charging, after Nafstad, Desaulniers &
Stålhane (2025): the benchmark for methods `"monodirectional"` and
`"bidirectional"` when the charging function is a concave piecewise-linear `g`
(`ProblemSettings{<:PiecewiseLinearIncreasingConcaveFunction}`). With
`LinearCharging` these methods follow Desaulniers et al. (2016), in
`desaulniers_benchmark.jl`.

A label carries `f`, the earliest departure time from its last node as a
function of the state of charge y (a nondecreasing `PiecewiseLinearFunction`
on [0, y_max]), and extends it with the forward recursion (5)-(9) of the
paper: `shift_along_arc`, `clamp_time_window_forward` and
`compute_charging_envelope_forward`, as `check_path_feasibility` does.
Recharging is decided when the label is converted:
`convert_npath_label_to_path` rebuilds a schedule from the route. Dominance
is condition (25) (`check_PWL_dominates`) together with cost, load and
ng-route resources. Charge is measured in linear-charging-time units, as
everywhere in the code.
"""

"""
    NPathLabel

Path label of Nafstad et al. (2025) for nonlinear charging, from the start
node through `nodes`:
- `cost`: reduced cost, including the cut duals;
- `f`: earliest departure time from the last node as a function of the state
  of charge y on [0, y_max] (after charging, at a station), nondecreasing;
  `f(0)` is the earliest departure time and `y_max` the largest charge the
  vehicle can leave with;
- `load`, `ng_fset` (ng-route memory), `cut_flabels` (SR3 cut states);
- `dominated`: whether a dominating label removed it from its node's labels.
"""
Base.@kwdef mutable struct NPathLabel <: Label
    cost::Float64
    nodes::Vector{Int}
    f::PiecewiseLinearFunction
    load::Int
    ng_fset::BitVector
    cut_flabels::BitVector
    dominated::Bool = false
end

# Priority of a label in best-first labeling: smallest first
get_label_priority_key(p::NPathLabel) = (
    # Necessary for sorting purposes
    p.cost,
    # Helpful for sorting purposes: earliest departure, largest state of charge
    p.f.ys[1],
    - p.f.xs[end],
    p.load,
    # Breaks the remaining ties deterministically
    p.nodes,
)

const NPATH_PRIORITY_KEY_TYPE = Tuple{
    Float64,
    Float64,
    Float64,
    Int,
    Vector{Int},
}

"""
    create_new_npath_label(starting_node, data; n_cuts = 0)

The label of the empty path at `starting_node`: zero cost and load, departure
at α[starting_node] with any state of charge up to a full battery.
"""
function create_new_npath_label(
    starting_node::Int,
    data::EVRPData,
    ;
    n_cuts::Int = 0,
)
    ng_fset = falses(data.n_nodes)
    ng_fset[starting_node] = true
    α = Float64(data.α[starting_node])
    return NPathLabel(
        cost = 0.0,
        nodes = [starting_node],
        f = PiecewiseLinearFunction([0.0, data.B], [α, α]),
        load = 0,
        ng_fset = ng_fset,
        cut_flabels = falses(n_cuts),
    )
end

"""
    extend_npath_time_charge(f, data, G, current_node, next_node)

Earliest departure function at `next_node` after traveling along
`(current_node, next_node)` from a node with earliest departure function `f`:
travel, arrival in the time window of `next_node`, and charging if it is a
station (`G` is the time needed to charge from empty). Returns `nothing` if
no state of charge allows it.
"""
function extend_npath_time_charge(
    f::PiecewiseLinearFunction,
    data::EVRPData,
    G::PiecewiseLinearFunction,
    current_node::Int,
    next_node::Int,
)
    f = shift_along_arc(
        f,
        data.q[current_node, next_node], data.t[current_node, next_node],
    )
    if isnothing(f)
        return nothing
    end
    (α, β) = (data.α[next_node], data.β[next_node])
    f = clamp_time_window_forward(f, α, β)
    if isnothing(f)
        return nothing
    end
    if next_node in data.N_charging
        f = clamp_time_window_forward(
            compute_charging_envelope_forward(f, G, data.B),
            α, β,
        )
    end
    return f
end

"""
    compute_new_npath(current_path, data, modified_costs, G, current_node,
        next_node, settings, ng_neighborhoods, cuts)

Extend `current_path`, at `current_node`, along arc `(current_node,
next_node)`. Returns `(true, new_label)`, or `(false, current_path)` if the
extension violates the ng-route memory, the capacity, a time window or the
battery capacity; the label is copied only when the extension is feasible.
"""
function compute_new_npath(
    current_path::NPathLabel,
    data::EVRPData,
    modified_costs::Matrix{Float64},
    G::PiecewiseLinearFunction,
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
    f = extend_npath_time_charge(current_path.f, data, G, current_node, next_node)
    if isnothing(f)
        return (false, current_path)
    end

    # The extension is feasible: create the new label
    new_path = NPathLabel(
        cost = current_path.cost + modified_costs[current_node, next_node],
        nodes = push_copy(current_path.nodes, next_node),
        f = f,
        load = current_path.load + (settings.use_load ? data.d[next_node] : 0),
        ng_fset = copy(current_path.ng_fset),
        cut_flabels = copy(current_path.cut_flabels),
    )
    update_ngroute_fset!(new_path, next_node, ng_neighborhoods)
    update_cut_labels!(new_path, next_node, cuts)

    return (true, new_path)
end

"""
    check_npath_dominates(p1, p2, settings, cuts)

Whether `p1` dominates `p2` (both at the same node): no larger reduced cost
(cut-aware), load and ng-route memory, and f₁ ≤ f₂ wherever f₂ is defined
(condition (25) of Nafstad et al. 2025, `check_PWL_dominates`). Cheaper tests come
first.
"""
function check_npath_dominates(
    p1::NPathLabel,
    p2::NPathLabel,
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
    # ng-route resources
    if !check_bitvector_dominates(p1.ng_fset, p2.ng_fset)
        return false
    end
    # Time and charge
    return check_PWL_dominates(p1.f, p2.f)
end

"""
    NPathExtension

Extension of nonlinear-charging path labels along graph arcs, for
`run_label_setting!`. `G` is the time needed to charge from empty to each state of
charge. Labels whose earliest time `f(0)` exceeds `time_threshold` are kept
but not extended (the midpoint of bidirectional labeling; `Inf` for
monodirectional labeling).
"""
struct NPathExtension{S <: ProblemSettings, C <: CutFamily} <: LabelExtension
    data::EVRPData
    graph::EVRPGraph
    modified_costs::Matrix{Float64}
    settings::S
    ng_neighborhoods::BitMatrix
    cuts::C
    G::PiecewiseLinearFunction
    time_threshold::Float64
end

function get_label_successors(
    ext::NPathExtension,
    node::Int,
    ::NPathLabel,
)
    return (
        j
        for j in outneighbors(ext.graph.G, node)
            if j != node
    )
end

function extend_label(
    ext::NPathExtension,
    p::NPathLabel,
    node::Int,
    next_node::Int,
)
    return compute_new_npath(
        p,
        ext.data,
        ext.modified_costs, ext.G,
        node, next_node,
        ext.settings, ext.ng_neighborhoods, ext.cuts,
    )
end

function check_label_dominates(
    ext::NPathExtension,
    p1::NPathLabel,
    p2::NPathLabel,
)
    return check_npath_dominates(p1, p2, ext.settings, ext.cuts)
end

function check_keep_extending(
    ext::NPathExtension,
    node::Int,
    p::NPathLabel,
)
    return (
        !(node in ext.data.N_depots)
        && p.f.ys[1] ≤ ext.time_threshold
    )
end

"""
    generate_npath_labels_from_node(data, graph, modified_costs, G, starting_node,
        settings, ng_neighborhoods, cuts; ...)

Labeling from `starting_node`: the nondominated labels at each node, as
`(timed_out, labels)` with `labels[node]` sorted by reduced cost. Labels at
depots, and labels beyond `time_threshold`, are not extended.
"""
function generate_npath_labels_from_node(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    G::PiecewiseLinearFunction,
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
        current_node => NPathLabel[]
        for current_node in data.N_nodes
    )
    unexplored_states = initialize_unexplored_states(
        pricing_exploration_method,
        NPATH_PRIORITY_KEY_TYPE, NPathLabel,
    )

    p = create_new_npath_label(starting_node, data; n_cuts = count_cuts(cuts))
    push!(path_labels[starting_node], p)
    push_unexplored_label!(unexplored_states, p)
    ext = NPathExtension(
        data, graph,
        modified_costs,
        settings, ng_neighborhoods, cuts,
        G, time_threshold,
    )
    timed_out = run_label_setting!(
        path_labels, unexplored_states, ext;
        start_time = start_time, time_limit = time_limit,
    )
    return (timed_out, path_labels)
end

"""
    generate_all_npath_labels(data, graph, modified_costs, G, settings,
        ng_neighborhoods, cuts; ...)

Monodirectional labeling from every start depot (`get_start_depots`): the
master fixes the routes from the other depots to 0. Returns `(timed_out,
time taken, labels)` with `labels[start_depot][end_depot]` the nondominated
labels of complete routes; the empty route at a depot has nodes
`[depot, depot]`.
"""
function generate_all_npath_labels(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    G::PiecewiseLinearFunction,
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
            Vector{NPathLabel},
        },
    }()

    for starting_node in get_start_depots(data)
        (
            timed_out,
            all_path_labels[starting_node],
        ) = generate_npath_labels_from_node(
            data, graph, modified_costs, G, starting_node,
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
            end
        end
    end

    return (false, time() - start_time, all_path_labels)
end

"""
    get_negative_npath_labels(path_labels)

The labels of complete routes, `path_labels[start_depot][end_depot]`, with
negative reduced cost (below -1e-3 per arc), as `(reduced cost, label)`.
"""
function get_negative_npath_labels(
    path_labels::Dict{
        Int,
        Dict{
            Int,
            Vector{NPathLabel},
        },
    },
)
    return Tuple{Float64, NPathLabel}[
        (path_label.cost, path_label)
        for depot_labels in values(path_labels)
        for bucket in values(depot_labels)
        for path_label in bucket
            if path_label.cost < -1e-3 * (length(path_label.nodes) - 1)
    ]
end

"""
    compute_npath_charging_targets(nodes, data, G)

A feasible charging schedule for the route `nodes`, as the state of charge
to leave each station with (`NaN` at other positions). Replays the forward
recursion, keeping the earliest departure function at each position and, at
stations, the arrival function before charging. Then, backward from the end
depot reached with an empty battery, it picks at each station the arrival
charge minimizing (arrival time - G(arrival charge)), which leaves the station
with the required charge at its earliest departure time. Charging to these
targets, and not at all at a station reached with more, starting from a full
battery at time α of the start depot, then meets every time window (see
`convert_npath_label_to_path`).
"""
function compute_npath_charging_targets(
    nodes::Vector{Int},
    data::EVRPData,
    G::PiecewiseLinearFunction,
)
    m = length(nodes)
    arrivals = Vector{PiecewiseLinearFunction}(undef, m)
    α = Float64(data.α[nodes[1]])
    f = PiecewiseLinearFunction([0.0, data.B], [α, α])
    for k in 2:m
        i, j = nodes[k-1], nodes[k]
        f = shift_along_arc(f, data.q[i, j], data.t[i, j])
        if isnothing(f)
            error("Route $nodes runs out of charge at position $k.")
        end
        f = clamp_time_window_forward(f, data.α[j], data.β[j])
        if isnothing(f)
            error("Route $nodes misses the time window at position $k.")
        end
        arrivals[k] = f
        if j in data.N_charging
            f = clamp_time_window_forward(
                compute_charging_envelope_forward(f, G, data.B),
                data.α[j], data.β[j],
            )
        end
    end

    targets = fill(NaN, m)
    y = 0.0 # arrival charge at the end depot
    for k in m:-1:2
        j = nodes[k]
        if j in data.N_charging
            targets[k] = y
            # the arrival charge y0 ≤ y minimizing a(y0) - G(y0)
            a = arrivals[k]
            hi = min(y, a.xs[end])
            best_y0 = hi
            best = a(hi) - G(hi)
            for x in Iterators.flatten((a.xs, G.xs))
                if 0 ≤ x < hi
                    v = a(x) - G(x)
                    if v < best - 1e-9
                        (best, best_y0) = (v, x)
                    end
                end
            end
            y = best_y0
        end
        y += data.q[nodes[k-1], j]
    end
    return targets
end

"""
    convert_npath_label_to_path(path_label::NPathLabel, data, settings)

Converts an `NPathLabel` into a `Path`, with the charging schedule of
`compute_npath_charging_targets`: start at the start depot at time α with a full
battery, wait for time windows, and at each station charge up to the target
if below it. By induction along the route, this schedule is never later and
never has less charge than the one the targets come from, so it is feasible.
"""
function convert_npath_label_to_path(
    path_label::NPathLabel,
    data::EVRPData,
    settings::ProblemSettings{<:PiecewiseLinearIncreasingConcaveFunction},
)
    nodes = path_label.nodes
    G = PiecewiseLinearFunction(invert(settings.charging_function), data.B)
    targets = compute_npath_charging_targets(nodes, data, G)

    p = Path(
        subpaths = Subpath[],
        charging_arcs = ChargingArc[],
        served = zeros(Int, data.n_customers),
        load = 0,
        arcs = NTuple{2, Int}[],
    )
    current_time = Float64(data.α[nodes[1]])
    current_charge = Float64(data.B)
    current_subpath = Subpath(
        n_customers = data.n_customers,
        starting_node = nodes[1],
        starting_time = current_time,
        starting_charge = current_charge,
        current_time = current_time,
        current_charge = current_charge,
    )
    for k in 2:length(nodes)
        i, j = nodes[k-1], nodes[k]
        current_time = max(Float64(data.α[j]), current_time + data.t[i, j])
        current_charge -= data.q[i, j]
        @assert current_time ≤ data.β[j] + TIME_CHARGE_TOL
        @assert current_charge ≥ - TIME_CHARGE_TOL
        current_subpath.current_node = j
        current_subpath.current_time = current_time
        current_subpath.current_charge = current_charge
        push!(current_subpath.arcs, (i, j))
        if settings.use_load
            current_subpath.load += data.d[j]
        end
        if j in data.N_customers
            current_subpath.served[j] += 1
        end
        if j in data.N_charging
            push!(p.subpaths, current_subpath)
            charge_end = max(current_charge, targets[k])
            time_diff = compute_charging_duration(
                settings.charging_function, current_charge, charge_end,
            )
            push!(
                p.charging_arcs,
                ChargingArc(
                    node = j,
                    time_start = current_time,
                    time_end = current_time + time_diff,
                    time_diff = time_diff,
                    charge_start = current_charge,
                    charge_end = charge_end,
                    charge_diff = charge_end - current_charge,
                ),
            )
            current_time += time_diff
            current_charge = charge_end
            @assert current_time ≤ data.β[j] + TIME_CHARGE_TOL
            current_subpath = Subpath(
                n_customers = data.n_customers,
                starting_node = j,
                starting_time = current_time,
                starting_charge = current_charge,
                current_time = current_time,
                current_charge = current_charge,
            )
        end
    end
    push!(p.subpaths, current_subpath)
    p.served = sum(s.served for s in p.subpaths)
    p.load = sum(s.load for s in p.subpaths)
    p.arcs = vcat([s.arcs for s in p.subpaths]...)
    return p
end

"""
    get_paths_from_negative_npath_labels(data, settings, path_labels)

The `Path`s of the labels `path_labels`, given as `(reduced cost, label)`,
keyed by their start and end states.
"""
function get_paths_from_negative_npath_labels(
    data::EVRPData,
    settings::ProblemSettings,
    path_labels::Vector{Tuple{Float64, NPathLabel}},
)
    generated_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
    for (c, path_label) in path_labels
        p = convert_npath_label_to_path(path_label, data, settings)
        add_path_to_generated_paths!(generated_paths, c, p)
    end
    return generated_paths
end

"""
    solve_pricing_problem(::Monodirectional, data, graph, settings, modified_costs, λ; ...)

Monodirectional labeling of Nafstad et al. (2025) for nonlinear charging:
forward labels from each start depot, extended until they reach a depot.
Returns the routes with negative reduced cost among the nondominated labels
at the end depots.
"""
function solve_pricing_problem(
    ::Monodirectional,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings{<:PiecewiseLinearIncreasingConcaveFunction},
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
    G = PiecewiseLinearFunction(invert(settings.charging_function), data.B)

    (timed_out, path_labels_time, path_labels) = generate_all_npath_labels(
        data, graph, modified_costs, G,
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

    negative_path_labels = get_negative_npath_labels(path_labels)
    generated_paths = get_paths_from_negative_npath_labels(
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
    compute_npath_earliest_arrival(f, data, i, j)

Earliest time at `j` (with any state of charge) after leaving `i` with
earliest departure function `f`: f(0) of the label extended along `(i, j)`,
since charging at `j` does not change the earliest time. `Inf` if the arc is
infeasible.
"""
@inline function compute_npath_earliest_arrival(
    f::PiecewiseLinearFunction,
    data::EVRPData,
    i::Int,
    j::Int,
)
    q = data.q[i, j]
    if f.xs[end] < q - TIME_CHARGE_TOL
        return Inf
    end
    arrival = max(Float64(data.α[j]), f(q) + data.t[i, j])
    return arrival > data.β[j] + TIME_CHARGE_TOL ? Inf : arrival
end

"""
    merge_npath_labels(data, graph, modified_costs, settings, cuts,
        fwd_labels, bwd_labels, time_threshold)

Join forward labels `fwd_labels[start_depot][i]` with labels of the reversed
instance (under the reflected charging-time function) `bwd_labels[end_depot][j]`
along arcs `(i, j)` of `graph`, into routes from a start depot to an end
depot. A backward label at `j` includes `j`, so joining along an arc counts
every node once. A route is joined only at the arc where its forward labels
pass `time_threshold` (or at its last arc), so each route is found once.
Forward labels beyond the threshold were not extended and take no part. The
time and charge test is `compute_min_join_time`: some arrival charge at `j` must fit
both halves.

Returns the minimum reduced cost of the routes from each start depot (at
most 0, the empty route), over all joined routes, and, for each forward
label, its cheapest joined route if that has negative reduced cost, as
`(reduced cost, nodes)`. Returning every joined route would give far more
columns than monodirectional labeling, whose labels at the end depot are
pruned by dominance.
"""
function merge_npath_labels(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    settings::ProblemSettings,
    cuts::CutFamily,
    fwd_labels::Dict{Int, Dict{Int, Vector{NPathLabel}}},
    bwd_labels::Dict{Int, Dict{Int, Vector{NPathLabel}}},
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
                if p.f.ys[1] > time_threshold
                    continue
                end
                best_cost = 0.0
                best_b = nothing
                for j in successors
                    arrival = compute_npath_earliest_arrival(p.f, data, i, j)
                    if arrival == Inf
                        continue
                    end
                    if (
                        arrival ≤ time_threshold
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
                            min_join_time = compute_min_join_time(
                                p.f, b.f,
                                data.q[i, j], data.t[i, j],
                                data.B,
                            )
                            if min_join_time > TIME_CHARGE_TOL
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
    replay_npath(nodes, data, modified_costs, G, settings, ng_neighborhoods, cuts)

The forward label of the route `nodes`, built arc by arc with
`compute_new_npath`. Errors if the route is infeasible.
"""
function replay_npath(
    nodes::Vector{Int},
    data::EVRPData,
    modified_costs::Matrix{Float64},
    G::PiecewiseLinearFunction,
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    p = create_new_npath_label(nodes[1], data; n_cuts = count_cuts(cuts))
    for k in 2:length(nodes)
        (feasible, p) = compute_new_npath(
            p, data, modified_costs, G, nodes[k-1], nodes[k],
            settings, ng_neighborhoods, cuts,
        )
        if !feasible
            error("Route $nodes is infeasible at arc ($(nodes[k-1]), $(nodes[k])).")
        end
    end
    return p
end

"""
    solve_pricing_problem(::Bidirectional, data, graph, settings, modified_costs, λ; ...)

Bidirectional labeling for nonlinear charging, as Nafstad et al. (2025) but
with backward labels computed as forward labels of the reversed instance
(`reverse_data`, `reverse_graph`, transposed modified costs) under the
reflected charging-time function (`reflect_charging_time`). Forward labels
from each start depot (`get_start_depots`) are extended while their earliest
time f(0) is at most the midpoint T/2, reversed labels from every depot (as
`v_end` only bounds the routes ending at a depot from below) while their
earliest reversed time is at most -T/2. They are joined by
`merge_npath_labels`, and each route with negative reduced cost is rebuilt
forward by `replay_npath`, which checks its feasibility and reduced cost.
"""
function solve_pricing_problem(
    ::Bidirectional,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings{<:PiecewiseLinearIncreasingConcaveFunction},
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
    G = PiecewiseLinearFunction(invert(settings.charging_function), data.B)

    # Midpoint of the planning horizon (depots have time windows [0, T])
    midpoint = data.T / 2
    reversed_data = reverse_data(data)
    reversed_graph = reverse_graph(graph, reversed_data)
    reversed_costs = permutedims(modified_costs)
    reversed_G = reflect_charging_time(G, data.B)

    fwd_labels = Dict{Int, Dict{Int, Vector{NPathLabel}}}()
    bwd_labels = Dict{Int, Dict{Int, Vector{NPathLabel}}}()
    timed_out = false
    for depot in get_start_depots(data)
        (timed_out, fwd_labels[depot]) = generate_npath_labels_from_node(
            data, graph, modified_costs, G, depot,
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
            (timed_out, bwd_labels[depot]) = generate_npath_labels_from_node(
                reversed_data, reversed_graph, reversed_costs, reversed_G, depot,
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

    (min_reduced_cost, routes) = merge_npath_labels(
        data, graph, modified_costs, settings, cuts,
        fwd_labels, bwd_labels, midpoint,
    )
    path_labels_time = round(time() - start_time, digits = 3)

    negative_path_labels = Tuple{Float64, NPathLabel}[]
    for (cost, nodes) in routes
        p = replay_npath(nodes, data, modified_costs, G, settings, ng_neighborhoods, cuts)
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
    generated_paths = get_paths_from_negative_npath_labels(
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
