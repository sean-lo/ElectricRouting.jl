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
paper: `shift`, `clamp_time_window_forward` and `charge_envelope_forward`, as
`check_path_feasibility` does. Dominance is condition (25) (`pwl_dominates`)
together with cost, load and ng-route resources.
"""

Base.@kwdef mutable struct NPathLabel <: Label
    cost::Float64
    nodes::Vector{Int}
    f::PiecewiseLinearFunction
    load::Int
    ng_fset::BitVector
    cut_flabels::BitVector
end

# `f` is never mutated: extensions build a new function
Base.copy(p::NPathLabel) = NPathLabel(
    p.cost,
    copy(p.nodes),
    p.f,
    p.load,
    copy(p.ng_fset),
    copy(p.cut_flabels),
)

# Note: get_vkey() is a key, not for comparison
get_vkey(p::NPathLabel) = (
    # Necessary for sorting purposes
    p.cost,
    # Helpful for sorting purposes: earliest departure, largest state of charge
    p.f.ys[1],
    - p.f.xs[end],
    p.load,
    # Necessary to uniquely determine a path
    p.nodes,
)

const NPATH_VKEY_TYPE = Tuple{
    Float64,
    Float64,
    Float64,
    Int,
    Vector{Int},
}

function create_new_npath_label(
    starting_node::Int,
    data::EVRPData,
    ;
    n_cuts::Int = 0,
)
    ng_fset = falses(data.n_nodes)
    ng_fset[starting_node] = true
    # Leave at α with any state of charge up to B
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
    f = shift(f, data.q[current_node, next_node], data.t[current_node, next_node])
    isnothing(f) && return nothing
    (α, β) = (data.α[next_node], data.β[next_node])
    f = clamp_time_window_forward(f, α, β)
    isnothing(f) && return nothing
    if next_node in data.N_charging
        f = clamp_time_window_forward(charge_envelope_forward(f, G, data.B), α, β)
    end
    return f
end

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
    new_path = copy(current_path)
    push!(new_path.nodes, next_node)
    new_path.f = f
    new_path.cost += modified_costs[current_node, next_node]
    if settings.use_load
        new_path.load += data.d[next_node]
    end
    ngroute_update_fset!(new_path, next_node, ng_neighborhoods)
    update_cut_labels!(new_path, next_node, cuts)

    return (true, new_path)
end

function npath_dominates(
    p1::NPathLabel,
    p2::NPathLabel,
    settings::ProblemSettings,
    cuts::CutFamily,
)
    # Reduced cost comparison (depends on cuts)
    if !cost_dominates(p1, p2, cuts)
        return false
    end
    # Load
    if settings.use_load
        if p1.load > p2.load
            return false
        end
    end
    # ng-route resources
    if !bitvector_dominates(p1.ng_fset, p2.ng_fset)
        return false
    end
    # Time and charge: condition (25)
    return pwl_dominates(p1.f, p2.f)
end

"""
    NPathExtension

Extension of nonlinear-charging path labels along graph arcs, for
`label_setting!`. `G` is the time needed to charge from empty to each state of
charge. Labels whose earliest departure `f(0)` exceeds `time_threshold` are
kept but not extended (`Inf` for monodirectional labeling).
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

label_successors(ext::NPathExtension, node::Int, ::NPathLabel) = setdiff(outneighbors(ext.graph.G, node), node)

extend_label(ext::NPathExtension, p::NPathLabel, node::Int, next_node::Int) = compute_new_npath(
    p, ext.data, ext.modified_costs, ext.G, node, next_node,
    ext.settings, ext.ng_neighborhoods, ext.cuts,
)

label_dominates(ext::NPathExtension, p1::NPathLabel, p2::NPathLabel) = npath_dominates(p1, p2, ext.settings, ext.cuts)

keep_extending(ext::NPathExtension, node::Int, p::NPathLabel) = (
    !(node in ext.data.N_depots)
    && p.f.ys[1] ≤ ext.time_threshold
)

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
        current_node => SortedDict{
            NPATH_VKEY_TYPE,
            NPathLabel,
            Base.Order.ForwardOrdering,
        }(Base.Order.ForwardOrdering())
        for current_node in data.N_nodes
    )
    unexplored_states = new_unexplored_states(pricing_exploration_method, NPATH_VKEY_TYPE)

    p = create_new_npath_label(starting_node, data; n_cuts = num_cuts(cuts))
    vkey = get_vkey(p)
    path_labels[starting_node][vkey] = p
    add_state_to_unexplored_states!(unexplored_states, vkey)
    ext = NPathExtension(data, graph, modified_costs, settings, ng_neighborhoods, cuts, G, time_threshold)
    timed_out = label_setting!(
        path_labels, unexplored_states, ext;
        start_time = start_time, time_limit = time_limit,
    )
    return (timed_out, path_labels)
end

function generate_npath_labels_all(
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
            SortedDict{
                NPATH_VKEY_TYPE,
                NPathLabel,
                Base.Order.ForwardOrdering,
            }
        }
    }()

    for starting_node in data.N_depots
        (timed_out, all_path_labels[starting_node]) = generate_npath_labels_from_node(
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
    for starting_node in data.N_depots
        for end_node in setdiff(data.N_nodes, data.N_depots)
            pop!(all_path_labels[starting_node], end_node)
        end
    end

    # Empty depot-to-depot paths have two nodes
    for depot in data.N_depots
        for path in values(all_path_labels[depot][depot])
            if length(path.nodes) == 1
                path.nodes = [depot, depot]
            end
        end
    end

    return (false, time() - start_time, all_path_labels)
end

"""
    npath_charging_targets(nodes, data, G)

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
function npath_charging_targets(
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
        f = shift(f, data.q[i, j], data.t[i, j])
        isnothing(f) && error("Route $nodes runs out of charge at position $k.")
        f = clamp_time_window_forward(f, data.α[j], data.β[j])
        isnothing(f) && error("Route $nodes misses the time window at position $k.")
        arrivals[k] = f
        if j in data.N_charging
            f = clamp_time_window_forward(charge_envelope_forward(f, G, data.B), data.α[j], data.β[j])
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
`npath_charging_targets`: start at the start depot at time α with a full
battery, wait for time windows, and at each station charge up to the target
if below it. By induction along the route, this schedule is never later and
never has less charge than the one the targets come from, so it is feasible.
"""
function convert_npath_label_to_path(
    path_label::NPathLabel,
    data::EVRPData,
    settings::ProblemSettings,
)
    nodes = path_label.nodes
    G = PiecewiseLinearFunction(invert(settings.charging_function), data.B)
    targets = npath_charging_targets(nodes, data, G)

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

    (timed_out, path_labels_time, path_labels) = generate_npath_labels_all(
        data, graph, modified_costs, G,
        settings, ng_neighborhoods, cuts,
        ;
        pricing_exploration_method = pricing_exploration_method,
        time_limit = time_limit - (time() - start_time),
    )
    path_labels_time = round(path_labels_time, digits=3)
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

    generated_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
    n_negative = 0
    for depot_labels in values(path_labels), bucket in values(depot_labels), path_label in values(bucket)
        if path_label.cost < -1e-3 * (length(path_label.nodes) - 1)
            n_negative += 1
            p = convert_npath_label_to_path(path_label, data, settings)
            add_path_to_generated_paths!(generated_paths, path_label.cost, p)
        end
    end

    return PricingResult(
        false, # timed_out
        generated_paths,
        n_negative,
        0.0, # subpath_labels_time
        path_labels_time,
        min_reduced_costs(path_labels),
    )
end
