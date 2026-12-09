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
end

Base.copy(p::BPathLabel) = BPathLabel(
    p.cost,
    copy(p.nodes),
    copy(p.excesses),
    copy(p.slacks),
    p.recharged,
    p.time_mincharge,
    p.time_maxcharge,
    p.time_maxrecharge,
    p.load,
    copy(p.ng_fset),
    copy(p.cut_flabels),
)

# Note: get_vkey() is a key, not for comparison
get_vkey(p::BPathLabel) = (
    # Necessary for sorting purposes
    p.cost,
    # Helpful for sorting purposes
    p.time_mincharge,
    p.time_mincharge + p.time_maxrecharge,
    p.time_mincharge + p.time_maxrecharge - p.time_maxcharge,
    p.load,
    # Necessary to uniquely determine a path
    p.nodes,
)

const BPATH_VKEY_TYPE = Tuple{
    Float64,
    Float64, 
    Float64, 
    Float64,
    Int,
    Vector{Int},
}

function create_new_bpath_label(
    starting_node::Int,
    data::EVRPData,
    ;
    n_cuts::Int = 0,
)

    ng_fset = falses(data.n_nodes)
    ng_fset[starting_node] = true

    return BPathLabel(
        cost = 0.0,
        nodes = [starting_node],
        excesses = Float64[],
        slacks = Float64[],
        recharged = 0,
        time_mincharge = Float64(data.α[starting_node]),
        time_maxcharge = Float64(data.α[starting_node]),
        time_maxrecharge = 0.0,
        load = 0,
        ng_fset = ng_fset,
        cut_flabels = falses(n_cuts),
    )
end


function update_path_ngroute!(
    new_path::BPathLabel,
    next_node::Int,
    ng_neighborhoods::BitMatrix
)
    # update forward ng-set
    ngroute_update_fset!(new_path, next_node, ng_neighborhoods)
    return 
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
    @debug "  Time windows: [$(data.α[next_node]), $(data.β[next_node])]"
    @debug "  p.time_mincharge: $(p.time_mincharge)"
    @debug "  p.time_maxcharge: $(p.time_maxcharge)"
    @debug "  data.t[current_node, next_node]: $t_ij"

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
    @debug "  slack: $slack"

    @debug "  p.time_maxrecharge: $(p.time_maxrecharge)"
    @debug "  data.q[current_node, next_node]: $q_ij"

    excess = max(
        0,
        max(
            0,
            p.time_maxrecharge - slack,
        )
        - (data.B - q_ij),
    )
    @debug "  excess: $excess"

    time_mincharge = max(
        data.α[next_node],
        p.time_mincharge + t_ij
    )
    if p.recharged > 0
        time_mincharge += excess
    end
    @debug "  time_mincharge: $time_mincharge"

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
    @debug "  time_maxcharge: $time_maxcharge"

    # Feasibility check
    if time_mincharge > data.β[next_node] + TIME_CHARGE_TOL
        @debug "  Infeasible due to time windows (after update): $time_mincharge > $(data.β[next_node])"
        return infeasible
    end
    if time_mincharge > time_maxcharge + TIME_CHARGE_TOL
        @debug "  Infeasible due to time windows (after update): $time_mincharge > $time_maxcharge"
        return infeasible
    end

    if p.recharged == 0
        time_maxrecharge = p.time_maxrecharge + q_ij
        if time_maxrecharge > data.B + TIME_CHARGE_TOL
            @debug "  Infeasible due to battery limits: $time_maxrecharge"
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
    @debug "  time_maxrecharge: $time_maxrecharge"

    return (
        feasible = true,
        time_mincharge = Float64(time_mincharge),
        time_maxcharge = Float64(time_maxcharge),
        time_maxrecharge = Float64(time_maxrecharge),
        slack = Float64(slack),
        excess = Float64(excess),
    )
end

function compute_new_bpath(
    current_path::BPathLabel,
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    current_node::Int,
    next_node::Int,
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    @debug "Computing new path from nodes: $(current_path.nodes) to next_node: $next_node"

    # customer service
    if current_path.ng_fset[next_node]
        @debug "  Infeasible extension from node $current_node to node $next_node (ng-route): $(current_path.ng_fset)"
        return (false, current_path)
    end

    # load feasibility
    if settings.use_load
        @debug "  Current load: $(current_path.load), next customer load: $(data.d[next_node]), Capacity: $(data.C)"
        if current_path.load + data.d[next_node] > data.C
            @debug "  Infeasible extension (load): $(current_path.load), $(data.d[next_node]), $(data.C)"
            return (false, current_path)
        end
    end

    # Time and charge, computed before copying the label so that infeasible
    # extensions allocate nothing
    tc = extend_bpath_time_charge(current_path, data, current_node, next_node)
    if !tc.feasible
        return (false, current_path)
    end

    # The extension is feasible: create the new label
    new_path = copy(current_path)
    push!(new_path.nodes, next_node)
    if next_node in data.N_charging
        new_path.recharged += 1
    end
    push!(new_path.slacks, tc.slack)
    push!(new_path.excesses, tc.excess)
    new_path.time_mincharge = tc.time_mincharge
    new_path.time_maxcharge = tc.time_maxcharge
    new_path.time_maxrecharge = tc.time_maxrecharge

    @debug "  modified_costs[current_node,next_node]: $(modified_costs[current_node,next_node])"
    new_path.cost += modified_costs[current_node,next_node]

    # Load
    if settings.use_load
        new_path.load += data.d[next_node]
        @debug "  new_path.load: $(new_path.load)"
    end

    # Customer service
    update_path_ngroute!(new_path, next_node, ng_neighborhoods)
    @debug "  new_path.ng_fset: $(new_path.ng_fset)"

    # Cuts
    update_cut_labels!(new_path, next_node, cuts)
    @debug "  new_path.cut_flabels: $(new_path.cut_flabels)"

    return (true, new_path)
end

function bpath_dominates(
    p1::BPathLabel,
    p2::BPathLabel,
    settings::ProblemSettings,
    cuts::CutFamily,
)
    # Reduced cost comparison (depends on cuts)
    if !cost_dominates(p1, p2, cuts)
        return false
    end

    # Time windows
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

    # Load
    if settings.use_load
        if p1.load > p2.load
            return false
        end
    end

    # ng-route resources
    return bitvector_dominates(p1.ng_fset, p2.ng_fset)
end

"""
    BPathExtension

Extension of benchmark path labels along graph arcs, for `label_setting!`.
Labels whose `time_mincharge` exceeds `time_threshold` are kept but not
extended (the midpoint of bidirectional labeling; `Inf` for monodirectional
labeling).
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

label_successors(ext::BPathExtension, node::Int, ::BPathLabel) = setdiff(outneighbors(ext.graph.G, node), node)

extend_label(ext::BPathExtension, p::BPathLabel, node::Int, next_node::Int) = compute_new_bpath(
    p, ext.data, ext.graph, ext.modified_costs, node, next_node,
    ext.settings, ext.ng_neighborhoods, ext.cuts,
)

label_dominates(ext::BPathExtension, p1::BPathLabel, p2::BPathLabel) = bpath_dominates(p1, p2, ext.settings, ext.cuts)

keep_extending(ext::BPathExtension, node::Int, p::BPathLabel) = (
    !(node in ext.data.N_depots) 
    && p.time_mincharge ≤ ext.time_threshold
)

function generate_path_labels_from_node(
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

    # Initialize data structures
    path_labels = Dict(
        current_node => SortedDict{
            BPATH_VKEY_TYPE,
            BPathLabel,
            Base.Order.ForwardOrdering,
        }(Base.Order.ForwardOrdering())
        for current_node in data.N_nodes
    )
    unexplored_states = new_unexplored_states(pricing_exploration_method, BPATH_VKEY_TYPE)

    p = create_new_bpath_label(
        starting_node,
        data,
        ;
        n_cuts = num_cuts(cuts),
    )
    vkey = get_vkey(p)
    path_labels[starting_node][vkey] = p
    add_state_to_unexplored_states!(unexplored_states, vkey)
    ext = BPathExtension(data, graph, modified_costs, settings, ng_neighborhoods, cuts, time_threshold)
    timed_out = label_setting!(
        path_labels, unexplored_states, ext;
        start_time = start_time, time_limit = time_limit,
    )
    return (timed_out, path_labels)

end

function generate_path_labels_all(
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
            SortedDict{
                BPATH_VKEY_TYPE,
                BPathLabel,
                Base.Order.ForwardOrdering,
            }
        }
    }()

    for starting_node in data.N_depots
        (timed_out, all_path_labels[starting_node]) = generate_path_labels_from_node(
            data,
            graph,
            modified_costs,
            starting_node,
            settings,
            ng_neighborhoods,
            cuts,
            ;
            pricing_exploration_method = pricing_exploration_method,
            time_limit = time_limit - (time() - start_time),
        )
        if timed_out
            return (true, time() - start_time, all_path_labels)
        end
    end

    # Cleanup
    ## Remove paths that do not end at the depot
    for starting_node in data.N_depots
        for end_node in setdiff(data.N_nodes, data.N_depots)
            pop!(all_path_labels[starting_node], end_node)
        end
    end

    ## Make sure that empty depot-to-depot paths have two nodes
    for depot in data.N_depots
        for (vkey, path) in all_path_labels[depot][depot]
            if length(path.nodes) == 1
                path.nodes = [depot, depot]
                path.excesses = [0]
                path.slacks = [0]
            end
        end
    end

    return (false, time() - start_time, all_path_labels)

end

function get_negative_path_labels_from_path_labels(
    path_labels::Dict{
        Int, Dict{
            Int, 
            SortedDict{
                BPATH_VKEY_TYPE,
                BPathLabel,
                Base.Order.ForwardOrdering,
            },
        },
    },
)
    return Tuple{Float64, BPathLabel}[
        (path_label.cost, path_label)
        for (k, v) in pairs(path_labels)
        for (k_, v_) in pairs(v)
        for path_label in values(v_)
        if path_label.cost < -1e-3 * (length(path_label.nodes) - 1)
    ]
end

function convert_path_label_to_path(
    path_label::BPathLabel,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
)
    """
    Converts a BPathLabel into a Path.
    Checks that the path is feasible.
    """
    if !(settings.charging_function isa LinearCharging)
        error("Nonlinear charging not yet supported in benchmark method.")
    end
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
            @assert - TIME_CHARGE_TOL <= current_subpath.current_charge <= data.B + TIME_CHARGE_TOL
            @assert - TIME_CHARGE_TOL <= current_subpath.current_time <= data.T + TIME_CHARGE_TOL
            push!(
                states, 
                (current_subpath.starting_node, current_subpath.starting_time, current_subpath.starting_charge), 
                (current_subpath.current_node, current_subpath.current_time, current_subpath.current_charge), 
            )
            push!(
                p.subpaths,
                current_subpath,
            )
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
        (current_subpath.starting_node, current_subpath.starting_time, current_subpath.starting_charge), 
        (current_subpath.current_node, current_subpath.current_time, current_subpath.current_charge), 
    )
    push!(
        p.subpaths,
        current_subpath,
    )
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

function get_paths_from_negative_path_labels(
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    path_labels::Vector{Tuple{Float64, BPathLabel}},
)
    generated_paths = Dict{
        StatePair, 
        Vector{Tuple{Float64, Path}},
    }()
    for (c, path_label) in path_labels
        p = convert_path_label_to_path(
            path_label, 
            data, graph, settings,
        )
        add_path_to_generated_paths!(generated_paths, c, p)
    end
    return generated_paths
end

function solve_pricing_problem(
    ::Monodirectional,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    modified_costs::Matrix{Float64},
    λ::Dict{NTuple{3, Int}, Float64},
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    ng_neighborhoods::BitMatrix,
    time_limit::Float64 = Inf,
)

    if !(settings.charging_function isa LinearCharging)
        error("Monodirectional labeling with nonlinear charging (Nafstad et al. 2025) is not implemented yet.")
    end

    start_time = time()

    # The labels read time windows from data
    if !settings.use_time_windows
        data = relax_time_windows(data)
    end

    cuts = prepare_cuts(λ, data.n_nodes)

    (timed_out, path_labels_time, path_labels) = generate_path_labels_all(
        data, 
        graph,
        modified_costs,
        settings,
        ng_neighborhoods,
        cuts,
        ;
        pricing_exploration_method = pricing_exploration_method,
        time_limit = time_limit - (time() - start_time),
    )
    path_labels_time = round(path_labels_time, digits=3)
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{
                StatePair, 
                Vector{Tuple{Float64, Path}},
            }(),
            0, # n_negative_path_labels
            0.0, # subpath_labels_time
            path_labels_time,
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end
    
    negative_path_labels = get_negative_path_labels_from_path_labels(path_labels)
    negative_path_labels_count = length(negative_path_labels)
    
    generated_paths = get_paths_from_negative_path_labels(
        data, graph, settings,
        negative_path_labels,
    )

    return PricingResult(
        false, # timed_out
        generated_paths, 
        negative_path_labels_count, 
        0.0, # subpath_labels_time
        path_labels_time,
        min_reduced_costs(path_labels),
    )
end

"""
    bpath_merge_feasible(tc, b::BPathLabel, data, j)

Time and charge conditions (10d) and (10e) of Desaulniers et al. (2016) for
joining, at node `j`, a forward label extended to `j` (resources `tc`, from
`extend_bpath_time_charge`) with a label `b` of the reversed instance at `j`.
In original time, `b` has W^tMin = -`b.time_mincharge`, W^tMax =
-`b.time_maxcharge` and W^rtMax = `b.time_maxrecharge`; Z is the minimum
recharging time to add so that the battery suffices along the whole route.
"""
@inline function bpath_merge_feasible(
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
        || Z ≤ (tc.time_maxcharge - tc.time_mincharge) + (W_tmin - W_tmax) + TIME_CHARGE_TOL
    )
end

"""
    merge_bpath_labels(data, graph, modified_costs, settings, cuts, fwd_labels, bwd_labels, time_threshold)

Join forward labels `fwd_labels[start_depot][i]` with labels of the reversed
instance `bwd_labels[end_depot][j]` along arcs `(i, j)` of `graph`, into
routes from a start depot to an end depot. A backward label at `j` includes
`j`, so joining along an arc counts every node once. A route is joined only
at the arc where its forward labels pass `time_threshold` (or at its last
arc), so each route is found once. Forward labels beyond the threshold were
not extended and take no part.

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
    fwd_labels::Dict{Int, Dict{Int, SortedDict{BPATH_VKEY_TYPE, BPathLabel, Base.Order.ForwardOrdering}}},
    bwd_labels::Dict{Int, Dict{Int, SortedDict{BPATH_VKEY_TYPE, BPathLabel, Base.Order.ForwardOrdering}}},
    time_threshold::Float64,
)
    min_reduced_cost = Dict{Int, Float64}(o => 0.0 for o in keys(fwd_labels))
    routes = Tuple{Float64, Vector{Int}}[]
    for (o, fwd) in pairs(fwd_labels)
        for i in data.N_nodes
            # labels at a depot other than o are complete routes
            if i in data.N_depots && i != o
                continue
            end
            fwd_i = fwd[i]
            isempty(fwd_i) && continue
            successors = [j for j in outneighbors(graph.G, i) if j != i]
            # lower bound on c_ij + b.cost over the arcs out of i: buckets are
            # sorted by cost, and cuts only add to the cost
            min_completion_cost = minimum(
                (
                    modified_costs[i, j] + first(values(bwd[j])).cost
                    for j in successors
                    for (d, bwd) in pairs(bwd_labels)
                    if !(j in data.N_depots && j != d) && !isempty(bwd[j])
                );
                init = Inf,
            )
            for p in values(fwd_i)
                if p.cost + min_completion_cost ≥ 0
                    break
                end
                # at o, only the initial label; the others are complete routes
                if i == o && length(p.nodes) > 1
                    continue
                end
                if p.time_mincharge > time_threshold
                    continue
                end
                best_cost = 0.0
                best_b = nothing
                for j in successors
                    c_ij = modified_costs[i, j]
                    tc = extend_bpath_time_charge(p, data, i, j)
                    if !tc.feasible
                        continue
                    end
                    if tc.time_mincharge ≤ time_threshold && !(j in data.N_depots)
                        continue
                    end
                    for (d, bwd) in pairs(bwd_labels)
                        if j in data.N_depots && j != d
                            continue
                        end
                        for b in values(bwd[j])
                            cost = p.cost + c_ij + b.cost
                            if cost ≥ 0
                                break
                            end
                            # at d, only the initial label
                            if j == d && length(b.nodes) > 1
                                continue
                            end
                            if settings.use_load && p.load + b.load > data.C
                                continue
                            end
                            if bitvectors_intersect(p.ng_fset, b.ng_fset)
                                continue
                            end
                            if !bpath_merge_feasible(tc, b, data, j)
                                continue
                            end
                            cost += concat_cut_cost(p, b, cuts)
                            if cost < best_cost
                                best_cost = cost
                                best_b = b
                            end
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
    replay_bpath(nodes, data, graph, modified_costs, settings, ng_neighborhoods, cuts)

The forward label of the route `nodes`, built arc by arc with
`compute_new_bpath`. Errors if the route is infeasible.
"""
function replay_bpath(
    nodes::Vector{Int},
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    p = create_new_bpath_label(nodes[1], data; n_cuts = num_cuts(cuts))
    for k in 2:length(nodes)
        (feasible, p) = compute_new_bpath(
            p, data, graph, modified_costs, nodes[k-1], nodes[k],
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

Bidirectional labeling of Desaulniers et al. (2016, Section 4.1.2) for
partial recharges with linear charging. Forward labels from each start depot
are extended while their earliest time is at most the midpoint T/2; backward
labels are forward labels of the reversed instance (`reverse_data`,
`reverse_graph`, transposed modified costs) from each end depot, extended
while their latest time is at least T/2. They are joined by
`merge_bpath_labels`, and each route with negative reduced cost is rebuilt
forward by `replay_bpath`, which checks its feasibility and reduced cost.
"""
function solve_pricing_problem(
    ::Bidirectional,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    modified_costs::Matrix{Float64},
    λ::Dict{NTuple{3, Int}, Float64},
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    ng_neighborhoods::BitMatrix,
    time_limit::Float64 = Inf,
)

    if !(settings.charging_function isa LinearCharging)
        error("Bidirectional labeling with nonlinear charging (Nafstad et al. 2025) is not implemented yet.")
    end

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

    fwd_labels = Dict{Int, Dict{Int, SortedDict{BPATH_VKEY_TYPE, BPathLabel, Base.Order.ForwardOrdering}}}()
    bwd_labels = Dict{Int, Dict{Int, SortedDict{BPATH_VKEY_TYPE, BPathLabel, Base.Order.ForwardOrdering}}}()
    timed_out = false
    for depot in data.N_depots
        (timed_out, fwd_labels[depot]) = generate_path_labels_from_node(
            data, graph, modified_costs, depot,
            settings, ng_neighborhoods, cuts,
            ;
            pricing_exploration_method = pricing_exploration_method,
            time_limit = time_limit - (time() - start_time),
            time_threshold = midpoint,
        )
        timed_out && break
    end
    if !timed_out
        for depot in data.N_depots
            (timed_out, bwd_labels[depot]) = generate_path_labels_from_node(
                reversed_data, reversed_graph, reversed_costs, depot,
                settings, ng_neighborhoods, cuts,
                ;
                pricing_exploration_method = pricing_exploration_method,
                time_limit = time_limit - (time() - start_time),
                time_threshold = -midpoint,
            )
            timed_out && break
        end
    end
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{
                StatePair,
                Vector{Tuple{Float64, Path}},
            }(),
            0, # n_negative_path_labels
            0.0, # subpath_labels_time
            round(time() - start_time, digits=3),
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end

    (min_reduced_cost, routes) = merge_bpath_labels(
        data, graph, modified_costs, settings, cuts,
        fwd_labels, bwd_labels, midpoint,
    )
    path_labels_time = round(time() - start_time, digits=3)

    negative_path_labels = Tuple{Float64, BPathLabel}[]
    for (cost, nodes) in routes
        p = replay_bpath(nodes, data, graph, modified_costs, settings, ng_neighborhoods, cuts)
        if !isapprox(p.cost, cost; rtol = 1e-9, atol = 1e-6)
            error("Route $nodes: reduced cost $(p.cost) when rebuilt, $cost when joined.")
        end
        push!(negative_path_labels, (p.cost, p))
    end

    generated_paths = get_paths_from_negative_path_labels(
        data, graph, settings,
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
