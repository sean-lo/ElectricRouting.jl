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
