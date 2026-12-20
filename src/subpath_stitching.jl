using Graphs
using Printf

Base.@kwdef mutable struct SubpathLabel <: Label
    cost::Float64
    time_taken::Int
    time_end_earliest::Int
    time_start_latest::Int
    P::Int
    Q::Int
    charge_taken::Int
    load::Int
    nodes::Vector{Int}
    ng_fset::BitVector
    ng_bset::BitVector
    ng_residue::BitVector
    cut_flabels::BitVector
    cut_blabels::BitVector
    # Whether a dominating label removed it from its node's labels
    dominated::Bool = false
end

function Base.show(io::IO, s::SubpathLabel)
    @printf(io, """SubpathLabel(
        cost:       %e
        nodes:      %s
        time:       %d, %d, %d
        charge:     %d
        load:       %d
        ng-route:   %s, %s, %s
        cuts:       %s, %s
    )""",
        s.cost, 
        s.nodes, 
        s.time_taken, s.time_end_earliest, s.time_start_latest, 
        s.charge_taken, s.load, 
        findall((x::Bool) -> x == 1, s.ng_fset), 
        findall((x::Bool) -> x == 1, s.ng_bset),
        findall((x::Bool) -> x == 1, s.ng_residue),
        findall((x::Bool) -> x == 1, s.cut_flabels),
        findall((x::Bool) -> x == 1, s.cut_blabels),
    )
end

# Priority of a label in best-first labeling: smallest first
get_label_priority_key(s::SubpathLabel) = (
    # Necessary for sorting purposes
    s.cost, 
    # Helpful for sorting purposes
    s.time_end_earliest,
    - s.time_start_latest,
    s.Q,
    s.charge_taken,
    s.load,
    # Breaks the remaining ties deterministically
    s.nodes, 
)

const SUBPATH_PRIORITY_KEY_TYPE = Tuple{
    Float64,
    Int,
    Int,
    Int,
    Int,
    Int,
    Vector{Int},
}

Base.@kwdef mutable struct PPathLabel <: Label
    cost::Float64
    time_end_earliest::Float64
    charge_end_max::Float64
    load::Int
    subpaths::Vector{SubpathLabel}
    charging_amounts_max::Vector{Float64}
    charging_amounts::Vector{Float64}
    nodes::Vector{Int}
    ng_fset::BitVector
    cut_flabels::BitVector
    # Whether a dominating label removed it from its node's labels
    dominated::Bool = false
end

function Base.show(io::IO, p::PPathLabel)
    @printf(io, """PPathLabel(
        cost:               %e
        nodes:              %s
        time:               %g
        charge:             %g
        load:               %d
        subpaths:           %s
        ng-route:           %s
        cuts:               %s
    )""",
        p.cost,
        p.nodes,
        p.time_end_earliest,
        p.charge_end_max,
        p.load,
        [s.nodes for s in p.subpaths],
        findall((x::Bool) -> x == 1, p.ng_fset),
        findall((x::Bool) -> x == 1, p.cut_flabels),
    )
end

# Priority of a label in best-first labeling: smallest first
get_label_priority_key(p::PPathLabel) = (
    # Necessary for sorting purposes
    p.cost,
    # Helpful for sorting purposes
    p.time_end_earliest,
    - p.charge_end_max,
    p.load,
    # Breaks the remaining ties deterministically
    p.nodes,
)

const PPATH_PRIORITY_KEY_TYPE = Tuple{
    Float64, 
    Float64, 
    Float64, 
    Int, 
    Vector{Int},
}

function create_new_subpath_label(
    starting_node::Int,
    data::EVRPData,
    ;
    n_cuts::Int = 0,
    ng_neighborhoods::BitMatrix = falses(data.n_nodes, data.n_nodes),
)
    # ng-route resources
    # Π: Forward NG-set
    ng_fset = falses(data.n_nodes)
    ng_fset[starting_node] = true    
    # Φ: Backward NG-set
    ng_bset = falses(data.n_nodes)
    ng_bset[starting_node] = true
    # Ω: Nodes that if in the previous forward NG-set, stay in the next forward NG-set
    ng_residue = copy(ng_neighborhoods[:, starting_node])

    return SubpathLabel(
        cost = 0.0,
        time_taken = 0,
        time_end_earliest = 0,
        time_start_latest = data.T,
        P = 0,
        Q = 0,
        charge_taken = 0,
        load = 0,
        nodes = [starting_node,],
        ng_fset = ng_fset,
        ng_bset = ng_bset,
        ng_residue = ng_residue,
        cut_flabels = falses(n_cuts),
        cut_blabels = falses(n_cuts),
    )
end

function update_subpath_ngroute!(
    new_subpath::SubpathLabel,
    next_node::Int,
    ng_neighborhoods::BitMatrix,
)
    # update forward ng-set
    update_ngroute_fset!(new_subpath, next_node, ng_neighborhoods)
    ## IMPORTANT: update backward ng-set before residue, 
    ## since residue affects backward ng-set
    # update backward ng-set
    update_ngroute_bset!(new_subpath, next_node)
    # update ng-residue
    update_ngroute_residue!(new_subpath, next_node, ng_neighborhoods)
    return 
end

function compute_new_subpath(
    current_subpath::SubpathLabel,
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    current_node::Int,
    next_node::Int,
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    # customer service
    if current_subpath.ng_fset[next_node]
        return (false, current_subpath)
    end

    # Time, charge and load, computed before copying the label so that
    # infeasible extensions allocate nothing
    t_ij = data.t[current_node, next_node]
    if settings.use_time_windows
        ## time_end_earliest
        time_end_earliest = max(
            current_subpath.time_end_earliest + t_ij,
            data.α[next_node],
        )
        if time_end_earliest > data.β[next_node]
            return (false, current_subpath)
        end
        if time_end_earliest + graph.min_t[next_node] > data.T
            return (false, current_subpath)
        end

        ## time_start_latest
        time_taken = current_subpath.time_taken + t_ij
        time_start_latest = min(
            current_subpath.time_start_latest,
            data.β[next_node] - time_taken,
        )
        if time_start_latest < 0
            return (false, current_subpath)
        end
        # breakpoints
        P = min(
            time_start_latest,
            time_end_earliest - time_taken
        )
        Q = max(
            time_end_earliest - time_start_latest,
            time_taken,
        )
    else
        time_end_earliest = current_subpath.time_end_earliest + t_ij
        if time_end_earliest + graph.min_t[next_node] > data.T
            return (false, current_subpath)
        end
        time_taken = current_subpath.time_taken + t_ij
        time_start_latest = current_subpath.time_start_latest
        # breakpoints
        P = current_subpath.P
        Q = time_end_earliest
    end

    # charge feasibility
    charge_taken = current_subpath.charge_taken + data.q[current_node, next_node]
    if charge_taken + graph.min_q[next_node] > data.B
        return (false, current_subpath)
    end

    # load feasibility
    load = current_subpath.load
    if settings.use_load
        load += data.d[next_node]
        if load > data.C
            return (false, current_subpath)
        end
    end

    # The extension is feasible: create the new subpath
    new_subpath = SubpathLabel(
        cost = current_subpath.cost + modified_costs[current_node, next_node],
        time_taken = time_taken,
        time_end_earliest = time_end_earliest,
        time_start_latest = time_start_latest,
        P = P,
        Q = Q,
        charge_taken = charge_taken,
        load = load,
        nodes = push_copy(current_subpath.nodes, next_node),
        ng_fset = copy(current_subpath.ng_fset),
        ng_bset = copy(current_subpath.ng_bset),
        ng_residue = copy(current_subpath.ng_residue),
        cut_flabels = copy(current_subpath.cut_flabels),
        cut_blabels = copy(current_subpath.cut_blabels),
    )

    # Customer service
    update_subpath_ngroute!(new_subpath, next_node, ng_neighborhoods)

    # Cuts
    update_cut_labels!(new_subpath, next_node, cuts)

    return (true, new_subpath)
end

function check_subpath_dominates(
    s1::SubpathLabel, 
    s2::SubpathLabel,
    settings::ProblemSettings,
    cuts::CutFamily,
)
    # Reduced cost comparison (depends on cuts)
    if !check_cost_dominates(s1, s2, cuts)
        return false
    end
    # Time resources comparison
    if settings.use_time_windows
        if s1.time_end_earliest > s2.time_end_earliest
            return false
        end
        if s1.time_start_latest < s2.time_start_latest
            return false
        end
        if s1.Q > s2.Q
            return false
        end
    else
        if s1.time_end_earliest > s2.time_end_earliest
            return false
        end
    end
    # Charge taken
    if s1.charge_taken > s2.charge_taken
        return false
    end
    # Load 
    if settings.use_load
        if s1.load > s2.load
            return false
        end
    end
    # ng-route resources
    return (
        check_bitvector_dominates(s1.ng_fset, s2.ng_fset) 
        && check_bitvector_dominates(s1.ng_bset, s2.ng_bset) 
        && check_bitvector_dominates(s1.ng_residue, s2.ng_residue)
    )
end


"""
    SubpathExtension

Extension of subpath labels along graph arcs, for `run_label_setting!`.
"""
struct SubpathExtension{S <: ProblemSettings, C <: CutFamily} <: LabelExtension
    data::EVRPData
    graph::EVRPGraph
    modified_costs::Matrix{Float64}
    settings::S
    ng_neighborhoods::BitMatrix
    cuts::C
end

function get_label_successors(
    ext::SubpathExtension,
    node::Int,
    ::SubpathLabel,
)
    return (
        j
        for j in outneighbors(ext.graph.G, node)
            if j != node
    )
end

function extend_label(
    ext::SubpathExtension,
    s::SubpathLabel,
    node::Int,
    next_node::Int,
)
    return compute_new_subpath(
        s,
        ext.data, ext.graph,
        ext.modified_costs,
        node, next_node,
        ext.settings, ext.ng_neighborhoods, ext.cuts,
    )
end

function check_label_dominates(
    ext::SubpathExtension,
    s1::SubpathLabel,
    s2::SubpathLabel,
)
    return check_subpath_dominates(s1, s2, ext.settings, ext.cuts)
end

function check_keep_extending(
    ext::SubpathExtension,
    node::Int,
    ::SubpathLabel,
)
    return node in ext.data.N_customers
end

function generate_subpath_labels_from_node(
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
)

    start_time = time()

    # Initialize data structures
    subpath_labels = Dict(
        current_node => SubpathLabel[]
        for current_node in data.N_nodes
    )
    unexplored_states = initialize_unexplored_states(
        pricing_exploration_method,
        SUBPATH_PRIORITY_KEY_TYPE, SubpathLabel,
    )

    s = create_new_subpath_label(
        starting_node,
        data,
        ;
        n_cuts = count_cuts(cuts),
        ng_neighborhoods = ng_neighborhoods,
    )
    push!(subpath_labels[starting_node], s)
    push_unexplored_label!(unexplored_states, s)
    ext = SubpathExtension(data, graph, modified_costs, settings, ng_neighborhoods, cuts)
    timed_out = run_label_setting!(
        subpath_labels, unexplored_states, ext;
        start_time = start_time, time_limit = time_limit,
    )
    if timed_out
        return (true, subpath_labels)
    end

    # Cleanup
    ## Remove subpaths ending at customers
    for end_node in data.N_customers
        pop!(subpath_labels, end_node)
    end

    ## Remove empty initial subpath
    filter!(
        (s::SubpathLabel) -> length(s.nodes) > 1,
        subpath_labels[starting_node],
    )

    return (false, subpath_labels)

end

"""
    generate_all_subpath_labels(data, graph, modified_costs, settings,
        ng_neighborhoods, cuts; ...)

Subpath labeling from the start depots (`get_start_depots`) and from every
charging station that a subpath reaches, as `(timed_out, time taken,
labels)` with `labels[start_node][end_node]` the nondominated subpaths. The
start nodes are processed in a first-in-first-out queue, starting with the
start depots. After a node is processed, every station with a subpath from
that node joins the queue, unless it has been queued before. Path labels
reach a station only along a subpath, and are not extended at depots, so
the subpaths from other nodes are never used.
"""
function generate_all_subpath_labels(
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

    all_subpath_labels = Dict{
        Int,
        Dict{
            Int,
            Vector{SubpathLabel},
        },
    }()
    queue = get_start_depots(data)
    queued = Set(queue)
    while !isempty(queue)
        starting_node = popfirst!(queue)
        (
            timed_out,
            all_subpath_labels[starting_node],
        ) = generate_subpath_labels_from_node(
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
            return (true, time() - start_time, all_subpath_labels)
        end
        for station in data.N_charging
            if (
                !(station in queued)
                && !isempty(all_subpath_labels[starting_node][station])
            )
                push!(queue, station)
                push!(queued, station)
            end
        end
    end

    return (false, time() - start_time, all_subpath_labels)
end


function create_new_path_label(
    starting_node::Int,
    data::EVRPData,
    ;
    n_cuts::Int = 0,
)
    # ng-route resources
    # Π: Forward NG-set
    ng_fset = falses(data.n_nodes)
    ng_fset[starting_node] = true

    return PPathLabel(
        cost = 0.0,
        time_end_earliest = 0,
        charge_end_max = data.B,
        load = 0,
        subpaths = SubpathLabel[],
        charging_amounts_max = Float64[],
        charging_amounts = Float64[],
        nodes = Int[starting_node,],
        ng_fset = ng_fset,
        cut_flabels = falses(n_cuts),
    )
end

function check_and_extend_path_ngroute(
    path_fset::BitVector,
    node::Int,
    subpath_fset::BitVector,
    subpath_residue::BitVector,
    subpath_bset::BitVector,
)
    new_path_inf = path_fset .& subpath_bset
    new_path_inf[node] = false
    if any(new_path_inf)
        return (false, path_fset)
    else
        return (true, subpath_fset .| (path_fset .& subpath_residue))
    end
end

"""
    update_cut_labels!(new_path::PPathLabel, s::SubpathLabel, cuts)

Update the cut state and reduced cost of path label `new_path` when subpath
`s` is appended to it.
"""
update_cut_labels!(new_path::PPathLabel, s::SubpathLabel, ::NoCuts) = nothing

function update_cut_labels!(
    new_path::PPathLabel,
    s::SubpathLabel,
    cuts::SR3Cuts,
)
    # Update reduced cost
    new_path.cost += compute_concat_cut_cost(new_path, s, cuts)
    # Update cut labels
    new_path.cut_flabels .⊻= s.cut_flabels
    return
end

function compute_new_path(
    current_path::PPathLabel,
    data::EVRPData,
    graph::EVRPGraph,
    current_node::Int,
    next_node::Int,
    s::SubpathLabel,
    settings::ProblemSettings,
    cuts::CutFamily,
)
    # Time windows feasibility
    if settings.use_time_windows
        # time_end_earliest
        charging_duration_min = compute_charging_duration(
            settings.charging_function,
            current_path.charge_end_max, # BendMax{p}
            s.charge_taken, # B(s)
        )

        if (
            current_path.time_end_earliest + charging_duration_min
            > s.time_start_latest + TIME_CHARGE_TOL
        )
            return (false, current_path)
        end
        new_time_end_earliest = max(
            s.time_end_earliest,
            s.time_taken + current_path.time_end_earliest + charging_duration_min,
        )
        if new_time_end_earliest + graph.min_t[next_node] > data.T + TIME_CHARGE_TOL
            return (false, current_path)
        end

        # charge_end_max 
        charge_end_max_before_subpath = min(
            data.B,
            max(
                compute_end_charge(
                    settings.charging_function,
                    # charging duration
                    max(
                        0,
                        s.P - current_path.time_end_earliest,
                    ), # (P(s) - \TendMin{p})⁺
                    # initial charge
                    current_path.charge_end_max, # BendMax{p}
                ),
                s.charge_taken
            ),
        )
        new_charge_end_max = charge_end_max_before_subpath - s.charge_taken
    else
        # time_end_earliest
        charging_duration_min = compute_charging_duration(
            settings.charging_function,
            current_path.charge_end_max,
            s.charge_taken,
        )
        new_time_end_earliest = (
            s.time_taken
            + current_path.time_end_earliest
            + charging_duration_min
        )

        if new_time_end_earliest + graph.min_t[next_node] > data.T + TIME_CHARGE_TOL
            return (false, current_path)
        end
        # charge_end_max 
        new_charge_end_max = max(
            0, 
            current_path.charge_end_max - s.charge_taken,
        )
        # charge_end_max 
        charge_end_max_before_subpath = min(
            max(
                current_path.charge_end_max,
                s.charge_taken
            ),
            data.B,
        )
    end

    # load feasibility
    if settings.use_load
        new_load = current_path.load + s.load
        if new_load > data.C
            return (false, current_path)
        end
    end

    # ng-route
    (feasible, new_path_ng_fset) = check_and_extend_path_ngroute(
        current_path.ng_fset, 
        current_node,
        s.ng_fset,
        s.ng_residue,
        s.ng_bset,
    )
    if !feasible
        return (false, current_path)
    end

    # Charging before s, except before the first subpath
    if length(current_path.subpaths) > 0
        amount_charged = charge_end_max_before_subpath - current_path.charge_end_max
        charging_amounts_max = push_copy(current_path.charging_amounts_max, amount_charged)
        charging_amounts = push_copy(current_path.charging_amounts, amount_charged)
    else
        charging_amounts_max = copy(current_path.charging_amounts_max)
        charging_amounts = copy(current_path.charging_amounts)
    end

    new_path = PPathLabel(
        cost = current_path.cost + s.cost,
        time_end_earliest = new_time_end_earliest,
        charge_end_max = new_charge_end_max,
        load = (settings.use_load ? new_load : current_path.load),
        subpaths = push_copy(current_path.subpaths, s),
        charging_amounts_max = charging_amounts_max,
        charging_amounts = charging_amounts,
        nodes = append_copy(current_path.nodes, s.nodes, 2),
        # Customer service
        ng_fset = new_path_ng_fset,
        cut_flabels = copy(current_path.cut_flabels),
    )

    # Cuts
    update_cut_labels!(new_path, s, cuts)

    return (true, new_path)    
end


function check_ppath_dominates(
    p1::PPathLabel, 
    p2::PPathLabel,
    settings::ProblemSettings,
    cuts::CutFamily,
)
    # Reduced cost comparison (depends on cuts)
    if !check_cost_dominates(p1, p2, cuts)
        return false
    end
    
    # Time resources comparison (time and charge)

    if (
        p1.time_end_earliest
        + compute_charging_duration(
            settings.charging_function,
            p1.charge_end_max,
            p2.charge_end_max,
        )
        > p2.time_end_earliest + TIME_CHARGE_TOL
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
    return check_bitvector_dominates(p1.ng_fset, p2.ng_fset)
end


"""
    PPathExtension

Extension of path labels by a subpath to the next station or depot, for
`run_label_setting!`. Successors are `(next_node, subpath)` pairs. Labels
whose earliest time `time_end_earliest` exceeds `time_threshold` are kept but
not extended (the midpoint of bidirectional labeling; `Inf` for
monodirectional labeling).
"""
struct PPathExtension{S <: ProblemSettings, C <: CutFamily} <: LabelExtension
    data::EVRPData
    graph::EVRPGraph
    subpath_labels::Dict{
        Int,
        Dict{
            Int,
            Vector{SubpathLabel},
        },
    }
    settings::S
    cuts::C
    time_threshold::Float64
end

get_label_successors(ext::PPathExtension, node::Int, ::PPathLabel) = (
    (next_node, s)
    for next_node in ext.data.N_depots_charging
    for s in ext.subpath_labels[node][next_node]
)

function get_successor_node(
    ::PPathExtension,
    (next_node, _)::Tuple{Int, SubpathLabel},
)
    return next_node
end

function extend_label(
    ext::PPathExtension,
    p::PPathLabel,
    node::Int,
    (next_node, s)::Tuple{Int, SubpathLabel},
)
    return compute_new_path(
        p,
        ext.data, ext.graph,
        node, next_node,
        s,
        ext.settings, ext.cuts,
    )
end

function check_label_dominates(
    ext::PPathExtension,
    p1::PPathLabel,
    p2::PPathLabel,
)
    return check_ppath_dominates(p1, p2, ext.settings, ext.cuts)
end

function check_keep_extending(
    ext::PPathExtension,
    node::Int,
    p::PPathLabel,
)
    return (
        node in ext.data.N_charging
        && p.time_end_earliest ≤ ext.time_threshold
    )
end

function generate_path_labels_from_node(
    data::EVRPData, 
    graph::EVRPGraph,
    subpath_labels::Dict{
        Int, 
        Dict{
            Int,
            Vector{SubpathLabel},
        }
    },
    starting_node::Int,
    settings::ProblemSettings,
    cuts::CutFamily,
    ;
    pricing_exploration_method::ExplorationMethod = BestFirst(),
    time_limit::Float64 = Inf,
    time_threshold::Float64 = Inf,
)

    start_time = time()

    # Initialize data structures
    path_labels = Dict(
        current_node => PPathLabel[]
        for current_node in data.N_depots_charging
    )
    unexplored_states = initialize_unexplored_states(
        pricing_exploration_method,
        PPATH_PRIORITY_KEY_TYPE, PPathLabel,
    )

    p = create_new_path_label(
        starting_node,
        data,
        ;
        n_cuts = count_cuts(cuts),
    )
    push!(path_labels[starting_node], p)
    push_unexplored_label!(unexplored_states, p)
    ext = PPathExtension(
        data, graph,
        subpath_labels,
        settings, cuts,
        time_threshold,
    )
    timed_out = run_label_setting!(
        path_labels, unexplored_states, ext;
        start_time = start_time, time_limit = time_limit,
    )
    return (timed_out, path_labels)
end


function generate_all_path_labels(
    data::EVRPData, 
    graph::EVRPGraph,
    subpath_labels::Dict{
        Int, 
        Dict{
            Int,
            Vector{SubpathLabel},
        }
    },
    settings::ProblemSettings,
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
            Vector{PPathLabel},
        },
    }()
    # Threads.@threads for starting_node in get_start_depots(data)
    for starting_node in get_start_depots(data)
        (timed_out, all_path_labels[starting_node]) = generate_path_labels_from_node(
            data,
            graph,
            subpath_labels,
            starting_node,
            settings,
            cuts,
            ;
            pricing_exploration_method = pricing_exploration_method,
            time_limit = time_limit - (time() - start_time),
        )
        if timed_out
            return (true, time() - start_time, all_path_labels)
        end
    end

    for starting_node in keys(all_path_labels), end_node in data.N_charging
        pop!(all_path_labels[starting_node], end_node)
    end

    return (false, time() - start_time, all_path_labels)
end

function get_negative_path_labels_from_path_labels(
    path_labels::Dict{
        Int,
        Dict{
            Int,
            Vector{PPathLabel},
        },
    },
)
    return Tuple{Float64, PPathLabel}[
        (path_label.cost, path_label)
        for (k, v) in pairs(path_labels)
        for (k_, v_) in pairs(v)
        for path_label in v_
            if path_label.cost < -1e-3 * (length(path_label.nodes) - 1)
    ]
end

function convert_path_label_to_path(
    path_label::PPathLabel,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
)
    """
    Converts a PPathLabel into a Path.
    Checks that the path is feasible.
    """
    current_time, current_charge = (0.0, Float64(data.B))
    prev_time, prev_charge = current_time, current_charge
    subpath_labels = copy(path_label.subpaths)
    charging_amounts = copy(path_label.charging_amounts)
    @assert length(subpath_labels) == length(charging_amounts) + 1
    current_node = subpath_labels[1].nodes[1]

    p = Path(
        subpaths = Subpath[],
        charging_arcs = ChargingArc[],
        served = zeros(Int, data.n_customers),
        load = 0,
        arcs = NTuple{2, Int}[],
    )
    while true
        subpath_label = popfirst!(subpath_labels)
        prev_node = subpath_label.nodes[1]
        @assert prev_node == current_node
        current_node = subpath_label.nodes[end]
        prev_time = current_time
        prev_charge = current_charge
        current_time = max(
            subpath_label.time_end_earliest,
            current_time + subpath_label.time_taken,
        )
        current_charge = current_charge - subpath_label.charge_taken
        @assert current_time <= data.T + TIME_CHARGE_TOL
        @assert current_charge >= - TIME_CHARGE_TOL
        served = zeros(Int, data.n_customers)
        for j in subpath_label.nodes
            if j in data.N_customers
                served[j] += 1
            end
        end
        s = Subpath(
            n_customers = data.n_customers,
            starting_node = subpath_label.nodes[1],
            starting_time = prev_time,
            starting_charge = prev_charge,
            current_node = current_node,
            arcs = collect(zip(
                subpath_label.nodes[1:end-1],
                subpath_label.nodes[2:end],
            )),
            current_time = current_time,
            current_charge = current_charge,
            load = (settings.use_load ? subpath_label.load : 0),
            served = served,
        )
        push!(p.subpaths, s)
        if length(charging_amounts) == 0 
            break
        end
        charging_amount = popfirst!(charging_amounts)
        prev_time = current_time
        prev_charge = current_charge
        time_diff = compute_charging_duration(
            settings.charging_function,
            current_charge,
            current_charge + charging_amount,
        )
        current_time = current_time + time_diff
        current_charge = current_charge + charging_amount
        @assert current_time <= data.T + TIME_CHARGE_TOL
        @assert current_charge <= data.B + TIME_CHARGE_TOL
        a = ChargingArc(
            node = current_node,
            time_start = prev_time,
            time_end = current_time,
            time_diff = time_diff,
            charge_start = prev_charge,
            charge_end = current_charge,
            charge_diff = charging_amount,
        )
        push!(p.charging_arcs, a)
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
    path_labels::Vector{Tuple{Float64, PPathLabel}},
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
    ::SubpathMonodirectional,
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

    start_time = time()

    cuts = prepare_cuts(λ, data.n_nodes)

    (timed_out, subpath_labels_time, subpath_labels) = generate_all_subpath_labels(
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
    subpath_labels_time = round(subpath_labels_time, digits = 3)
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{
                StatePair, 
                Vector{Tuple{Float64, Path}},
            }(),
            0, # n_negative_path_labels
            subpath_labels_time,
            0.0, # path_labels_time
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end

    (timed_out, path_labels_time, path_labels) = generate_all_path_labels(
        data,
        graph,
        subpath_labels,
        settings,
        cuts,
        ;
        pricing_exploration_method = pricing_exploration_method,
        time_limit = time_limit - (time() - start_time),
    )
    path_labels_time = round(path_labels_time, digits = 3)
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{
                StatePair, 
                Vector{Tuple{Float64, Path}},
            }(),
            0, # n_negative_path_labels
            subpath_labels_time,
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
        subpath_labels_time,
        path_labels_time,
        compute_min_reduced_costs(path_labels),
    )
end


# Bidirectional partial-path labeling (method "subpath_bidirectional"):
# subpaths are generated forward only, as above; partial paths are labeled
# forward from the start depots and backward from the end depots, then joined
# at a charging station. Linear charging only.

"""
    reverse_subpath_label(s::SubpathLabel, data, settings)

The label of subpath `s` traversed backwards, in reversed time `T - τ`: the
label that subpath labeling would give the reversed node sequence in the
instance with arc `(j, i)` carrying the cost, time and charge of arc `(i, j)`,
and time window `[T - β_i, T - α_i]` at each node `i`. Its earliest end time
and latest start time are those of `s` reflected; the ng-route sets that `s`
keeps forward (`ng_fset`) and backward (`ng_bset`) swap roles, and the visit
parities of the cuts are unchanged.
"""
function reverse_subpath_label(
    s::SubpathLabel,
    data::EVRPData,
    settings::ProblemSettings,
)
    if settings.use_time_windows
        time_end_earliest = data.T - s.time_start_latest
        time_start_latest = data.T - s.time_end_earliest
        # min(time_start_latest, time_end_earliest - time_taken) of the reversed subpath
        P = data.T - max(
            s.time_end_earliest,
            s.time_start_latest + s.time_taken,
        )
    else
        # time_end_earliest = time_taken, time_start_latest = T and P = 0 both ways
        time_end_earliest = s.time_end_earliest
        time_start_latest = s.time_start_latest
        P = s.P
    end
    return SubpathLabel(
        cost = s.cost,
        time_taken = s.time_taken,
        time_end_earliest = time_end_earliest,
        time_start_latest = time_start_latest,
        P = P,
        Q = s.Q,
        charge_taken = s.charge_taken,
        load = s.load,
        nodes = reverse(s.nodes),
        ng_fset = copy(s.ng_bset),
        ng_bset = copy(s.ng_fset),
        ng_residue = copy(s.ng_residue),
        cut_flabels = copy(s.cut_flabels),
        cut_blabels = copy(s.cut_blabels),
    )
end

"""
    reverse_all_subpath_labels(subpath_labels, data, settings)

The subpaths of `subpath_labels[start_node][end_node]` traversed backwards
(`reverse_subpath_label`), as `reversed[end_node][start_node]`, for every
pair of depots and charging stations (empty where there is no subpath).
"""
function reverse_all_subpath_labels(
    subpath_labels::Dict{
        Int,
        Dict{
            Int,
            Vector{SubpathLabel},
        },
    },
    data::EVRPData,
    settings::ProblemSettings,
)
    reversed_subpath_labels = Dict(
        end_node => Dict(
            starting_node => SubpathLabel[]
            for starting_node in data.N_depots_charging
        )
        for end_node in data.N_depots_charging
    )
    for (starting_node, labels) in pairs(subpath_labels)
        for end_node in data.N_depots_charging
            for s in labels[end_node]
                push!(
                    reversed_subpath_labels[end_node][starting_node],
                    reverse_subpath_label(s, data, settings),
                )
            end
        end
    end
    return reversed_subpath_labels
end

"""
    merge_ppath_labels(data, settings, cuts, fwd_labels, bwd_labels,
        time_threshold)

Join forward partial paths `fwd_labels[start_depot][l]` with backward partial
paths `bwd_labels[end_depot][l]` at charging stations `l`, into routes from a
start depot to an end depot. Backward labels are forward labels on reversed
subpaths (`reverse_all_subpath_labels`), in reversed time `T - τ`: a backward
label with `charge_end_max` c' can leave `l` forwards, with charge at least
`B - c'`, as late as `T - time_end_earliest`. The vehicle charges at `l`
between the two halves.

A forward label at a station is joined only if its earliest time exceeds
`time_threshold`: labels up to the threshold were extended, so each route is
joined once, at the first station past the threshold. Forward labels at
depots are complete routes, taken as they are.

Returns the minimum reduced cost of the routes from each start depot (at
most 0, the empty route), over all joined routes, and, for each forward
label, its cheapest route if that has negative reduced cost, as `(reduced
cost, nodes)`.
"""
function merge_ppath_labels(
    data::EVRPData,
    settings::ProblemSettings{LinearCharging},
    cuts::CutFamily,
    fwd_labels::Dict{Int, Dict{Int, Vector{PPathLabel}}},
    bwd_labels::Dict{Int, Dict{Int, Vector{PPathLabel}}},
    time_threshold::Float64,
)
    min_reduced_cost = Dict{Int, Float64}(o => 0.0 for o in keys(fwd_labels))
    routes = Tuple{Float64, Vector{Int}}[]
    for (o, fwd) in pairs(fwd_labels)
        # Labels at depots are complete routes, sorted by cost
        for d in data.N_depots
            for q in fwd[d]
                if q.cost ≥ 0
                    break
                end
                # the empty route at o
                if length(q.nodes) == 1
                    continue
                end
                min_reduced_cost[o] = min(min_reduced_cost[o], q.cost)
                if q.cost < -1e-3 * (length(q.nodes) - 1)
                    push!(routes, (q.cost, q.nodes))
                end
            end
        end

        for l in data.N_charging
            fwd_l = fwd[l]
            if isempty(fwd_l)
                continue
            end
            # lower bound on b.cost over the backward labels at l: buckets are
            # sorted by cost, and cuts only add to the cost
            min_completion_cost = minimum(
                (
                    first(bwd[l]).cost
                    for bwd in values(bwd_labels)
                        if !isempty(bwd[l])
                );
                init = Inf,
            )
            for q in fwd_l
                if q.cost + min_completion_cost ≥ 0
                    break
                end
                # labels up to the threshold were extended, and are joined further on
                if q.time_end_earliest ≤ time_threshold
                    continue
                end
                best_cost = 0.0
                best_b = nothing
                for bwd in values(bwd_labels)
                    for b in bwd[l]
                        cost = q.cost + b.cost
                        if cost ≥ best_cost
                            break
                        end
                        if (
                            settings.use_load
                            && q.load + b.load > data.C
                        )
                            continue
                        end
                        if check_bitvectors_intersect_except(q.ng_fset, b.ng_fset, l)
                            continue
                        end
                        cost += compute_concat_cut_cost(q, b, cuts)
                        if cost ≥ best_cost
                            continue
                        end
                        # charge at l from q.charge_end_max to B - b.charge_end_max
                        charging_duration = compute_charging_duration(
                            settings.charging_function,
                            q.charge_end_max,
                            data.B - b.charge_end_max,
                        )
                        if (
                            q.time_end_earliest + charging_duration + b.time_end_earliest
                            > data.T + TIME_CHARGE_TOL
                        )
                            continue
                        end
                        best_cost = cost
                        best_b = b
                    end
                end
                if !isnothing(best_b)
                    min_reduced_cost[o] = min(min_reduced_cost[o], best_cost)
                    n_arcs = length(q.nodes) + length(best_b.nodes) - 2
                    if best_cost < -1e-3 * n_arcs
                        push!(
                            routes,
                            (best_cost, append_copy(q.nodes, reverse(best_b.nodes), 2)),
                        )
                    end
                end
            end
        end
    end
    return (min_reduced_cost, routes)
end

"""
    replay_ppath(nodes, data, graph, modified_costs, settings,
        ng_neighborhoods, cuts)

The forward path label of the route `nodes`, built subpath by subpath, each
subpath arc by arc with `compute_new_subpath`, and appended with
`compute_new_path` at each charging station and at the end depot. Errors if
the route is infeasible.
"""
function replay_ppath(
    nodes::Vector{Int},
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    settings::ProblemSettings,
    ng_neighborhoods::BitMatrix,
    cuts::CutFamily,
)
    n_cuts = count_cuts(cuts)
    p = create_new_path_label(nodes[1], data; n_cuts = n_cuts)
    s = create_new_subpath_label(
        nodes[1], data;
        n_cuts = n_cuts, ng_neighborhoods = ng_neighborhoods,
    )
    for k in 2:length(nodes)
        (feasible, s) = compute_new_subpath(
            s,
            data, graph,
            modified_costs,
            nodes[k-1], nodes[k],
            settings, ng_neighborhoods, cuts,
        )
        if !feasible
            error("Route $nodes is infeasible at arc ($(nodes[k-1]), $(nodes[k])).")
        end
        if nodes[k] in data.N_customers
            continue
        end
        (feasible, p) = compute_new_path(
            p,
            data, graph,
            s.nodes[1], nodes[k],
            s,
            settings, cuts,
        )
        if !feasible
            error("Route $nodes is infeasible at subpath $(s.nodes).")
        end
        s = create_new_subpath_label(
            nodes[k], data;
            n_cuts = n_cuts, ng_neighborhoods = ng_neighborhoods,
        )
    end
    return p
end

"""
    solve_pricing_problem(::SubpathBidirectional, data, graph, settings, modified_costs, λ; ...)

Our subpath-based pricing with partial paths labeled from both ends, for
linear charging. Subpaths are generated forward, as for
`SubpathMonodirectional`. Forward partial paths from each start depot
(`get_start_depots`) are extended while their earliest time is at most the
midpoint T/2. Backward partial paths are forward partial paths on the
reversed subpaths
(`reverse_all_subpath_labels`), in reversed time `T - τ`, from every depot,
as `v_end` only bounds the routes ending at a depot from below. They are
extended while their earliest reversed time is at most T/2, and pruned with
the bounds of the reversed graph. They are joined by `merge_ppath_labels`,
and each route with negative reduced cost is rebuilt forward by
`replay_ppath`, which checks its feasibility and reduced cost.
"""
function solve_pricing_problem(
    ::SubpathBidirectional,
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

    cuts = prepare_cuts(λ, data.n_nodes)

    (timed_out, subpath_labels_time, subpath_labels) = generate_all_subpath_labels(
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
    subpath_labels_time = round(subpath_labels_time, digits = 3)
    if timed_out
        return PricingResult(
            true, # timed_out
            Dict{StatePair, Vector{Tuple{Float64, Path}}}(),
            0, # n_negative_path_labels
            subpath_labels_time,
            0.0, # path_labels_time
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end

    path_labels_start_time = time()
    # Midpoint of the planning horizon (depots have time windows [0, T])
    midpoint = data.T / 2
    fwd_labels = Dict{Int, Dict{Int, Vector{PPathLabel}}}()
    bwd_labels = Dict{Int, Dict{Int, Vector{PPathLabel}}}()
    for depot in get_start_depots(data)
        (timed_out, fwd_labels[depot]) = generate_path_labels_from_node(
            data, graph,
            subpath_labels,
            depot,
            settings, cuts,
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
        reversed_subpath_labels = reverse_all_subpath_labels(subpath_labels, data, settings)
        # Its min_t[i] bounds the time from a depot to node i
        reversed_graph = reverse_graph(graph, reverse_data(data))
        for depot in data.N_depots
            (timed_out, bwd_labels[depot]) = generate_path_labels_from_node(
                data, reversed_graph,
                reversed_subpath_labels,
                depot,
                settings, cuts,
                ;
                pricing_exploration_method = pricing_exploration_method,
                time_limit = time_limit - (time() - start_time),
                time_threshold = midpoint,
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
            subpath_labels_time,
            round(time() - path_labels_start_time, digits = 3),
            Dict{Int, Float64}(), # min_reduced_cost
        )
    end

    (min_reduced_cost, routes) = merge_ppath_labels(
        data, settings, cuts,
        fwd_labels, bwd_labels, midpoint,
    )
    path_labels_time = round(time() - path_labels_start_time, digits = 3)

    negative_path_labels = Tuple{Float64, PPathLabel}[]
    for (cost, nodes) in routes
        p = replay_ppath(
            nodes,
            data, graph,
            modified_costs,
            settings, ng_neighborhoods, cuts,
        )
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
    generated_paths = get_paths_from_negative_path_labels(
        data, graph, settings,
        negative_path_labels,
    )

    return PricingResult(
        false, # timed_out
        generated_paths,
        length(negative_path_labels),
        subpath_labels_time,
        path_labels_time,
        min_reduced_cost,
    )
end

function solve_pricing_problem(
    ::SubpathBidirectional,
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
    throw(ArgumentError(
        "Method \"subpath_bidirectional\" supports only linear charging, "
        * "got $(typeof(settings.charging_function))."
    ))
end
