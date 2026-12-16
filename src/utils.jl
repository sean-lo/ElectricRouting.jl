using DataStructures
using Random
using Printf
using Graphs
using Accessors: setproperties
using Plots

abstract type Label end

"""
Tolerance for comparisons of time and charge. These are `Float64` in paths,
path labels and benchmark labels because charging durations and amounts under a nonlinear charging
function are not integers. With linear charging and integer data they stay
integral, so the tolerance changes no result there.
"""
const TIME_CHARGE_TOL = 1e-6

"`(node, time, charge)` at the start or end of a (partial) path or subpath."
const State = Tuple{Int, Float64, Float64}
"`(start state, end state)` of a path; the key of column collections in the master problem."
const StatePair = Tuple{State, State}

Base.@kwdef mutable struct Subpath
    n_customers::Int
    starting_node::Int
    starting_time::Float64
    starting_charge::Float64
    current_node::Int = starting_node
    arcs::Vector{NTuple{2, Int}} = NTuple{2, Int}[]
    current_time::Float64 = starting_time
    current_charge::Float64 = starting_charge
    load::Int = 0
    served::Vector{Int} = zeros(Int, n_customers)
    artificial::Bool = false
end

Base.copy(s::Subpath) = Subpath(
    n_customers = s.n_customers,
    starting_node = s.starting_node,
    starting_time = s.starting_time,
    starting_charge = s.starting_charge,
    current_node = s.current_node,
    arcs = copy(s.arcs),
    current_time = s.current_time,
    current_charge = s.current_charge,
    load = s.load,
    served = copy(s.served),
    artificial = s.artificial,
)

Base.show(io::IO, s::Subpath) = begin
    if s.artificial
        message = """Subpath (artificial):
        """
    else
        message = """Subpath:
        """
    end
    message = message * """
    ($(s.starting_node), $(s.starting_time), $(s.starting_charge)) -> ($(s.current_node), $(s.current_time), $(s.current_charge))
    arcs:           $(s.arcs)
    served:         $(s.served)
    load:           $(s.load)
    """
    print(io, message)
end

Base.isequal(s1::Subpath, s2::Subpath) = begin 
    (
        s1.n_customers == s2.n_customers
        && s1.starting_node == s2.starting_node
        && s1.starting_time == s2.starting_time
        && s1.starting_charge == s2.starting_charge
        && s1.current_node == s2.current_node
        && s1.arcs == s2.arcs
        && s1.current_time == s2.current_time
        && s1.current_charge == s2.current_charge
        && s1.load == s2.load
        && s1.served == s2.served
        && s1.artificial == s2.artificial
    )
end

Base.@kwdef struct ChargingArc
    node::Int
    time_start::Float64
    time_end::Float64
    time_diff::Float64
    charge_start::Float64
    charge_end::Float64
    charge_diff::Float64
end

Base.isequal(a1::ChargingArc, a2::ChargingArc) = (
    a1.node == a2.node
    && a1.time_start == a2.time_start
    && a1.time_end == a2.time_end
    && a1.time_diff == a2.time_diff
    && a1.charge_start == a2.charge_start
    && a1.charge_end == a2.charge_end
    && a1.charge_diff == a2.charge_diff
)

Base.copy(a::ChargingArc) = ChargingArc(
    node = a.node,
    time_start = a.time_start,
    time_end = a.time_end,
    time_diff = a.time_diff,
    charge_start = a.charge_start,
    charge_end = a.charge_end,
    charge_diff = a.charge_diff,
)

Base.@kwdef mutable struct Path
    subpaths::Vector{Subpath}
    charging_arcs::Vector{ChargingArc}
    served::Vector{Int} = sum(s.served for s in subpaths)
    load::Int = sum(s.load for s in subpaths)
    arcs::Vector{NTuple{2, Int}} = vcat([s.arcs for s in subpaths]...)
    artificial::Bool = false
end

Base.isequal(p1::Path, p2::Path) = (
    all(isequal(s1, s2) for (s1, s2) in zip(p1.subpaths, p2.subpaths))
    && all(isequal(a1, a2) for (a1, a2) in zip(p1.charging_arcs, p2.charging_arcs))
    && p1.served == p2.served
    && p1.load == p2.load
    && p1.arcs == p2.arcs
    && p1.artificial == p2.artificial
)

Base.copy(p::Path) = Path(
    subpaths = [copy(s) for s in p.subpaths],
    charging_arcs = [copy(a) for a in p.charging_arcs],
    served = copy(p.served),
    load = copy(p.load),
    arcs = copy(p.arcs),
    artificial = p.artificial,
)

function get_nodes(
    p::Path,
)
    return vcat(
        [a[1] for a in p.arcs],
        [p.arcs[end][2]]
    )
end

struct EVRPData
    n_depots::Int
    n_customers::Int
    n_vehicles::Int
    n_charging::Int
    n_depots_charging::Int
    n_nodes::Int
    N_customers::UnitRange{Int}
    N_depots::UnitRange{Int}
    N_vehicles::UnitRange{Int}
    N_charging::UnitRange{Int}
    N_depots_charging::UnitRange{Int}
    N_nodes::UnitRange{Int}
    node_labels::Dict{Int, String}
    depot_pattern::String
    customer_pattern::String
    charging_pattern::String
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
    customer_coords::Array{Float64, 2}
    depot_coords::Array{Float64, 2}
    charging_coords::Array{Float64, 2}
    coords::Array{Float64, 2}
    distances::Array{Float64, 2}
    V::Dict{Int, Vector{Int}}
    v_start::Dict{Int, Int}
    v_end::Dict{Int, Int}
    c::Array{Int, 2}
    t::Array{Int, 2}
    q::Array{Int, 2}
    d::Vector{Int}
    C::Int
    T::Int
    α::Vector{Int}
    β::Vector{Int}
    inverse_refueling_rate::Float64
    B::Int
    travel_cost_coeff::Int
end

"""
    EVRPData(data::EVRPData; c, t, q, α, β)

A copy of `data` with the cost, travel time and charge matrices and the time
windows replaced (each defaults to the one in `data`); all other fields are
shared with `data`. Used for relaxed time windows and the reversed instance.
"""
function EVRPData(
    data::EVRPData,
    ;
    c::Matrix{Int} = data.c,
    t::Matrix{Int} = data.t,
    q::Matrix{Int} = data.q,
    α::Vector{Int} = data.α,
    β::Vector{Int} = data.β,
)
    return EVRPData(
        data.n_depots,
        data.n_customers,
        data.n_vehicles,
        data.n_charging,
        data.n_depots_charging,
        data.n_nodes,
        data.N_customers,
        data.N_depots,
        data.N_vehicles,
        data.N_charging,
        data.N_depots_charging,
        data.N_nodes,
        data.node_labels,
        data.depot_pattern,
        data.customer_pattern,
        data.charging_pattern,
        data.xmin,
        data.xmax,
        data.ymin,
        data.ymax,
        data.customer_coords,
        data.depot_coords,
        data.charging_coords,
        data.coords,
        data.distances,
        data.V,
        data.v_start,
        data.v_end,
        c,
        t,
        q,
        data.d,
        data.C,
        data.T,
        α,
        β,
        data.inverse_refueling_rate,
        data.B,
        data.travel_cost_coeff,
    )
end

"""
    get_start_depots(data::EVRPData)

The depots where at least one vehicle starts (`v_start > 0`). The master
fixes the routes from any other depot to 0, so only these depots start
routes in pricing.
"""
get_start_depots(data::EVRPData) = [d for d in data.N_depots if get(data.v_start, d, 0) > 0]

"""
    assign_vehicles(v_start::Dict{Int, Int})

The vehicles starting at each depot, numbered consecutively in depot order:
with `v_start = Dict(17 => 2, 18 => 0, 19 => 3)` this is
`Dict(17 => [1, 2], 18 => [], 19 => [3, 4, 5])`.
"""
function assign_vehicles(v_start::Dict{Int, Int})
    V = Dict{Int, Vector{Int}}()
    nv = 0
    for depot in sort(collect(keys(v_start)))
        V[depot] = collect(nv+1:nv+v_start[depot])
        nv += v_start[depot]
    end
    return V
end

"""
    scale_vehicle_starts(v_start::Dict{Int, Int}, n_vehicles::Int)

Spreads `n_vehicles` over the depots in proportion to `v_start`, rounding by
largest remainder (ties go to the lower-numbered depot). A depot with no
vehicles in `v_start` gets none.
"""
function scale_vehicle_starts(v_start::Dict{Int, Int}, n_vehicles::Int)
    total = sum(values(v_start))
    if total ≤ 0
        error("v_start has no vehicles to scale")
    end
    if total == n_vehicles
        return copy(v_start)
    end
    depots = sort(collect(keys(v_start)))
    quotas = [v_start[depot] * n_vehicles / total for depot in depots]
    counts = floor.(Int, quotas)
    # Hand the vehicles left over to the largest remainders
    order = sortperm(quotas .- counts, rev = true)  # stable, so ties keep depot order
    for k in order[1:n_vehicles-sum(counts)]
        counts[k] += 1
    end
    return Dict(depots .=> counts)
end

"""
    set_vehicles(data::EVRPData; v_start, v_end = data.v_end)

A copy of `data` with `v_start[n]` vehicles starting at depot `n` and at least
`v_end[n]` ending there. The number of vehicles becomes `sum(v_start)`, and the
vehicles are renumbered by [`assign_vehicles`](@ref). Each of `v_start` and
`v_end` is either a `Dict` from depot node to count (a depot left out gets 0)
or a vector of counts in the order of `data.N_depots` (D1, D2, ...).

The load capacity `C` is scaled by the old over the new number of vehicles,
rounded up, so that the fleet's total capacity does not drop.

Errors if no vehicle starts or if the `v_end` requirements need more vehicles
than start. Build the graph from the returned data, not from `data`.
"""
function set_vehicles(
    data::EVRPData,
    ;
    v_start::Union{AbstractDict{Int, Int}, AbstractVector{Int}},
    v_end::Union{AbstractDict{Int, Int}, AbstractVector{Int}} = data.v_end,
)
    v_start = build_depot_counts(data, v_start)
    v_end = build_depot_counts(data, v_end)
    n_vehicles = sum(values(v_start))
    if n_vehicles ≤ 0
        error("v_start has no vehicles")
    end
    if sum(values(v_end)) > n_vehicles
        error(
            "v_end requires $(sum(values(v_end))) vehicles to end at depots, " *
            "but only $n_vehicles start"
        )
    end
    return setproperties(data, (
        n_vehicles = n_vehicles,
        N_vehicles = 1:n_vehicles,
        V = assign_vehicles(v_start),
        v_start = v_start,
        v_end = v_end,
        C = cld(data.C * data.n_vehicles, n_vehicles),
    ))
end

"""
    set_n_vehicles(data::EVRPData, n_vehicles::Int)

A copy of `data` with `n_vehicles` vehicles, spread over the depots in
proportion to `data.v_start` (see [`scale_vehicle_starts`](@ref)). `v_end` is
kept, and the load capacity is scaled as in [`set_vehicles`](@ref). Errors if
fewer than `sum(data.v_end)` vehicles would remain.
"""
function set_n_vehicles(data::EVRPData, n_vehicles::Int)
    return set_vehicles(data; v_start = scale_vehicle_starts(data.v_start, n_vehicles))
end

"""
    build_depot_counts(data::EVRPData, counts)

`counts` as a `Dict` from each depot node of `data` to a nonnegative count.
`counts` is either a `Dict` keyed by depot node (a depot left out gets 0) or
a vector of counts in the order of `data.N_depots`.
"""
function build_depot_counts(data::EVRPData, counts::AbstractDict{Int, Int})
    extra = setdiff(keys(counts), data.N_depots)
    if !isempty(extra)
        error("not depots: $(sort(collect(extra))); depots are $(data.N_depots)")
    end
    return build_depot_counts(data, [get(counts, depot, 0) for depot in data.N_depots])
end

function build_depot_counts(data::EVRPData, counts::AbstractVector{Int})
    if length(counts) != data.n_depots
        error("got $(length(counts)) counts for $(data.n_depots) depots")
    end
    if !all(>=(0), counts)
        error("vehicle counts must be nonnegative, got $counts")
    end
    return Dict{Int, Int}(data.N_depots .=> counts)
end

"""
    relax_time_windows(data::EVRPData)

A copy of `data` in which every node has the time window [0, T], as used when
time windows are ignored (`use_time_windows = false`).
"""
relax_time_windows(data::EVRPData) = EVRPData(
    data;
    α = zeros(Int, data.n_nodes),
    β = fill(data.T, data.n_nodes),
)

"""
    reverse_data(data::EVRPData)

The reversed instance used for backward labeling (Desaulniers et al. 2016,
Section 4.1.2): arc `(j, i)` of the reversed instance has the cost, travel
time and charge of arc `(i, j)` of `data`, and the time window `[α_i, β_i]`
of each node becomes `[-β_i, -α_i]`. With partial recharges, a route is
feasible in `data` if and only if its reverse is feasible in the reversed
instance, with the same cost.
"""
reverse_data(data::EVRPData) = EVRPData(
    data;
    c = permutedims(data.c),
    t = permutedims(data.t),
    q = permutedims(data.q),
    α = -data.β,
    β = -data.α,
)

"""
    EVRPGraph(G, A, min_t, min_q)

The arcs that pricing may use, as a directed graph `G` and as the arc set `A`,
with lower bounds used for pruning (see `compute_return_bounds`): `min_t[i]`
on the time still needed after node `i` to reach a depot, and `min_q[i]` on
the charge still needed to reach a depot or charging station. Instance data
(costs, times, charge, time windows, node sets) lives in `EVRPData`.
"""
struct EVRPGraph
    G::SimpleDiGraph{Int}
    A::Set{Tuple{Int, Int}}
    min_t::Vector{Float64}
    min_q::Vector{Float64}
end

"""
    ProblemSettings(; use_load = false, use_time_windows = false,
        charging_function = LinearCharging())

Constraints and charging model of the routing problem being solved. Passed
unchanged through column generation, pricing and conversion of labels to
paths. The charging model is the type of `charging_function`:
`LinearCharging()` or a `PiecewiseLinearIncreasingConcaveFunction`. Both are
defined in nonlinear_charging.jl; the struct is parametric in that type so
that this file does not depend on nonlinear_charging.jl.
"""
Base.@kwdef struct ProblemSettings{F}
    use_load::Bool = false
    use_time_windows::Bool = false
    charging_function::F = LinearCharging()
end

"""
    PricingMethod

How the pricing problem builds paths: `SubpathStitching()` (ours, method
`"subpath"`), `Monodirectional()` or `Bidirectional()` path-based labeling
(methods `"monodirectional"` and `"bidirectional"`). Together with the
charging model in `ProblemSettings` it determines the algorithm: path-based
labeling follows Desaulniers et al. (2016) for linear charging and Nafstad,
Desaulniers & Stålhane (2025) for nonlinear charging.
"""
abstract type PricingMethod end
struct SubpathStitching <: PricingMethod end
struct Monodirectional <: PricingMethod end
struct Bidirectional <: PricingMethod end

"""
    PricingResult

Output of one call to `solve_pricing_problem`: whether it timed out, the
generated paths with negative reduced cost (keyed by their start and end
states), the number of negative-reduced-cost path labels, the time spent
generating subpath labels (0 for path-based labeling) and path labels, and
the minimum reduced cost of the routes from each start depot (see
`compute_min_reduced_costs`; empty if timed out).
"""
struct PricingResult
    timed_out::Bool
    paths::Dict{
        StatePair,
        Vector{Tuple{Float64, Path}},
    }
    n_negative_path_labels::Int
    subpath_labels_time::Float64
    path_labels_time::Float64
    min_reduced_cost::Dict{Int, Float64}
end

"""
    compute_min_reduced_costs(all_path_labels)

Minimum reduced cost of the routes from each start depot, given the
nondominated path labels `all_path_labels[start_depot][end_depot]` at the
end of labeling (each sorted by reduced cost, cut duals included). The
empty route at a start depot is among the labels, with reduced cost 0, so
the minimum is at most 0 at depots where it is kept.
"""
function compute_min_reduced_costs(
    all_path_labels::Dict{Int, Dict{Int, Vector{L}}},
) where {L <: Label}
    return Dict{Int, Float64}(
        start_depot => minimum(
            (first(bucket).cost for bucket in values(labels) if !isempty(bucket));
            init = Inf,
        )
        for (start_depot, labels) in pairs(all_path_labels)
    )
end

"""
    ExplorationMethod

Order in which labeling explores unexplored labels: `BestFirst()` keeps them
in a sorted set, `BreadthFirst()` in a first-in-first-out queue.
"""
abstract type ExplorationMethod end
struct BestFirst <: ExplorationMethod end
struct BreadthFirst <: ExplorationMethod end

"""
    CGOptions(; kwargs...)

Algorithm settings for column generation: pricing method and exploration
order, heuristic pricing on pruned graphs, initial ng-route neighborhoods and
their adaptive growth, 2-path cuts, subset-row cuts, logging and the
iteration limit.

`ngroute_neighborhood_size` is the number of customers in the ng-neighborhood
of each customer (`nothing`: ⌈√(number of customers)⌉, set by
`compute_ngroute_neighborhoods(data, options)`), and
`ngroute_neighborhood_charging_size` the number of nearest customers in that
of each charging station.

2-path cuts (`use_two_path_cuts`) are separated on vertex sets of at most
`max_two_path_set_size` customers and stations, adding at most
`max_two_path_cuts` per round (see two_path_cuts.jl).
"""
Base.@kwdef struct CGOptions
    pricing_method::PricingMethod = SubpathStitching()
    pricing_exploration_method::ExplorationMethod = BestFirst()
    use_pruned_graph::Bool = true
    prune_graph_outdegree_sequence::Vector{Int} = [3, 8]
    ngroute_neighborhood_size::Union{Int, Nothing} = nothing
    ngroute_neighborhood_charging_size::Int = 1
    use_adaptive_ngroute::Bool = true
    use_two_path_cuts::Bool = false
    max_two_path_set_size::Int = 10
    max_two_path_cuts::Int = 20
    use_SR3_cuts::Bool = true
    max_SR3_cuts::Int = 5
    randomize_cuts::Bool = false
    verbose::Bool = true
    max_iters::Float64 = Inf
end

function add_message!(
    printlist::Vector{String}, 
    message::String, 
    verbose::Bool,
)
    push!(printlist, message)
    if verbose
        print(message)
    end
end

function compute_subpath_cost(
    data::EVRPData,
    s::Subpath,
    M::Int = Int(1e10),
    ;
)
    if s.artificial 
        return M
    elseif length(s.arcs) == 0
        return 0
    end

    travel_cost = data.travel_cost_coeff * sum(
        data.c[a...] for a in s.arcs
    )
    return travel_cost
end

function compute_path_cost(
    data::EVRPData,
    p::Path,
    M::Int = Int(1e10),
    ;
    verbose::Bool = false,
)
    subpath_costs = (
        length(p.subpaths) > 0
        ? sum(compute_subpath_cost(data, s, M) for s in p.subpaths)
        : 0
    )
    if verbose
        @printf("Subpath costs: \t\t%11.3f\n", subpath_costs)
    end
    
    return subpath_costs
end

"""
    compute_return_bounds(G, data)

Lower bounds used by pricing to prune labels on the arcs of `G`:
`min_t[i]`, the shortest travel time from node `i` to a depot, and
`min_q[i]`, the least charge needed from node `i` to reach a depot or
charging station (where a subpath ends). Computed by Dijkstra on the
reversed graph, so they hold for asymmetric data and for any arc set. A node
from which no such node can be reached gets `Inf`, so that labels there are
pruned.
"""
function compute_return_bounds(G::SimpleDiGraph{Int}, data::EVRPData)
    G_reverse = reverse(G)
    min_t = dijkstra_shortest_paths(
        G_reverse,
        collect(data.N_depots),
        permutedims(Float64.(data.t)),
    ).dists
    min_q = dijkstra_shortest_paths(
        G_reverse,
        collect(data.N_depots_charging),
        permutedims(Float64.(data.q)),
    ).dists
    return (min_t, min_q)
end

"""
    reverse_graph(graph::EVRPGraph, reversed_data::EVRPData)

The graph of the reversed instance `reversed_data = reverse_data(data)`: every
arc of `graph` reversed, with pruning bounds recomputed for the reversed
instance.
"""
function reverse_graph(graph::EVRPGraph, reversed_data::EVRPData)
    G = reverse(graph.G)
    A = Set{Tuple{Int, Int}}((j, i) for (i, j) in graph.A)
    return EVRPGraph(G, A, compute_return_bounds(G, reversed_data)...)
end

function generate_graph_from_data(
    data::EVRPData,
    ;
    sparse::Bool = false,
    sparse_prob::String = "linear",
    sparse_linear_max_q::Float64 = 2.0 * Float64(data.B),
    sparse_linear_min_q::Float64 = Float64(minimum(data.q)),
)

    tc_depot = vec(minimum(data.t[:,data.N_depots], dims = 2))
    cc_depot_charging = vec(minimum(data.q[:,data.N_depots_charging], dims = 2))

    A = Set{Tuple{Int, Int}}()
    Random.seed!(0)
    for i in data.N_nodes, j in data.N_nodes
        if (
            i == j
            && !(i in data.N_depots)
        )
            continue
        end
        min_charge = data.q[i,j]
        min_time = data.t[i,j]
        if i in data.N_customers
            min_charge += cc_depot_charging[i]
            min_time += tc_depot[i]
        elseif i in data.N_charging
            min_time += tc_depot[i]
        end
        if j in data.N_customers
            min_charge += cc_depot_charging[j]
            min_time += tc_depot[j]
        elseif j in data.N_charging
            min_time += tc_depot[j]
        end
        if (
            min_charge > data.B
            || min_time > data.T
        )
            continue
        end
        if sparse
            threshold_prob = (
                (sparse_linear_max_q - data.q[i,j])
                / (sparse_linear_max_q - sparse_linear_min_q)
            )
            if rand() < threshold_prob
                push!(A, (i, j))
            elseif !(
                i in data.N_customers
                || j in data.N_customers
            )
                push!(A, (i, j))
            end
        else
            if (
                min_time == 0
                || min_charge == 0
            )
                continue
            end
            push!(A, (i, j))
        end
    end

    G = SimpleDiGraph{Int}(data.n_nodes)
    for (i, j) in A
        add_edge!(G, i, j)
    end

    return EVRPGraph(G, A, compute_return_bounds(G, data)...)

end

function create_pruned_edges(
    data::EVRPData,
    k::Int,
    modified_costs::Matrix{Float64},
)
    A = Set{Tuple{Int, Int}}()
    # 1. include self-loops in depots
    union!(A, [(i, i) for i in data.N_depots])
    # 2. include all nodes incoming and outgoing from depots
    union!(A, [(i, j) for i in data.N_depots for j in data.N_nodes])
    union!(A, [(i, j) for i in data.N_nodes for j in data.N_depots])
    # 3. at customers and charging stations, include edges to and from nearest k customers based on modified costs
    N_customers_charging = union(data.N_customers, data.N_charging)
    for node in N_customers_charging
        # sortperm gives positions in N_customers_charging, not node indices
        closest_positions = sortperm(modified_costs[node, N_customers_charging])[1:k+1]
        closest_nodes = N_customers_charging[closest_positions]
        union!(A, [(node, i) for i in closest_nodes])
        closest_positions = sortperm(modified_costs[N_customers_charging, node])[1:k+1]
        closest_nodes = N_customers_charging[closest_positions]
        union!(A, [(i, node) for i in closest_nodes])
    end

    return A
end

function prune_graph(
    data::EVRPData,
    graph::EVRPGraph,
    modified_costs::Matrix{Float64},
    ;
    k::Int = 5,
)
    # Keep only arcs of the full graph, which excludes infeasible arcs
    A = intersect(create_pruned_edges(data, k, modified_costs), graph.A)

    G = SimpleDiGraph{Int}(data.n_nodes)
    for (i, j) in A
        add_edge!(G, i, j)
    end

    return EVRPGraph(G, A, compute_return_bounds(G, data)...)
end

function compute_ngroute_neighborhoods(
    data::EVRPData,
    ngroute_neighborhood_size::Int,
    ngroute_neighborhood_charging_size::Int,
    ;
)
    """
    neighborhoods[i,j] == 1 iff node i is in the ng-neighborhood of node j 
    """
    if !(1 ≤ ngroute_neighborhood_size ≤ data.n_customers)
        error()
    end
    if !(0 ≤ ngroute_neighborhood_charging_size ≤ data.n_customers)
        error()
    end
    neighborhoods = falses(data.n_nodes, data.n_nodes)
    for i in data.N_customers
        customers_by_distance = sortperm(data.c[i, data.N_customers])
        neighborhoods[customers_by_distance[1:ngroute_neighborhood_size], i] .= true
        # do not include any charging stations / depots in the neighborhoods of customers,
        # since there is no limit on repeat visits to charging stations / depots
    end
    for i in data.N_depots
        # Include itself
        neighborhoods[i,i] = true
    end
    for i in data.N_charging
        neighborhoods[i,i] = true
        customers_by_distance = sortperm(data.c[i, data.N_customers])
        neighborhoods[
            customers_by_distance[1:ngroute_neighborhood_charging_size],
            i,
        ] .= true
    end
    return neighborhoods
end

"""
    get_customer_ngroute_neighborhood_size(data, options::CGOptions)

`options.ngroute_neighborhood_size`, or ⌈√(number of customers)⌉ if it is
`nothing`.
"""
get_customer_ngroute_neighborhood_size(data::EVRPData, options::CGOptions) = something(
    options.ngroute_neighborhood_size, Int(ceil(sqrt(data.n_customers))),
)

"""
    compute_ngroute_neighborhoods(data, options::CGOptions)

The initial ng-neighborhoods given by `options`: see
`get_customer_ngroute_neighborhood_size` and
`options.ngroute_neighborhood_charging_size`.
"""
function compute_ngroute_neighborhoods(data::EVRPData, options::CGOptions)
    return compute_ngroute_neighborhoods(
        data,
        get_customer_ngroute_neighborhood_size(data, options),
        options.ngroute_neighborhood_charging_size,
    )
end

function update_ngroute_fset!(
    l::Label,
    next_node::Int,
    neighborhoods::BitMatrix,
)
    l.ng_fset .&= neighborhoods[:, next_node]
    l.ng_fset[next_node] = true
    return
end

function update_ngroute_bset!(
    l::Label,
    next_node::Int,
)
    if l.ng_residue[next_node]
        l.ng_bset[next_node] = true
    end
    return
end

function update_ngroute_residue!(
    l::Label,
    next_node::Int,
    neighborhoods::BitMatrix,
)
    l.ng_residue .&= neighborhoods[:, next_node]
    return
end

"""
    sum_over_set_bits(vals, op, a::BitVector, b::BitVector)

Sum of `vals[i]` over the indices `i` whose bit is set in `op(a, b)`, a
bitwise operation applied chunk by chunk (e.g. `&`), in increasing order of
`i` and without allocating. `op` must map two zero bits to zero.
"""
@inline function sum_over_set_bits(
    vals::Vector{Float64},
    op::F,
    a::BitVector,
    b::BitVector,
) where {F}
    total = 0.0
    a_chunks = a.chunks
    b_chunks = b.chunks
    @inbounds for k in eachindex(a_chunks)
        w = op(a_chunks[k], b_chunks[k])
        while w != 0
            total += vals[64 * (k - 1) + trailing_zeros(w) + 1]
            w &= w - 1
        end
    end
    return total
end

function update_SR3_cost!(
    l::Label, # BPathLabel or SubpathLabel
    next_node::Int,
    λvals::Vector{Float64},
    λcust::BitMatrix,
)
    # λvals over the cuts with an odd count so far that contain next_node
    total = 0.0
    @inbounds for c in eachindex(λvals)
        if (
            l.cut_flabels[c]
            && λcust[c, next_node]
        )
            total += λvals[c]
        end
    end
    l.cost -= total
    return
end

function update_SR3_cut_flabels!(
    l::Label,
    next_node::Int,
    λcust::BitMatrix,
)
    @inbounds for c in eachindex(l.cut_flabels)
        if λcust[c, next_node]
            l.cut_flabels[c] = !l.cut_flabels[c]
        end
    end
    return
end

function compute_arc_modified_costs(
    data::EVRPData,
    κ::Dict{Int, Float64},
    μ::Dict{Int, Float64},
    ν::Vector{Float64},
    ;
)
    modified_costs = data.travel_cost_coeff * Float64.(copy(data.c))
    for j in data.N_customers
        modified_costs[:,j] .-= ν[j]
    end
    for i in data.N_depots
        modified_costs[i,:] .-= κ[i]
        modified_costs[:,i] .-= μ[i]
    end

    return modified_costs
end


"""
    CutFamily

Subset-row cut duals as seen by pricing: `NoCuts()` when no cuts are active,
`SR3Cuts(vals, cust)` for subset-row inequalities on customer triples, where
`vals[c]` is the dual of cut `c` and `cust[c, i]` marks node `i` in cut `c`.
Labeling functions dispatch on it, so each labeling loop is compiled for the
cut family in use.
"""
abstract type CutFamily end
struct NoCuts <: CutFamily end
struct SR3Cuts <: CutFamily
    vals::Vector{Float64}
    cust::BitMatrix
end

count_cuts(::NoCuts) = 0
count_cuts(cuts::SR3Cuts) = length(cuts.vals)

function prepare_cuts(
    λ::Dict{NTuple{3, Int}, Float64},
    n_nodes::Int,
)
    if isempty(λ)
        return NoCuts()
    end
    vals = collect(values(λ))
    cust = falses(length(λ), n_nodes)
    for (i, S) in enumerate(keys(λ))
        cust[i, collect(S)] .= true
    end
    return SR3Cuts(vals, cust)
end

"""
    update_cut_labels!(l::Label, next_node, cuts)

Update the cut state and reduced cost of label `l` when it is extended to
`next_node`.
"""
update_cut_labels!(l::Label, next_node::Int, ::NoCuts) = nothing

function update_cut_labels!(
    l::Label,
    next_node::Int,
    cuts::SR3Cuts,
)
    ## IMPORTANT: update cost before flabels
    ## since flabels affect cost
    update_SR3_cost!(l, next_node, cuts.vals, cuts.cust)
    update_SR3_cut_flabels!(l, next_node, cuts.cust)
    return
end

"""
    compute_concat_cut_cost(l1::Label, l2::Label, cuts)

Change in reduced cost from the cut duals when two partial paths with
disjoint visits, with cut states `l1` and `l2`, are joined: each SR3 cut
with an odd count of visits in both halves gets one more multiple of its
dual than the halves paid. It is added to `l1.cost + l2.cost`, and is never
negative (SR3 duals are nonpositive).
"""
compute_concat_cut_cost(::Label, ::Label, ::NoCuts) = 0.0

compute_concat_cut_cost(l1::Label, l2::Label, cuts::SR3Cuts) = -sum_over_set_bits(
    cuts.vals, &, l1.cut_flabels, l2.cut_flabels,
)

"""
    check_cost_dominates(l1::Label, l2::Label, cuts)

Reduced-cost part of the dominance test: whether `l1`'s reduced cost, plus the
largest cut duals it may still have to pay that `l2` does not, is at most
`l2`'s.
"""
check_cost_dominates(l1::Label, l2::Label, ::NoCuts) = l1.cost ≤ l2.cost

function check_cost_dominates(
    l1::Label,
    l2::Label,
    cuts::SR3Cuts,
)
    # cuts.vals over the cuts where l1 has an odd count and l2 an even one
    return l1.cost - l2.cost ≤ sum_over_set_bits(
        cuts.vals,
        (x::UInt64, y::UInt64) -> x & ~y,
        l1.cut_flabels,
        l2.cut_flabels,
    )
end

"""
    push_copy(v, x)

A copy of `v` with `x` appended, allocated once at its final length (unlike
`push!(copy(v), x)`, which reallocates to grow the copy).
"""
function push_copy(v::Vector{T}, x::Any) where {T}
    w = Vector{T}(undef, length(v) + 1)
    copyto!(w, v)
    w[end] = x
    return w
end

"""
    append_copy(v, w, start)

A copy of `v` followed by `w[start:end]`, allocated once at its final length.
"""
function append_copy(v::Vector{T}, w::Vector, start::Int) where {T}
    n = length(v)
    m = length(w) - start + 1
    u = Vector{T}(undef, n + m)
    copyto!(u, 1, v, 1, n)
    copyto!(u, n + 1, w, start, m)
    return u
end

function check_bitvector_dominates(
    v1::BitVector,
    v2::BitVector,
) 
    """
    Returns true if v2[i] is true (i.e. = 1) whenever v1[i] is true,
    and false otherwise.
    """
    for i in eachindex(v1)
        if (
            v1[i]
            && !v2[i]
        )
            return false
        end
    end
    return true
end

"""
    check_bitvectors_intersect(a::BitVector, b::BitVector)

Whether `a` and `b` have a set bit in common, tested chunk by chunk without
allocating.
"""
@inline function check_bitvectors_intersect(a::BitVector, b::BitVector)
    a_chunks = a.chunks
    b_chunks = b.chunks
    @inbounds for k in eachindex(a_chunks)
        if a_chunks[k] & b_chunks[k] != 0
            return true
        end
    end
    return false
end

"""
    add_label_to_collection!(collection, label, dominates)

Add `label` to `collection`, the nondominated labels at one node sorted by
`get_label_priority_key` (so by reduced cost first), unless a label in it
dominates `label`; remove the labels that `label` dominates, marking them `dominated`.
Return whether `label` was added. `dominates(l1, l2)` is the dominance test of
the labeling algorithm.

Labels cheaper than `label` are only tested for dominating it; the others,
including those of equal cost, are only tested for being dominated by it.
"""
function add_label_to_collection!(
    collection::Vector{L},
    label::L,
    dominates::F,
) where {L <: Label, F}
    n_kept = 0  # labels kept so far, moved to the front of collection
    for label2 in collection
        if label.cost > label2.cost
            # label2 is cheaper: it may dominate label, not the reverse
            if dominates(label2, label)
                return false
            end
            keep = true
        else
            # label2 costs at least as much: label may dominate it
            keep = !dominates(label, label2)
            if !keep
                label2.dominated = true
            end
        end
        if keep
            n_kept += 1
            collection[n_kept] = label2
        end
    end
    resize!(collection, n_kept)
    insert!(
        collection,
        searchsortedfirst(collection, label; by = get_label_priority_key),
        label,
    )
    return true
end

"""
    initialize_unexplored_states(exploration_method, K, L)

The queue of labels of type `L` still to be extended. `BestFirst()` pops the
label with the smallest key `get_label_priority_key(label)`, of type `K`;
`BreadthFirst()` pops labels in the order they were pushed.
"""
function initialize_unexplored_states(
    ::BestFirst,
    ::Type{K},
    ::Type{L},
) where {K <: Tuple, L <: Label}
    return BinaryHeap{Tuple{K, L}}(Base.By(first))
end

function initialize_unexplored_states(
    ::BreadthFirst,
    ::Type{K},
    ::Type{L},
) where {K <: Tuple, L <: Label}
    return L[]
end

pop_unexplored_label!(unexplored_states::BinaryHeap) = last(pop!(unexplored_states))
pop_unexplored_label!(unexplored_states::Vector{<:Label}) = popfirst!(unexplored_states)

function push_unexplored_label!(unexplored_states::BinaryHeap, label::Label)
    return push!(unexplored_states, (get_label_priority_key(label), label))
end

function push_unexplored_label!(
    unexplored_states::Vector{L},
    label::L,
) where {L <: Label}
    return push!(unexplored_states, label)
end

"""
    LabelExtension

The algorithm-specific part of a labeling algorithm run by `run_label_setting!`.
A concrete subtype holds what extending a label needs (data, graph, costs,
settings, cuts) and has methods for:

- `get_label_successors(ext, node, label)`: what `label`, at `node`, can be
  extended with;
- `get_successor_node(ext, successor)`: the node an extension ends at (by default
  the successor itself, a node);
- `extend_label(ext, label, node, successor)`: `(feasible, new_label)`;
- `check_label_dominates(ext, l1, l2)`: whether `l1` dominates `l2`;
- `check_keep_extending(ext, node, label)`: whether a new label at `node` is
  extended further;
- `get_current_node_of_label(ext, label)`: the node `label` is at (by default its last
  node, as for a forward label).
"""
abstract type LabelExtension end

get_successor_node(::LabelExtension, next_node::Int) = next_node
get_current_node_of_label(::LabelExtension, label::Label) = label.nodes[end]

"""
    run_label_setting!(labels, unexplored_states, ext; start_time, time_limit)

Extend the labels in `unexplored_states` until none are left, keeping in
`labels[node]` the nondominated labels at each node, sorted by
`get_label_priority_key` (so by reduced cost first). Labels dominated after
they were queued are skipped. Return `true` if the time limit, counted from
`start_time`, was reached.
"""
function run_label_setting!(
    labels::Dict{Int, Vector{L}},
    unexplored_states::Union{BinaryHeap, Vector{L}},
    ext::LabelExtension,
    ;
    start_time::Float64 = time(),
    time_limit::Float64 = Inf,
) where {L <: Label}
    dominates = (l1::L, l2::L) -> check_label_dominates(ext, l1, l2)
    while !isempty(unexplored_states)
        if time() - start_time > time_limit
            return true
        end

        # Retrieve most promising unexplored label
        current_label = pop_unexplored_label!(unexplored_states)
        if current_label.dominated
            continue
        end

        current_node = get_current_node_of_label(ext, current_label)
        for successor in get_label_successors(ext, current_node, current_label)
            (feasible, new_label) = extend_label(
                ext,
                current_label,
                current_node, successor,
            )
            if !feasible
                continue
            end

            next_node = get_successor_node(ext, successor)
            added = add_label_to_collection!(labels[next_node], new_label, dominates)
            if (
                added
                && check_keep_extending(ext, next_node, new_label)
            )
                push_unexplored_label!(unexplored_states, new_label)
            end
        end
    end
    return false
end


function plot_instance(
    data::EVRPData,
    ;
    plot_edges::Bool = false,
    graph::Union{EVRPGraph, Nothing} = nothing,
    fontsize::Int = 11,
    markersize::Int = 4,
    alpha::Float64 = 0.7,
    legend::Union{Symbol, Bool} = :outerright,
    add_text_labels::Bool = true,
)

    xrange = data.coords[1,:] |> extrema |> ((x::Tuple{Float64, Float64}) -> x[2] - x[1])
    yrange = data.coords[2,:] |> extrema |> ((x::Tuple{Float64, Float64}) -> x[2] - x[1])
    offset = 0.02 * max(xrange, yrange)
    xlim = extrema(data.coords[1,:]) .+ [-3 * offset, 5 * offset]
    ylim = extrema(data.coords[2,:]) .+ [-3 * offset, 5 * offset]
    p = Plots.plot(
        # xlim = (0, 1), ylim = (0, 1),
        xlim = xlim,
        ylim = ylim,
        aspect_ratio = :equal, 
        fmt = :png, 
    )
    Plots.plot!(
        data.customer_coords[1,:], data.customer_coords[2,:],
        seriestype = :scatter, 
        label = "Customer",
        markersize = markersize,
        alpha = alpha,
        color = :green,
    )
    if add_text_labels
        annotate!.(
            data.customer_coords[1,:] .+ offset, data.customer_coords[2,:] .+ offset, 
            Plots.text.(
                collect(string(i) for i in 1:data.n_customers), 
                :green, :left, fontsize,
            )
        )
    end

    Plots.plot!(
        data.depot_coords[1,:], data.depot_coords[2,:],
        seriestype = :scatter, 
        label = "Depots",
        markershape = :utriangle,
        markersize = markersize,
        # alpha = alpha,
        alpha = 1.0,
        color = :black,
    )
    if add_text_labels
        Plots.annotate!.(
            data.depot_coords[1,:] .+ offset, data.depot_coords[2,:] .+ offset, 
            Plots.text.(
                collect("M" * string(i) for i in 1:data.n_depots), 
                :black, :left, fontsize,
            )
        )
    end

    Plots.plot!(
        data.charging_coords[1,:], data.charging_coords[2,:],
        seriestype = :scatter, 
        label = "Charging stations",
        markersize = markersize,
        markershape = :rect,
        alpha = alpha,
        color = :grey,
    )
    if add_text_labels
        Plots.annotate!.(
            data.charging_coords[1,:] .+ offset, data.charging_coords[2,:] .+ offset, 
            Plots.text.(
                collect("R" * string(i) for i in 1:data.n_charging), 
                :grey, :left, fontsize,
            )
        )
    end

    Plots.plot!(legend = legend)

    if plot_edges
        for e in edges(graph.G)
            Plots.plot!(
                data.coords[1,[e.src,e.dst]],
                data.coords[2,[e.src,e.dst]],
                label = false,
                color = :gray,
                alpha = 0.3,
            )
        end
    end
    return p
end
