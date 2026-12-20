using Random
using Printf
using Graphs
using Accessors: setproperties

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

How the pricing problem builds paths: `SubpathMonodirectional()` (ours,
method `"subpath_monodirectional"`), `SubpathBidirectional()` (ours with
partial paths labeled from both ends, method `"subpath_bidirectional"`,
linear charging only), or `PathMonodirectional()` or `PathBidirectional()`
path-based labeling (methods `"path_monodirectional"` and
`"path_bidirectional"`). Together with the
charging model in `ProblemSettings` it determines the algorithm: path-based
labeling follows Desaulniers et al. (2016) for linear charging and Nafstad,
Desaulniers & Stålhane (2025) for nonlinear charging.
"""
abstract type PricingMethod end
struct SubpathMonodirectional <: PricingMethod end
struct SubpathBidirectional <: PricingMethod end
struct PathMonodirectional <: PricingMethod end
struct PathBidirectional <: PricingMethod end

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
    ExplorationMethod

Order in which labeling explores unexplored labels: `BestFirst()` keeps them
in a sorted set, `BreadthFirst()` in a first-in-first-out queue.
"""
abstract type ExplorationMethod end
struct BestFirst <: ExplorationMethod end
struct BreadthFirst <: ExplorationMethod end

"""
    DualSmoothing

Duals at which column generation prices: `NoSmoothing()` prices at the
optimal duals π_out of the master; `NeameSmoothing(α)` and
`WentgesSmoothing(α)` price at α π̄ + (1 − α) π_out, for a stability center
π̄:
- Neame (1999): π̄ is the previous smoothed point (exponential smoothing);
- Wentges (1997): π̄ is the smoothed point with the best Lagrangian bound
  so far.
After a mispricing (no column with negative reduced cost at π_out), α is
decreased until it reaches 0 (Pessoa et al. 2018), so column generation
still ends by pricing exactly at π_out.
"""
abstract type DualSmoothing end
struct NoSmoothing <: DualSmoothing end

struct NeameSmoothing <: DualSmoothing
    α::Float64
    function NeameSmoothing(α::Real)
        if !(0 ≤ α < 1)
            throw(ArgumentError("α must be in [0, 1), got $α"))
        end
        return new(α)
    end
end

struct WentgesSmoothing <: DualSmoothing
    α::Float64
    function WentgesSmoothing(α::Real)
        if !(0 ≤ α < 1)
            throw(ArgumentError("α must be in [0, 1), got $α"))
        end
        return new(α)
    end
end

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

`dual_smoothing` sets the duals at which pricing runs (see `DualSmoothing`).
If `stop_on_lagrangian_bound`, column generation stops early once the best
Lagrangian bound found after exact pricing is within a relative 1e-6 of the
LP value, or reaches the cutoff it is given (see `run_column_generation!`).
"""
Base.@kwdef struct CGOptions
    pricing_method::PricingMethod = SubpathMonodirectional()
    pricing_exploration_method::ExplorationMethod = BestFirst()
    dual_smoothing::DualSmoothing = NoSmoothing()
    stop_on_lagrangian_bound::Bool = false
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
