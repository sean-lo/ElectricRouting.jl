# Branch-and-price on the path formulation: branching decisions and the
# search tree. Each node solves its LP relaxation with `solve_node!`
# (path_formulation.jl); this file changes the master only through arc-set
# rows, column bounds, SR3 rows, and the graph it passes to `solve_node!`.
#
# Branching follows Desaulniers et al. (2016) and Nafstad et al. (2025), in
# order: the number of routes used, the number of visits to each charging
# station, and the flow on each arc. Within a level, the quantity whose
# fractional part is closest to 0.5 is chosen.

"""
    BranchingDecision(level, arcs, sense, rhs)

A branching constraint: the routes use the arcs in `arcs` at least
(`sense == :ge`) or at most (`sense == :le`) `rhs` times in total. `level` is
the branching level it comes from: `:routes_used` (the arcs out of depots),
`:station_visits` (the arcs into one charging station) or `:arc_flow` (one
arc).
"""
struct BranchingDecision
    level::Symbol
    arcs::Set{Tuple{Int, Int}}
    sense::Symbol
    rhs::Int
    function BranchingDecision(level::Symbol, arcs, sense::Symbol, rhs::Int)
        if !(level in (:routes_used, :station_visits, :arc_flow))
            throw(ArgumentError("Unknown branching level :$level"))
        end
        if !(sense in (:ge, :le))
            throw(ArgumentError("sense must be :ge or :le, got :$sense"))
        end
        return new(level, Set{Tuple{Int, Int}}(arcs), sense, rhs)
    end
end

Base.:(==)(d1::BranchingDecision, d2::BranchingDecision) = (
    d1.level == d2.level && d1.arcs == d2.arcs && d1.sense == d2.sense && d1.rhs == d2.rhs
)
Base.hash(d::BranchingDecision, h::UInt) = hash((d.level, d.arcs, d.sense, d.rhs), h)

function Base.show(io::IO, d::BranchingDecision)
    print(io, d.level, length(d.arcs) == 1 ? " $(only(d.arcs))" : "", d.sense == :ge ? " ≥ " : " ≤ ", d.rhs)
end

# Arc sets are taken over all node pairs, not the arcs of a graph, so that a
# decision's arcs are the same at every node; arcs missing from a graph have
# no flow and do not change a row.

"Arcs out of the depots, except the self-loops of empty routes: each nonempty route uses exactly one."
route_arcs(data::EVRPData) = Set(
    (i, j) 
    for i in data.N_depots 
        for j in data.N_nodes 
            if j != i
)

"Arcs into the charging station `station`."
station_arcs(station::Int, data::EVRPData) = Set(
    (i, station) 
    for i in data.N_nodes 
        if i != station
)

"""
    branching_constraints(decision, data)

How `decision` is imposed: a vector of arc-set rows to add to the master and
a set of arcs to remove from the graph.
- A bound `≤ 0` removes its arcs.
- A bound `≥ 1` on an arc `(i, j)` with a customer endpoint removes the
  other arcs out of `i` if `i` is a customer, and the other arcs into `j`
  if `j` is a customer. This forces every visit to the customer to use
  `(i, j)`, which is the branch `x_ij = 1` of Desaulniers et al. (2016); it
  excludes solutions that visit the customer more than once, which the
  covering rows allow but an optimal solution does not need. Stations and
  depots can be visited many times, so their other arcs are kept.
- Any other bound is an arc-set row.
"""
function branching_constraints(decision::BranchingDecision, data::EVRPData)
    (; arcs, sense, rhs) = decision
    if sense == :le && rhs == 0
        return (ArcSetRow[], copy(arcs))
    end
    if decision.level == :arc_flow && sense == :ge && rhs == 1
        (i, j) = only(arcs)
        removed = Set{Tuple{Int, Int}}()
        if i in data.N_customers
            union!(removed, ((i, l) for l in data.N_nodes if l != j))
        end
        if j in data.N_customers
            union!(removed, ((k, j) for k in data.N_nodes if k != i))
        end
        if !isempty(removed)
            return (ArcSetRow[], removed)
        end
    end
    return ([ArcSetRow(arcs, sense, rhs)], Set{Tuple{Int, Int}}())
end

"""
    node_graph(root_graph, data, removed_arcs)

The graph of a node: `root_graph` without `removed_arcs`, with its pruning
bounds recomputed.
"""
function node_graph(root_graph::EVRPGraph, data::EVRPData, removed_arcs::Set{Tuple{Int, Int}})
    isempty(removed_arcs) && return root_graph
    A = setdiff(root_graph.A, removed_arcs)
    G = SimpleDiGraph{Int}(data.n_nodes)
    for (i, j) in A
        add_edge!(G, i, j)
    end
    return EVRPGraph(G, A, compute_return_bounds(G, data)...)
end

"Whether the path `p` uses an arc in `arcs`."
uses_arcs(p::Path, arcs::Set{Tuple{Int, Int}}) = any(in(arcs), p.arcs)

"""
    arc_flows(paths)

Flow on each arc in the LP solution with support `paths` (as `(value,
path)`): the sum over paths of the value times the number of times the path
uses the arc. Artificial paths are skipped.
"""
function arc_flows(paths::Vector{Tuple{Float64, Path}})
    flows = Dict{Tuple{Int, Int}, Float64}()
    for (val, p) in paths
        p.artificial && continue
        for a in p.arcs
            flows[a] = get(flows, a, 0.0) + val
        end
    end
    return flows
end

"Distance of `x` to the nearest integer."
fractional_part(x::Float64) = abs(x - round(x))

"""
    branching_candidate(paths, data; tol = 1e-6)

The branching decisions of the two children of a node whose LP solution has
support `paths`, or `nothing` if the routes used, station visits and arc
flows are all integral (within `tol`). The first level with a fractional
quantity is used: the number of routes used, then the visits to each charging
station, then the flow on each arc (self-loops of empty routes excluded).
Within it, the quantity `x` whose fractional part is closest to 0.5 gives
the children `≤ floor(x)` and `≥ ceil(x)`.
"""
function branching_candidate(
    paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    ;
    tol::Float64 = 1e-6,
)
    flows = arc_flows(paths)
    flow(arcs) = sum((get(flows, a, 0.0) for a in arcs); init = 0.0)

    levels = [
        [(:routes_used, route_arcs(data))],
        [(:station_visits, station_arcs(s, data)) for s in data.N_charging],
        [(:arc_flow, Set([a])) for a in sort(collect(keys(flows))) if a[1] != a[2]],
    ]
    for candidates in levels
        best = nothing
        best_fractional_part = tol
        for (level, arcs) in candidates
            x = flow(arcs)
            if fractional_part(x) > best_fractional_part
                best = (level, arcs, x)
                best_fractional_part = fractional_part(x)
            end
        end
        if !isnothing(best)
            (level, arcs, x) = best
            return (
                BranchingDecision(level, arcs, :le, floor(Int, x)),
                BranchingDecision(level, arcs, :ge, ceil(Int, x)),
            )
        end
    end
    return nothing
end
