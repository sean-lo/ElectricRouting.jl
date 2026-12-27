using Graphs
using Printf

# Branch-and-price on the path formulation: branching decisions and the
# search tree. Each node solves its LP relaxation with `solve_node!`
# (path_formulation.jl); this file changes the master only through arc-set
# rows, column bounds, SR3 rows, and the graph it passes to `solve_node!`.
#
# Branching goes through levels in order (`BRANCHING_LEVELS`); within a
# level, the quantity whose fractional part is closest to 0.5 is chosen. By
# default, as in Desaulniers et al. (2016) and Nafstad et al. (2025), the
# levels are the number of routes used, the number of routes leaving and
# entering each depot, the number of visits to each charging station, then the
# flow on each arc (`DESAULNIERS_BRANCHING_LEVELS`). The route counts can be
# left out (`STATION_AND_ARC_BRANCHING_LEVELS`): their children can stall
# column generation.

"""
    BranchingDecision(level, arcs, sense, rhs)

A branching constraint: the routes use the arcs in `arcs` at least
(`sense == :ge`) or at most (`sense == :le`) `rhs` times in total. `level` is
the branching level it comes from: `:routes_used` (the arcs out of depots),
`:routes_from_depot` (the arcs out of one depot), `:routes_to_depot` (the
arcs into one depot), `:station_visits` (the arcs into one charging station)
or `:arc_flow` (one arc).
"""
struct BranchingDecision
    level::Symbol
    arcs::Set{Tuple{Int, Int}}
    sense::Symbol
    rhs::Int
    function BranchingDecision(
        level::Symbol,
        arcs::Union{AbstractVector{Tuple{Int, Int}}, AbstractSet{Tuple{Int, Int}}},
        sense::Symbol,
        rhs::Int,
    )
        if !(level in (
            :routes_used,
            :routes_from_depot,
            :routes_to_depot,
            :station_visits,
            :arc_flow,
        ))
            throw(ArgumentError("Unknown branching level :$level"))
        end
        if !(sense in (:ge, :le))
            throw(ArgumentError("sense must be :ge or :le, got :$sense"))
        end
        return new(level, Set{Tuple{Int, Int}}(arcs), sense, rhs)
    end
end

Base.:(==)(d1::BranchingDecision, d2::BranchingDecision) = (
    d1.level == d2.level
    && d1.arcs == d2.arcs
    && d1.sense == d2.sense
    && d1.rhs == d2.rhs
)
Base.hash(d::BranchingDecision, h::UInt) = hash((d.level, d.arcs, d.sense, d.rhs), h)

function Base.show(io::IO, d::BranchingDecision)
    # What the decision is about: the charging station of `:station_visits`,
    # the depot of `:routes_from_depot` and `:routes_to_depot`, the arc of
    # `:arc_flow`
    if d.level in (:station_visits, :routes_to_depot)
        target = " $(only(unique(j for (_, j) in d.arcs)))"
    elseif d.level == :routes_from_depot
        target = " $(only(unique(i for (i, _) in d.arcs)))"
    elseif length(d.arcs) == 1
        target = " $(only(d.arcs))"
    else
        target = ""
    end
    print(io, d.level, target, d.sense == :ge ? " ≥ " : " ≤ ", d.rhs)
end

# Arc sets are taken over all node pairs, not the arcs of a graph, so that a
# decision's arcs are the same at every node; arcs missing from a graph have
# no flow and do not change a row.

"Arcs out of the depots, except the self-loops of empty routes: each nonempty route uses exactly one."
arcs_out_of_depots(data::EVRPData) = Set(
    (i, j) 
    for i in data.N_depots 
        for j in data.N_nodes 
            if j != i
)

"""
    max_feasible_route_load(data)

The largest load a route can carry: the largest total demand of a set of
customers that is at most `data.C`. It is below `data.C` when no set of
customers fills a vehicle exactly, e.g. when all demands are multiples of 10
and `data.C` is not.
"""
function max_feasible_route_load(data::EVRPData)
    # fits[l + 1]: some set of customers has total demand l
    fits = falses(data.C + 1)
    fits[1] = true
    for i in data.N_customers
        for l in data.C:-1:data.d[i]
            fits[l + 1] |= fits[l + 1 - data.d[i]]
        end
    end
    return findlast(fits) - 1
end

"""
    min_routes_by_load(data)

A lower bound on the number of nonempty routes of a solution in which each
route's load is at most `data.C`: the total customer demand over
[`max_feasible_route_load`](@ref), rounded up. Errors if no customer with a
demand fits in a vehicle.
"""
function min_routes_by_load(data::EVRPData)
    total_demand = sum(data.d[data.N_customers])
    if total_demand == 0
        return 0
    end
    max_load = max_feasible_route_load(data)
    if max_load ≤ 0
        error("no customer with a demand fits in a vehicle (load capacity $(data.C))")
    end
    return cld(total_demand, max_load)
end

"Arcs out of the depot `depot`, except the self-loop of empty routes: each nonempty route from `depot` uses exactly one."
arcs_out_of_depot(depot::Int, data::EVRPData) = Set(
    (depot, j)
    for j in data.N_nodes
        if j != depot
)

"Arcs into the depot `depot`, except the self-loop of empty routes: each nonempty route to `depot` uses exactly one."
arcs_into_depot(depot::Int, data::EVRPData) = Set(
    (i, depot)
    for i in data.N_nodes
        if i != depot
)

"Arcs into the charging station `station`."
arcs_into_charging_station(station::Int, data::EVRPData) = Set(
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
    if (
        sense == :le
        && rhs == 0
    )
        return (ArcSetRow[], copy(arcs))
    end
    if (
        decision.level == :arc_flow
        && sense == :ge
        && rhs == 1
    )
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
    build_node_graph(root_graph, data, removed_arcs)

The graph of a node: `root_graph` without `removed_arcs`, with its pruning
bounds recomputed.
"""
function build_node_graph(
    root_graph::EVRPGraph,
    data::EVRPData,
    removed_arcs::Set{Tuple{Int, Int}},
)
    if isempty(removed_arcs)
        return root_graph
    end
    A = setdiff(root_graph.A, removed_arcs)
    G = SimpleDiGraph{Int}(data.n_nodes)
    for (i, j) in A
        add_edge!(G, i, j)
    end
    return EVRPGraph(G, A, compute_return_bounds(G, data)...)
end

"Whether the path `p` uses an arc in `arcs`."
path_uses_any_arc_from(p::Path, arcs::Set{Tuple{Int, Int}}) = any(in(arcs), p.arcs)

"""
Branching levels of `select_branching_decisions`, in order:
- `:routes_used`: the number of routes used;
- `:routes_depot`: the number of routes leaving and entering each depot
  (skipped with one depot, where both equal the routes used);
- `:station_visits`: the visits to each charging station;
- `:arc_flow`: the flow on each arc (self-loops of empty routes excluded).
"""
const BRANCHING_LEVELS = (:routes_used, :routes_depot, :station_visits, :arc_flow)

"""
Branching levels without route counts: station visits, then arc flows.
Levels that cap the number of routes are left out: their `≤` child can need
near-capacity routes, e.g. `routes_used ≤ L` with L the load bound
(`min_routes_by_load`). Until the master has such routes, the row's slack is
in the solution, the duals scale with its cost `ARC_SET_SLACK_COST`, and
pricing must search the long routes that collect enough customer duals to
pay for it, which can stall the labeling.
"""
const STATION_AND_ARC_BRANCHING_LEVELS = [:station_visits, :arc_flow]

"Branching levels of Desaulniers et al. (2016) and Nafstad et al. (2025)."
const DESAULNIERS_BRANCHING_LEVELS = [
    :routes_used,
    :routes_depot,
    :station_visits,
    :arc_flow,
]

"""
Check that `levels` are distinct branching levels (`BRANCHING_LEVELS`) that
include `:arc_flow`: integral arc flows make every other level integral, so
branching ends.
"""
function check_branching_levels(levels::Vector{Symbol})
    for level in levels
        if !(level in BRANCHING_LEVELS)
            throw(ArgumentError(
                "Unknown branching level :$level: "
                * "expected one of $(BRANCHING_LEVELS)"
            ))
        end
    end
    if !allunique(levels)
        throw(ArgumentError("Repeated branching level in $levels"))
    end
    if !(:arc_flow in levels)
        throw(ArgumentError("Branching levels $levels must include :arc_flow"))
    end
    return
end

"""
    select_branching_decisions(paths, data; levels = DESAULNIERS_BRANCHING_LEVELS, tol = 1e-6)

The branching decisions of the two children of a node whose LP solution has
support `paths`, or `nothing` if the quantities of all `levels` are integral
(within `tol`). The first level in `levels` with a fractional quantity is
used (see `BRANCHING_LEVELS`). Within it, the quantity `x` whose fractional
part is closest to 0.5 gives the children `≤ floor(x)` and `≥ ceil(x)`.
"""
function select_branching_decisions(
    paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    ;
    levels::Vector{Symbol} = DESAULNIERS_BRANCHING_LEVELS,
    tol::Float64 = 1e-6,
)
    function get_branching_candidates_at_level(level::Symbol)
        if level == :routes_used
            return [(:routes_used, arcs_out_of_depots(data))]
        elseif level == :routes_depot
            if data.n_depots ≤ 1
                return Tuple{Symbol, Set{Tuple{Int, Int}}}[]
            end
            return vcat(
                [(:routes_from_depot, arcs_out_of_depot(d, data)) for d in data.N_depots],
                [(:routes_to_depot, arcs_into_depot(d, data)) for d in data.N_depots],
            )
        elseif level == :station_visits
            return [
                (:station_visits, arcs_into_charging_station(s, data))
                for s in data.N_charging
            ]
        end
        return [(:arc_flow, Set([a])) for a in sort(collect(keys(flows))) if a[1] != a[2]]
    end

    check_branching_levels(levels)
    flows = compute_arc_flows(paths)
    for candidates in get_branching_candidates_at_level.(levels)
        best = nothing
        best_fractional_part = tol
        for (level, arcs) in candidates
            x = sum((get(flows, a, 0.0) for a in arcs); init = 0.0)
            # Distance of `x` to the nearest integer
            fractional_part = abs(x - round(x))
            if fractional_part > best_fractional_part
                best = (level, arcs, x)
                best_fractional_part = fractional_part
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

"""
    BPNode(id, parent_id, depth, decisions, SR3_cuts, ng_neighborhoods,
        lower_bound, inherited_solution = [])

A node of the branch-and-price tree:
- its id and its parent's id (0 for the root), and its depth;
- `decisions`: the branching decisions from the root to the node, after
  those the root starts with (see `branch_and_price`);
- `SR3_cuts`: the SR3 cuts it starts with, those of its parent at the end of
  the parent's solve;
- `ng_neighborhoods`: the ng-neighborhoods it starts with, those of its
  parent at the end of the parent's solve. They are not modified: the node
  grows a copy of them when it is solved;
- `lower_bound`: a lower bound on its LP value, its parent's LP value until
  it is solved;
- `inherited_solution`: a solution, as `(value, path)`, that fits its parent
  (see `check_solution_fits_node`), or empty if none was known. If it also
  fits the node, the node does not run the insertion heuristic.
"""
struct BPNode
    id::Int
    parent_id::Int
    depth::Int
    decisions::Vector{BranchingDecision}
    SR3_cuts::Set{NTuple{3, Int}}
    ng_neighborhoods::BitMatrix
    lower_bound::Float64
    inherited_solution::Vector{Tuple{Float64, Path}}
end

BPNode(
    id::Int,
    parent_id::Int,
    depth::Int,
    decisions::Vector{BranchingDecision},
    SR3_cuts::Set{NTuple{3, Int}},
    ng_neighborhoods::BitMatrix,
    lower_bound::Float64,
) = BPNode(
    id, parent_id, depth, decisions, SR3_cuts, ng_neighborhoods, lower_bound,
    Tuple{Float64, Path}[],
)

"""
    node_branching_constraints(node, data)

The arc-set rows and the removed arcs that impose all of `node`'s branching
decisions.
"""
function node_branching_constraints(node::BPNode, data::EVRPData)
    rows = Set{ArcSetRow}()
    removed_arcs = Set{Tuple{Int, Int}}()
    for decision in node.decisions
        (decision_rows, decision_removed_arcs) = branching_constraints(decision, data)
        union!(rows, decision_rows)
        union!(removed_arcs, decision_removed_arcs)
    end
    return (rows, removed_arcs)
end

"""
    check_path_is_excluded_at_node(p, removed_arcs, ng_neighborhoods)

Whether the column of `p` is barred at a node with removed arcs
`removed_arcs` and ng-neighborhoods `ng_neighborhoods`: `p` is not
artificial, and it uses a removed arc or the neighborhoods do not allow its
route. Such a column was generated at another node, whose pricing it fits.
"""
function check_path_is_excluded_at_node(
    p::Path,
    removed_arcs::Set{Tuple{Int, Int}},
    ng_neighborhoods::BitMatrix,
)
    if p.artificial
        return false
    end
    return (
        path_uses_any_arc_from(p, removed_arcs)
        || !check_node_sequence_is_ngroute_feasible(get_nodes(p), ng_neighborhoods)
    )
end

"""
    activate_node_in_master!(rmp, node, root_graph, data)

Make the master `rmp` the master of `node`, whatever node it was before:
- add and remove arc-set rows so that it has exactly `node`'s rows;
- add and remove SR3 rows so that it has exactly `node.SR3_cuts`;
- keep all its 2-path cut rows: they are valid at every node;
- set an upper bound of 0 on the columns barred at `node`, those that use an
  arc removed at `node` or whose route `node.ng_neighborhoods` do not allow,
  and remove it from the others (see `check_path_is_excluded_at_node`).
  Artificial columns keep no bound.
Return the graph of `node`.
"""
function activate_node_in_master!(
    rmp::RestrictedMaster,
    node::BPNode,
    root_graph::EVRPGraph,
    data::EVRPData,
)
    (rows, removed_arcs) = node_branching_constraints(node, data)

    for row in setdiff(keys(rmp.arc_set_rows), rows)
        remove_arc_set_row!(rmp, row)
    end
    for row in setdiff(rows, keys(rmp.arc_set_rows))
        add_arc_set_row!(rmp, row)
    end

    for S in setdiff(keys(rmp.SR3_constraints), node.SR3_cuts)
        remove_SR3_constraint!(rmp, S)
    end
    new_cuts = setdiff(node.SR3_cuts, keys(rmp.SR3_constraints))
    add_SR3_constraints_to_master!(rmp, [(0.0, S) for S in sort(collect(new_cuts))])

    for id in get_active_column_ids(rmp.pool)
        p = rmp.pool.columns[id].path
        z = rmp.z[id]
        if check_path_is_excluded_at_node(p, removed_arcs, node.ng_neighborhoods)
            set_upper_bound(z, 0.0)
        elseif has_upper_bound(z)
            delete_upper_bound(z)
        end
    end

    return build_node_graph(root_graph, data, removed_arcs)
end

"""
    check_master_matches_node(rmp, node, data)

Whether the master `rmp` is the master of `node`, as
`activate_node_in_master!` makes it: the same arc-set rows and SR3 rows
(2-path cut rows are shared by all nodes), and an upper bound of 0 on
exactly the columns barred at `node` (see `check_path_is_excluded_at_node`).
"""
function check_master_matches_node(rmp::RestrictedMaster, node::BPNode, data::EVRPData)
    (rows, removed_arcs) = node_branching_constraints(node, data)
    if Set(keys(rmp.arc_set_rows)) != rows
        return false
    end
    if Set(keys(rmp.SR3_constraints)) != node.SR3_cuts
        return false
    end
    for id in get_active_column_ids(rmp.pool)
        p = rmp.pool.columns[id].path
        z = rmp.z[id]
        fixed = (
            has_upper_bound(z)
            && upper_bound(z) == 0.0
        )
        should_be_fixed = check_path_is_excluded_at_node(
            p,
            removed_arcs, node.ng_neighborhoods,
        )
        if fixed != should_be_fixed
            return false
        end
        if (
            has_upper_bound(z)
            && !fixed
        )
            return false
        end
    end
    return true
end

"""
    BPOptions(; kwargs...)

Options of `branch_and_price`:
- `max_SR3_rounds_root`, `max_SR3_rounds_node`: rounds of SR3 cuts at the
  root and at the other nodes (each round adds at most `max_SR3_cuts`);
- `SR3_tailing_off_tol`: stop adding cuts at a node when a round raises its
  LP value by less than this fraction;
- `use_IP_heuristic`: solve the master as an IP, over its elementary
  columns, at the root if it is fractional, then at the first fractional
  node solved at least `IP_heuristic_every` nodes after the last time. Its
  solution may become the incumbent;
- `use_insertion_heuristic`: before column generation at a node that no
  known solution fits (see `check_solution_fits_node`), run the insertion
  heuristic (`run_insertion_heuristic`) on the node graph and the node's
  arc-set rows, with one deterministic start and at most
  `insertion_heuristic_time_limit` seconds. Its routes are added to the
  master, and its solution may become the incumbent. The known solutions
  are the incumbent and the solution the node inherits from its parent;
- `branching_levels`: the levels of `select_branching_decisions`, in order (see
  `BRANCHING_LEVELS`; must include `:arc_flow`);
- `time_limit` (s);
- `verbose`: 0 prints nothing; 1 a row per node solved and a summary at the
  end; 2 also, when the output is a terminal, a status row for the node being
  solved, rewritten in place after each column generation iteration; 3 also
  a row per column generation phase of a node; 4 also a row per column
  generation iteration, in place of the status row. Status, phase and
  iteration rows have the columns of node rows (`format_log_row`), with the
  bounds, gap and open nodes as they were when the node started. A node row
  starts with `H` if the IP heuristic ran at the node and `I` if the
  insertion heuristic did; its IP heur and Ins heur columns give the cost of
  each heuristic's solution (`-` if it found none) and its IP (s) and Ins (s)
  columns the time it took.
- `show_integer_master_log`: print Gurobi's log of each solve of the master
  as an IP (by the IP heuristic, and at a node whose LP solution has
  integral routes used, station visits and arc flows but fractional column
  values).
"""
Base.@kwdef struct BPOptions
    max_SR3_rounds_root::Int = 10
    max_SR3_rounds_node::Int = 2
    SR3_tailing_off_tol::Float64 = 1e-4
    use_IP_heuristic::Bool = false
    IP_heuristic_every::Int = 1
    use_insertion_heuristic::Bool = false
    insertion_heuristic_time_limit::Float64 = 10.0
    branching_levels::Vector{Symbol} = DESAULNIERS_BRANCHING_LEVELS
    time_limit::Float64 = Inf
    verbose::Int = 1
    show_integer_master_log::Bool = false
end

"""
    BPResult

Outcome of `branch_and_price`:
- `status`: `:optimal`, `:infeasible`, `:time_limit` or `:errored`;
- `paths`: the best solution found, as `(value, path)` (empty if none);
- `upper_bound` (its cost, `Inf` if none), `lower_bound` and the relative
  `gap` between them;
- `n_nodes` (nodes solved), `n_open` (nodes left), `time_taken`;
- `ng_neighborhoods`: those of the root at the end of its solve (each node
  has its own, see `BPNode`);
- `node_log`: one entry per node solved, with the counts and times of its
  `NodeResult` (`n_CG_iterations` to `path_labels_time`, and `time_taken`);
  `improved_incumbent` says whether the node lowered the upper bound,
  `ran_IP_heuristic` whether the IP heuristic ran at the node,
  `ran_insertion_heuristic` whether the insertion heuristic did,
  `IP_heuristic_cost` and `insertion_heuristic_cost` the cost
  of each heuristic's solution (`NaN` if it did not run or found none), and
  `IP_heuristic_time` and `insertion_heuristic_time` the time each took
  (`NaN` if it did not run).
"""
struct BPResult
    status::Symbol
    paths::Vector{Tuple{Float64, Path}}
    upper_bound::Float64
    lower_bound::Float64
    gap::Float64
    n_nodes::Int
    n_open::Int
    time_taken::Float64
    ng_neighborhoods::BitMatrix
    node_log::Vector{NamedTuple}
end

"Whether a node with LP value `lb` cannot improve on `ub`: route costs are integers."
node_can_be_pruned(lb::Float64, ub::Float64) = ceil(lb - 1e-6) ≥ ub - 1e-6

"""
The value that a node's LP value, or a solution's cost, must stay below to
improve on `ub`: route costs are integers.
"""
objective_cutoff_for_improvement(ub::Float64) = isfinite(ub) ? ub - 1.0 + 1e-5 : Inf

"Relative gap between the bounds `ub` and `lb`: `Inf` until there is an upper bound."
relative_gap(ub::Float64, lb::Float64) = isfinite(ub) ? (ub - lb) / ub : Inf

"A relative gap as a percentage, or `-` if it is infinite."
format_gap_as_percentage(gap::Float64) = isfinite(gap) ? @sprintf("%.2f%%", 100 * gap) : "-"

function Base.show(io::IO, ::MIME"text/plain", r::BPResult)
    println(io, "Branch-and-price: ", r.status)
    @printf(io, "  %-20s %14.2f\n", "Upper bound", r.upper_bound)
    @printf(io, "  %-20s %14.2f\n", "Lower bound", r.lower_bound)
    @printf(io, "  %-20s %14s\n", "Gap", format_gap_as_percentage(r.gap))
    if (
        !isempty(r.node_log)
        && r.node_log[1].status == :optimal
    )
        root_LP = r.node_log[1].objective
        @printf(
            io, "  %-20s %14.2f  (root gap %s)\n",
            "Root LP", root_LP,
            format_gap_as_percentage(relative_gap(r.upper_bound, root_LP)),
        )
    end
    @printf(io, "  %-20s %14d  (%d open)\n", "Nodes solved", r.n_nodes, r.n_open)
    @printf(
        io, "  %-20s %14d\n",
        "CG iterations", sum((e.n_CG_iterations for e in r.node_log); init = 0),
    )
    @printf(
        io, "  %-20s %14d  (%d entries)\n",
        "ng expansions",
        sum((e.n_ngroute_expansion_rounds for e in r.node_log); init = 0),
        sum((e.n_ngroute_entries for e in r.node_log); init = 0),
    )
    @printf(
        io, "  %-20s %14d  (%d cuts)\n",
        "2-path rounds",
        sum((e.n_two_path_rounds for e in r.node_log); init = 0),
        sum((e.n_two_path_cuts for e in r.node_log); init = 0),
    )
    @printf(
        io, "  %-20s %14d  (%d cuts)\n",
        "SR3 rounds",
        sum((e.n_SR3_rounds for e in r.node_log); init = 0),
        sum((e.n_SR3_cuts for e in r.node_log); init = 0),
    )
    @printf(
        io, "  %-20s %14.2f\n",
        "Subpath labels (s)",
        sum((e.subpath_labels_time for e in r.node_log); init = 0.0),
    )
    @printf(
        io, "  %-20s %14.2f\n",
        "Path labels (s)",
        sum((e.path_labels_time for e in r.node_log); init = 0.0),
    )
    @printf(io, "  %-20s %14.2f\n", "Time (s)", r.time_taken)
end

"""
    print_branch_and_price_run_details(data, graph, settings, options, bp_options;
        instance_name = "", root_decisions = [])

Print, before the log of `branch_and_price`, the instance, the problem
settings, the pricing options and the branch-and-price options of the run,
with the decisions `root_decisions` that the root starts with.
"""
function print_branch_and_price_run_details(
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    options::CGOptions,
    bp_options::BPOptions,
    ;
    instance_name::String = "",
    root_decisions::Vector{BranchingDecision} = BranchingDecision[],
)
    line(label::String, value::Any) = @printf("  %-30s %s\n", label, value)
    println("Starting branch-and-price on the path formulation.")
    println("Instance", isempty(instance_name) ? "" : ": $instance_name")
    line("customers", data.n_customers)
    line("depots", data.n_depots)
    line("charging stations", data.n_charging)
    line("vehicles", data.n_vehicles)
    line("arcs", length(graph.A))
    line("battery capacity", data.B)
    line("load capacity", data.C)
    line("time horizon", data.T)
    println("Problem")
    line("use load?", settings.use_load)
    line("use time windows?", settings.use_time_windows)
    line("charging", (
        settings.charging_function isa LinearCharging
        ? "linear"
        : "nonlinear (piecewise linear concave)"
    ))
    println("Pricing")
    line("method", nameof(typeof(options.pricing_method)))
    line("exploration", nameof(typeof(options.pricing_exploration_method)))
    line("dual smoothing", (
        options.dual_smoothing isa NoSmoothing
        ? "no"
        : "$(nameof(typeof(options.dual_smoothing))), α = $(options.dual_smoothing.α)"
    ))
    line("stop on Lagrangian bound?", options.stop_on_lagrangian_bound)
    line("pruned graph", (
        options.use_pruned_graph
        ? "outdegrees $(options.prune_graph_outdegree_sequence)"
        : "no"
    ))
    line(
        "ng-route neighborhood size",
        "$(get_customer_ngroute_neighborhood_size(data, options)) (customers), "
        * "$(options.ngroute_neighborhood_charging_size) (charging), adaptive",
    )
    if options.use_two_path_cuts
        line(
            "2-path cuts per round",
            "at most $(options.max_two_path_cuts), "
            * "on sets of at most $(options.max_two_path_set_size) vertices",
        )
    else
        line("2-path cuts", "no")
    end
    if options.use_SR3_cuts
        line("SR3 cuts per round", "at most $(options.max_SR3_cuts)")
        line(
            "SR3 rounds",
            "at most $(bp_options.max_SR3_rounds_root) (root), "
            * "$(bp_options.max_SR3_rounds_node) (other nodes)",
        )
        line("SR3 tailing-off tolerance", bp_options.SR3_tailing_off_tol)
    else
        line("SR3 cuts", "no")
    end
    println("Branch-and-price")
    line("node selection", "best bound, ties to the deepest")
    line("branching", describe_branching_levels(bp_options.branching_levels, data))
    line("root decisions", (
        isempty(root_decisions)
        ? "none"
        : join(string.(root_decisions), ", ")
    ))
    line("IP heuristic", (
        bp_options.use_IP_heuristic
        ? "at the root and every $(bp_options.IP_heuristic_every) nodes"
        : "no"
    ))
    line("insertion heuristic", (
        bp_options.use_insertion_heuristic
        ? (
            "at nodes that no known solution fits, 1 start, "
            * "at most $(bp_options.insertion_heuristic_time_limit) s"
        )
        : "no"
    ))
    line("time limit", (
        isfinite(bp_options.time_limit)
        ? "$(bp_options.time_limit) s"
        : "none"
    ))
    println()
end

"The branching levels `levels`, in words, for the run details."
function describe_branching_levels(levels::Vector{Symbol}, data::EVRPData)
    names = Dict(
        :routes_used => "routes used",
        :routes_depot => "routes from and to each depot",
        :station_visits => "station visits",
        :arc_flow => "arc flows",
    )
    # With one depot, the routes from and to it are the routes used
    shown = [
        level
        for level in levels
            if (
                level != :routes_depot
                || data.n_depots > 1
            )
    ]
    return join((names[level] for level in shown), ", then ")
end

"""
    format_log_row(node, status, progress, upper_bound, lower_bound, n_open, elapsed,
        note; improved = false, markers = "", IP_heuristic_cost = NaN,
        IP_heuristic_time = NaN, insertion_heuristic_cost = NaN,
        insertion_heuristic_time = NaN)

A row of the branch-and-price log, under the header that `branch_and_price`
prints. `progress` gives the LP and the CG it, ng, 2P and SR3 columns
through its fields `objective`, `n_CG_iterations`,
`n_ngroute_expansion_rounds`, `n_two_path_rounds` and `n_SR3_rounds`: a
`NodeResult`, or what
`solve_node!` passes to `on_phase` and `on_iteration`. `markers` (at most 2
characters: `H` for the IP heuristic, `I` for the insertion heuristic) start
the row, `improved` puts a `*` after the upper bound; `note` goes under
Branch. The cost and time of each heuristic go under IP heur and IP (s), and
Ins heur and Ins (s): blank if its time is `NaN` (it did not run), and the
cost `-` if it is `NaN` (no solution found).
"""
function format_log_row(
    node::BPNode,
    status::Union{Symbol, String},
    progress::Union{NodeResult, NamedTuple},
    upper_bound::Float64,
    lower_bound::Float64,
    n_open::Int,
    elapsed::Float64,
    note::AbstractString,
    ;
    improved::Bool = false,
    markers::String = "",
    IP_heuristic_cost::Float64 = NaN,
    IP_heuristic_time::Float64 = NaN,
    insertion_heuristic_cost::Float64 = NaN,
    insertion_heuristic_time::Float64 = NaN,
)
    (IP_heuristic_cost_text, insertion_heuristic_cost_text) = (
        (
            isnan(heuristic_time)
            ? ""
            : isnan(heuristic_cost)
            ? "-"
            : @sprintf("%.2f", heuristic_cost)
        )
        for (heuristic_cost, heuristic_time) in (
            (IP_heuristic_cost, IP_heuristic_time),
            (insertion_heuristic_cost, insertion_heuristic_time),
        )
    )
    (IP_heuristic_time_text, insertion_heuristic_time_text) = (
        (
            isnan(heuristic_time)
            ? ""
            : @sprintf("%.2f", heuristic_time)
        )
        for heuristic_time in (IP_heuristic_time, insertion_heuristic_time)
    )
    return @sprintf(
        "%2s %6d %6d %5d %10s %14.2f %14.2f%s %14.2f %8s %12s %7s %12s %7s %6d %6d %4d %4d %4d %8.2f  %s",
        markers, node.id, node.parent_id, node.depth, status,
        progress.objective, upper_bound, improved ? " *" : "  ", lower_bound,
        format_gap_as_percentage(relative_gap(upper_bound, lower_bound)),
        IP_heuristic_cost_text, IP_heuristic_time_text,
        insertion_heuristic_cost_text, insertion_heuristic_time_text,
        n_open,
        progress.n_CG_iterations, progress.n_ngroute_expansion_rounds,
        progress.n_two_path_rounds, progress.n_SR3_rounds,
        elapsed, note,
    )
end

"Short name of a column generation phase of `solve_node!`, for the Status column."
column_generation_phase_label(phase::Symbol) = (
    phase == :ngroute ? "ng"
    : phase == :two_path ? "2P"
    : phase == :SR3 ? "SR3"
    : "start"
)

"Clear the status line of the branch-and-price log."
clear_status_line() = print("\r\e[2K")

"""
    get_integral_solution_from_column_values(z_values, rmp, data, settings)

The solution of the master with column values `z_values`, as
`(cost, paths)`, if it is integral and is a valid solution of the problem:
no artificial column, every route elementary and feasible (see
`check_solution_feasibility`). Otherwise `nothing`. Arc-set rows are not
checked: a solution need not satisfy the branching decisions of the node
where it is found.
"""
function get_integral_solution_from_column_values(
    z_values::Vector{Float64},
    rmp::RestrictedMaster,
    data::EVRPData,
    settings::ProblemSettings,
)
    if !all(abs(v - round(v)) ≤ 1e-6 for v in z_values)
        return nothing
    end
    ids = [id for id in eachindex(z_values) if round(z_values[id]) > 0]
    paths = [(round(z_values[id]), rmp.pool.columns[id].path) for id in ids]
    if any(
        p.artificial
        || any(>(1), p.served)
        for (_, p) in paths
    )
        return nothing
    end
    (valid, _, _) = check_solution_feasibility(
        paths, data;
        use_load = settings.use_load,
        use_time_windows = settings.use_time_windows,
        charging_function = settings.charging_function,
    )
    if !valid
        return nothing
    end
    cost = sum(round(z_values[id]) * rmp.pool.columns[id].cost for id in ids)
    return (Float64(cost), paths)
end

"""
    get_paths_by_recombining_subpaths_at_charging_stations(paths, data; max_paths = 10_000)

The node sequences of the routes that join, at charging stations, the
subpaths of the non-artificial routes in `paths` (as `(value, path)`). A
subpath is here a node sequence from a depot or a charging station to the
next charging station or depot. Each route starts with a subpath from a
depot, continues with subpaths that start where the previous one ends, uses
each subpath at most once, and ends at a depot; the routes of `paths` are
among them. Routes are not checked for feasibility. Errors if there are more
than `max_paths`.

When the arc flows of an LP solution are integral, they fix its subpaths,
but not how its routes join them at stations: routes that swap subpaths at
two or more stations can have integral arc flows, while no integral solution
uses only these routes. One that joins the same subpaths otherwise has the
same arcs, and so the same cost.
"""
function get_paths_by_recombining_subpaths_at_charging_stations(
    paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    ;
    max_paths::Int = 10_000,
)
    # Add to `recombined_paths` every route that extends `nodes` with
    # subpaths not in `used`, up to a depot
    function extend_with_subpaths!(
        nodes::Vector{Int},
        used::BitVector,
    )
        if nodes[end] in data.N_depots
            push!(recombined_paths, copy(nodes))
            if length(recombined_paths) > max_paths
                error(
                    "More than $max_paths routes join the subpaths "
                    * "of the LP solution at charging stations."
                )
            end
            return
        end
        for k in get(subpath_ids_from_node, nodes[end], Int[])
            if used[k]
                continue
            end
            used[k] = true
            n_nodes = length(nodes)
            append!(nodes, subpaths[k][2:end])
            extend_with_subpaths!(nodes, used)
            resize!(nodes, n_nodes)
            used[k] = false
        end
        return
    end

    subpaths = Vector{Int}[]
    for (_, p) in paths
        if (
            p.artificial
            || all(i == j for (i, j) in p.arcs)
        )
            continue
        end
        nodes = vcat(p.arcs[1][1], [j for (_, j) in p.arcs])
        start = 1
        for k in 2:length(nodes)
            if (
                nodes[k] in data.N_charging
                || nodes[k] in data.N_depots
            )
                push!(subpaths, nodes[start:k])
                start = k
            end
        end
    end
    unique!(subpaths)

    subpath_ids_from_node = Dict{Int, Vector{Int}}()
    for (k, s) in enumerate(subpaths)
        push!(get!(subpath_ids_from_node, s[1], Int[]), k)
    end

    recombined_paths = Vector{Int}[]
    for (k, s) in enumerate(subpaths)
        if !(s[1] in data.N_depots)
            continue
        end
        used = falses(length(subpaths))
        used[k] = true
        extend_with_subpaths!(copy(s), used)
    end
    return unique(recombined_paths)
end

"""
    solve_integer_master_excluding_columns!(rmp, ids; time_limit = Inf, cutoff = Inf, show_gurobi_log = false)

Solve the master as an IP with the columns `ids` excluded (upper bound 0),
within `time_limit` seconds, then restore their bounds. Solutions of cost
`cutoff` or more are discarded (Gurobi's `Cutoff`), which lets Gurobi prune
more and stop early. With `show_gurobi_log`, Gurobi's log of the solve is
printed. Return the column values of the best solution found,
which may be suboptimal if the time limit is reached, or `nothing` if none
was found.
"""
function solve_integer_master_excluding_columns!(
    rmp::RestrictedMaster,
    ids::AbstractVector{Int},
    ;
    time_limit::Float64 = Inf,
    cutoff::Float64 = Inf,
    show_gurobi_log::Bool = false,
)
    changed = [id for id in ids if !has_upper_bound(rmp.z[id])]
    for id in changed
        set_upper_bound(rmp.z[id], 0.0)
    end
    if isfinite(time_limit)
        @suppress set_time_limit_sec(rmp.model, max(time_limit, 1.0))
    end
    default_cutoff = get_attribute(rmp.model, "Cutoff")
    if isfinite(cutoff)
        @suppress set_attribute(rmp.model, "Cutoff", cutoff)
    end
    ip = solve_master_integer_program!(
        rmp, String[],
        ;
        verbose = false,
        show_gurobi_log = show_gurobi_log,
    )
    @suppress set_time_limit_sec(rmp.model, nothing)
    @suppress set_attribute(rmp.model, "Cutoff", default_cutoff)
    for id in changed
        delete_upper_bound(rmp.z[id])
    end
    return ip["errored"] ? nothing : ip["z"]
end

"""
    solve_integer_master_over_lp_routes_and_recombined_routes!(rmp, lp_z, lp_paths, data, settings; time_limit = Inf, show_gurobi_log = false)

Solve the master as an IP over the routes of an LP solution, with column
values `lp_z` and support `lp_paths`, and the feasible routes that join its
subpaths otherwise at charging stations (see
`get_paths_by_recombining_subpaths_at_charging_stations`). Such a route is
added to the master unless it is a column already, which the IP may use even
if its LP value is 0. Every other column with LP value 0 is excluded. When
the arc flows of the LP solution are integral, a solution of the IP with the
LP's arcs has the LP value. Return the column values of the best solution
found within `time_limit` seconds, or `nothing` if none was found. With
`show_gurobi_log`, Gurobi's log of the IP solve is printed.
"""
function solve_integer_master_over_lp_routes_and_recombined_routes!(
    rmp::RestrictedMaster,
    lp_z::Vector{Float64},
    lp_paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    settings::ProblemSettings,
    ;
    time_limit::Float64 = Inf,
    show_gurobi_log::Bool = false,
)
    recombined_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
    recombined_column_ids = Set{Int}()
    for nodes in get_paths_by_recombining_subpaths_at_charging_stations(lp_paths, data)
        arcs = [(nodes[k-1], nodes[k]) for k in 2:length(nodes)]
        existing_id = find_active_column_id_with_arcs(rmp.pool, arcs)
        if !isnothing(existing_id)
            push!(recombined_column_ids, existing_id)
            continue
        end
        (feasible, _) = check_node_sequence_feasibility(
            nodes, data,
            ;
            use_load = settings.use_load,
            use_time_windows = settings.use_time_windows,
            charging_function = settings.charging_function,
        )
        if !feasible
            continue
        end
        p = convert_node_sequence_to_path(nodes, data, settings)
        add_path_to_generated_paths!(
            recombined_paths,
            Float64(compute_path_cost(data, p)), p,
        )
    end
    add_paths_to_master!(rmp, recombined_paths, data)
    # Columns added since the LP was solved are not excluded
    unused = [
        id
        for id in get_active_column_ids(rmp.pool)
            if (
                id ≤ length(lp_z)
                && lp_z[id] ≤ 1e-6
                && !(id in recombined_column_ids)
            )
    ]
    return solve_integer_master_excluding_columns!(
        rmp, unused,
        ;
        time_limit = time_limit,
        show_gurobi_log = show_gurobi_log,
    )
end

"""
    branch_and_price(data, graph; kwargs...)

Solve the EVRP exactly by branch-and-price on the path formulation. Each
node solves its LP relaxation by column generation (`solve_node!`):
ng-routes are tightened until the LP solution is elementary, then 2-path
cuts are added while any is violated (if `use_two_path_cuts`), then a capped
number of SR3 cut rounds is added. The 2-path cuts are shared by all nodes
and only grow; a node inherits its parent's SR3 cuts and ng-neighborhoods,
and grows its own copy of the neighborhoods, so that entries added at a node
reach only its descendants. Columns whose routes the node's neighborhoods do
not allow, whether generated at other nodes or ruled out as the node grows
its neighborhoods, are barred at the node with an upper bound of 0 (see
`activate_node_in_master!` and `solve_node!`), and kept for the nodes whose
neighborhoods allow them. With `use_load`, if a solution needs at least
L ≥ 2 routes by load ([`min_routes_by_load`](@ref)), the root starts with
the decision `routes_used ≥ L`, which all nodes inherit: it tightens the LP,
and no node is created with fewer routes, which would be infeasible but slow
to prove so by column generation. Nodes are explored best-first (lowest
bound, then deepest). A fractional node is branched on with
`select_branching_decisions`, over the levels `branching_levels`
(`DESAULNIERS_BRANCHING_LEVELS` by default). With
`use_insertion_heuristic`, a node that no known solution fits first runs the
insertion heuristic, which gives the root an upper bound and columns before
its column generation (see `BPOptions`).

Keyword arguments: those of
`solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts` for
the problem and the pricing (adaptive ng-routes are always used), and the
fields of `BPOptions`. `instance_name`, if given, is printed with the run
details at the start of the log. Returns a `BPResult`.
"""
function branch_and_price(
    data::EVRPData,
    graph::EVRPGraph,
    ;
    Env::Union{Nothing, Gurobi.Env} = nothing,
    method::String = "subpath_monodirectional",
    use_time_windows::Bool = false,
    use_load::Bool = false,
    use_nonlinear_charging::Bool = false,
    charging_function::PiecewiseLinearIncreasingConcaveFunction = montoya_charging_function(data.B),
    use_pruned_graph::Bool = true,
    prune_graph_outdegree_sequence::Vector{Int} = Int[3, 8],
    pricing_exploration_method::String = "bestfirst",
    dual_smoothing::String = "none",
    dual_smoothing_alpha::Float64 = 0.8,
    stop_on_lagrangian_bound::Bool = false,
    ngroute_neighborhood_size::Union{Int, Nothing} = nothing,
    ngroute_neighborhood_charging_size::Int = 1,
    ng_neighborhoods::Union{BitMatrix, Nothing} = nothing,
    use_two_path_cuts::Bool = true,
    max_two_path_set_size::Int = 10,
    max_two_path_cuts::Int = 20,
    use_SR3_cuts::Bool = true,
    max_SR3_cuts::Int = 5,
    randomize_cuts::Bool = false,
    max_SR3_rounds_root::Int = 10,
    max_SR3_rounds_node::Int = 2,
    SR3_tailing_off_tol::Float64 = 1e-4,
    use_IP_heuristic::Bool = false,
    IP_heuristic_every::Int = 1,
    use_insertion_heuristic::Bool = false,
    insertion_heuristic_time_limit::Float64 = 10.0,
    branching_levels::Vector{Symbol} = DESAULNIERS_BRANCHING_LEVELS,
    time_limit::Float64 = Inf,
    verbose::Integer = 1,
    show_integer_master_log::Bool = false,
    instance_name::String = "",
)
    remaining_time() = bp_options.time_limit - (time() - start_time)

    # Make the solution `paths` of cost `cost` the incumbent if it is better
    function update_incumbent_from_solution!(
        cost::Float64,
        paths::Vector{Tuple{Float64, Path}},
    )
        if cost ≥ upper_bound - 1e-6
            return false
        end
        upper_bound = cost
        incumbent = paths
        return true
    end

    # Make the solution with column values `z_values` the incumbent if it is valid and better
    function update_incumbent!(z_values::Vector{Float64})
        solution = get_integral_solution_from_column_values(z_values, rmp, data, settings)
        if isnothing(solution)
            return false
        end
        return update_incumbent_from_solution!(solution...)
    end

    # Rows of the log while `node` is solved; `node_bounds` are the bounds and
    # open nodes when it started
    function show_status_line(
        it::NamedTuple,
        node::BPNode,
        node_bounds::Tuple{Float64, Float64, Int},
    )
        if time() - last_status_time[] < 0.2
            return
        end
        last_status_time[] = time()
        row = format_log_row(
            node,
            column_generation_phase_label(it.phase), it,
            node_bounds..., time() - start_time,
            "$(it.n_columns) columns (+$(it.n_new_columns))",
        )
        # Cut to the terminal width: a wrapped line cannot be rewritten in place
        print("\r\e[2K", first(row, displaysize(stdout)[2] - 1))
        flush(stdout)
    end

    function print_iteration_row(
        it::NamedTuple,
        node::BPNode,
        node_bounds::Tuple{Float64, Float64, Int},
    )
        println(format_log_row(
            node,
            column_generation_phase_label(it.phase), it,
            node_bounds..., time() - start_time,
            "$(it.n_columns) columns (+$(it.n_new_columns))",
        ))
    end

    function print_phase_row(
        phase::NamedTuple,
        node::BPNode,
        node_bounds::Tuple{Float64, Float64, Int},
    )
        if live
            clear_status_line()
        end
        # What started the phase, for the Branch column
        note = (
            phase.phase == :ngroute ? "+$(phase.change) ng entries"
            : phase.phase == :two_path ? "+$(phase.change) 2-path cuts"
            : phase.phase == :SR3 ? "+$(phase.change) SR3 cuts"
            : ""
        )
        println(format_log_row(
            node,
            column_generation_phase_label(phase.phase), phase,
            node_bounds..., time() - start_time,
            note,
        ))
    end

    start_time = time()
    settings = ProblemSettings(
        use_load = use_load,
        use_time_windows = use_time_windows,
        charging_function = (use_nonlinear_charging ? charging_function : LinearCharging()),
    )
    options = CGOptions(
        pricing_method = parse_pricing_method(method),
        pricing_exploration_method = parse_exploration_method(pricing_exploration_method),
        dual_smoothing = parse_dual_smoothing(dual_smoothing, dual_smoothing_alpha),
        stop_on_lagrangian_bound = stop_on_lagrangian_bound,
        use_pruned_graph = use_pruned_graph,
        prune_graph_outdegree_sequence = prune_graph_outdegree_sequence,
        ngroute_neighborhood_size = ngroute_neighborhood_size,
        ngroute_neighborhood_charging_size = ngroute_neighborhood_charging_size,
        use_adaptive_ngroute = true,
        use_two_path_cuts = use_two_path_cuts,
        max_two_path_set_size = max_two_path_set_size,
        max_two_path_cuts = max_two_path_cuts,
        use_SR3_cuts = use_SR3_cuts,
        max_SR3_cuts = max_SR3_cuts,
        randomize_cuts = randomize_cuts,
        verbose = false,
    )
    bp_options = BPOptions(
        max_SR3_rounds_root = max_SR3_rounds_root,
        max_SR3_rounds_node = max_SR3_rounds_node,
        SR3_tailing_off_tol = SR3_tailing_off_tol,
        use_IP_heuristic = use_IP_heuristic,
        IP_heuristic_every = IP_heuristic_every,
        use_insertion_heuristic = use_insertion_heuristic,
        insertion_heuristic_time_limit = insertion_heuristic_time_limit,
        branching_levels = branching_levels,
        time_limit = time_limit,
        verbose = verbose,
        show_integer_master_log = show_integer_master_log,
    )
    check_branching_levels(bp_options.branching_levels)
    root_ng_neighborhoods = (
        isnothing(ng_neighborhoods)
        ? compute_ngroute_neighborhoods(data, options)
        : copy(ng_neighborhoods)
    )

    initial_paths = generate_artificial_paths(data)
    add_empty_paths!(initial_paths, data)
    pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(pool, data, p, state_pair)
    end
    rmp = build_restricted_master(data, pool; Env = Env)

    upper_bound = Inf
    incumbent = Tuple{Float64, Path}[]
    root_decisions = BranchingDecision[]
    L = use_load ? min_routes_by_load(data) : 0
    if L ≥ 2
        push!(
            root_decisions,
            BranchingDecision(:routes_used, arcs_out_of_depots(data), :ge, L),
        )
    end
    open_nodes = [BPNode(
        1, 0, 0,
        root_decisions, Set{NTuple{3, Int}}(), root_ng_neighborhoods,
        -Inf,
    )]
    n_nodes = 0
    n_created = 1
    last_IP_heuristic_node = 0  # value of `n_nodes` when the IP heuristic last ran
    status = :optimal
    node_log = NamedTuple[]
    # The status line is rewritten in place, so it is shown only on a terminal,
    # and not with a row per iteration
    live = (
        2 ≤ bp_options.verbose ≤ 3
        && stdout isa Base.TTY
    )
    last_status_time = Ref(-Inf)

    if bp_options.verbose ≥ 1
        print_branch_and_price_run_details(
            data, graph, settings, options, bp_options,
            ;
            instance_name = instance_name,
            root_decisions = root_decisions,
        )
        @printf("%2s %6s %6s %5s %10s %14s %14s   %14s %8s %12s %7s %12s %7s %6s %6s %4s %4s %4s %8s  %s\n",
            "", "Node", "Parent", "Depth", "Status", 
            "LP", "Upper bound", "Lower bound", "Gap",
            "IP heur", "IP (s)", "Ins heur", "Ins (s)",
            "Open", "CG it", "ng", "2P", "SR3", "Time (s)", "Branch")
    end

    while !isempty(open_nodes)
        if remaining_time() ≤ 0
            status = :time_limit
            break
        end
        i = argmin([(n.lower_bound, -n.depth, n.id) for n in open_nodes])
        node = open_nodes[i]
        deleteat!(open_nodes, i)
        if node_can_be_pruned(node.lower_bound, upper_bound)
            continue
        end

        g = activate_node_in_master!(rmp, node, graph, data)

        # A known solution that fits the node: the one it inherits, or the
        # incumbent. If there is none, run the insertion heuristic.
        (rows, removed_arcs) = node_branching_constraints(node, data)
        node_fitting_solution = Tuple{Float64, Path}[]
        for known_solution in (node.inherited_solution, incumbent)
            if check_solution_fits_node(known_solution, rows, removed_arcs)
                node_fitting_solution = known_solution
                break
            end
        end
        insertion_cost = NaN  # cost of the insertion heuristic's solution, if it found one
        insertion_time = NaN  # time the insertion heuristic took, if it ran at this node
        insertion_improved = false
        if (
            bp_options.use_insertion_heuristic
            && isempty(node_fitting_solution)
            && remaining_time() > 0
        )
            insertion_start = time()
            solution = run_insertion_heuristic(
                data, g, settings,
                ;
                rows = rows,
                n_starts = 1,
                time_limit = min(remaining_time(), bp_options.insertion_heuristic_time_limit),
            )
            insertion_time = time() - insertion_start
            if !isnothing(solution)
                (insertion_cost, insertion_paths) = solution
                # Its routes become columns, unless the master has them with
                # another charging schedule. They use only arcs of `g`, so
                # they need no bound at this node.
                new_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
                for (_, p) in insertion_paths
                    if isnothing(find_active_column_id_with_arcs(pool, p.arcs))
                        add_path_to_generated_paths!(
                            new_paths,
                            Float64(compute_path_cost(data, p)), p,
                        )
                    end
                end
                add_paths_to_master!(rmp, new_paths, data)
                insertion_improved = update_incumbent_from_solution!(insertion_cost, insertion_paths)
                if check_solution_fits_node(insertion_paths, rows, removed_arcs)
                    node_fitting_solution = insertion_paths
                end
            end
        end

        # Bounds and open nodes when the node starts, for its status and phase rows
        node_bounds = (
            upper_bound,
            min(node.lower_bound, minimum((n.lower_bound for n in open_nodes); init = Inf)),
            length(open_nodes),
        )
        last_status_time[] = -Inf
        # Grown by the solve; `node` keeps those it started with, in case it
        # is put back in `open_nodes`
        node_ng_neighborhoods = copy(node.ng_neighborhoods)
        result = solve_node!(
            rmp, data, g, settings, options, node_ng_neighborhoods,
            ;
            max_SR3_rounds = (
                node.depth == 0
                ? bp_options.max_SR3_rounds_root
                : bp_options.max_SR3_rounds_node
            ),
            SR3_tailing_off_tol = bp_options.SR3_tailing_off_tol,
            cutoff = objective_cutoff_for_improvement(upper_bound),
            time_limit = remaining_time(),
            on_phase = (
                bp_options.verbose ≥ 3
                ? ((phase::NamedTuple) -> print_phase_row(phase, node, node_bounds))
                : nothing
            ),
            on_iteration = (
                bp_options.verbose ≥ 4
                ? ((it::NamedTuple) -> print_iteration_row(it, node, node_bounds))
                : (
                    live
                    ? ((it::NamedTuple) -> show_status_line(it, node, node_bounds))
                    : nothing
                )
            ),
        )
        n_nodes += 1
        if node.depth == 0
            root_ng_neighborhoods = node_ng_neighborhoods
        end

        children = BPNode[]
        branched_on = ""
        improved = false
        IP_heuristic_cost = NaN  # cost of the IP heuristic's solution, if it found one
        IP_heuristic_time = NaN  # time the IP heuristic took, if it ran at this node
        if result.status == :errored
            push!(open_nodes, node)
            status = :errored
        elseif result.status == :timed_out
            push!(open_nodes, node)
            status = :time_limit
        elseif (
            result.status == :optimal
            && !node_can_be_pruned(result.objective, upper_bound)
        )
            if !result.elementary
                error(
                    "Node $(node.id): the LP solution is not elementary "
                    * "after ng-route tightening."
                )
            end
            candidate = select_branching_decisions(
                result.paths, data,
                ;
                levels = bp_options.branching_levels,
            )
            if isnothing(candidate)
                # Integral routes used, station visits and arc flows. If the
                # values are fractional, an IP over the LP's routes and those
                # that join its subpaths otherwise at stations has its value.
                z_values = result.z
                if !all(abs(v - round(v)) ≤ 1e-6 for v in z_values)
                    if (
                        live
                        && bp_options.show_integer_master_log
                    )
                        clear_status_line()
                    end
                    z_values = solve_integer_master_over_lp_routes_and_recombined_routes!(
                        rmp, result.z, result.paths,
                        data, settings,
                        ;
                        time_limit = remaining_time(),
                        show_gurobi_log = bp_options.show_integer_master_log,
                    )
                end
                if (
                    isnothing(z_values)
                    || isnothing(get_integral_solution_from_column_values(
                        z_values, rmp, data, settings,
                    ))
                )
                    error(
                        "Node $(node.id): integral routes used, station visits "
                        * "and arc flows, but no integral solution of the same "
                        * "value was found, even with the routes that join the "
                        * "subpaths of the LP solution otherwise."
                    )
                end
                improved = update_incumbent!(z_values)
                (cost, _) = get_integral_solution_from_column_values(
                    z_values, rmp, data, settings,
                )
                if abs(cost - result.objective) > 1e-6 * max(1.0, abs(cost))
                    error(
                        "Node $(node.id): integral solution of cost $cost "
                        * "differs from the LP value $(result.objective), "
                        * "even with the routes that join the subpaths of the "
                        * "LP solution otherwise."
                    )
                end
                branched_on = "integral"
            else
                if (
                    bp_options.use_IP_heuristic
                    && (
                        node.depth == 0
                        || n_nodes - last_IP_heuristic_node ≥ bp_options.IP_heuristic_every
                    )
                )
                    last_IP_heuristic_node = n_nodes
                    heuristic_start = time()
                    cyclic = [
                        id
                        for id in get_active_column_ids(pool)
                            if any(>(1), pool.columns[id].path.served)
                    ]
                    if (
                        live
                        && bp_options.show_integer_master_log
                    )
                        clear_status_line()
                    end
                    z_values = solve_integer_master_excluding_columns!(
                        rmp, cyclic;
                        time_limit = remaining_time(),
                        cutoff = objective_cutoff_for_improvement(upper_bound),
                        show_gurobi_log = bp_options.show_integer_master_log,
                    )
                    IP_heuristic_time = time() - heuristic_start
                    IP_heuristic_solution = (
                        isnothing(z_values)
                        ? nothing
                        : get_integral_solution_from_column_values(
                            z_values, rmp, data, settings,
                        )
                    )
                    if !isnothing(IP_heuristic_solution)
                        (IP_heuristic_cost, IP_heuristic_paths) = IP_heuristic_solution
                        improved = update_incumbent_from_solution!(
                            IP_heuristic_cost, IP_heuristic_paths,
                        )
                    end
                end
                if !node_can_be_pruned(result.objective, upper_bound)
                    cuts = Set(keys(rmp.SR3_constraints))
                    # The children share `node_ng_neighborhoods`: each node
                    # grows a copy of the neighborhoods it starts with
                    for decision in candidate
                        n_created += 1
                        push!(children, BPNode(
                            n_created, node.id, node.depth + 1,
                            vcat(node.decisions, decision), cuts, node_ng_neighborhoods,
                            result.objective,
                            node_fitting_solution,
                        ))
                    end
                    append!(open_nodes, children)
                    branched_on = string(candidate[1])
                end
            end
        end

        lower_bound = minimum(
            (n.lower_bound for n in open_nodes);
            init = upper_bound,
        )
        push!(node_log, (
            id = node.id, parent_id = node.parent_id, depth = node.depth,
            status = result.status, objective = result.objective,
            n_CG_iterations = result.n_CG_iterations,
            n_ngroute_expansion_rounds = result.n_ngroute_expansion_rounds,
            n_ngroute_entries = result.n_ngroute_entries,
            n_two_path_rounds = result.n_two_path_rounds,
            n_two_path_cuts = result.n_two_path_cuts,
            n_SR3_rounds = result.n_SR3_rounds,
            n_SR3_cuts = result.n_SR3_cuts,
            subpath_labels_time = result.subpath_labels_time,
            path_labels_time = result.path_labels_time,
            time_taken = result.time_taken,
            upper_bound = upper_bound, lower_bound = lower_bound,
            n_open = length(open_nodes), branched_on = branched_on,
            improved_incumbent = (
                improved
                || insertion_improved
            ),
            ran_IP_heuristic = !isnan(IP_heuristic_time),
            ran_insertion_heuristic = !isnan(insertion_time),
            IP_heuristic_cost = IP_heuristic_cost,
            IP_heuristic_time = IP_heuristic_time,
            insertion_heuristic_cost = insertion_cost,
            insertion_heuristic_time = insertion_time,
        ))
        if bp_options.verbose ≥ 1
            if live
                clear_status_line()
            end
            println(format_log_row(
                node,
                result.status, result,
                upper_bound, lower_bound, length(open_nodes),
                time() - start_time,
                branched_on,
                ;
                improved = (
                    improved
                    || insertion_improved
                ),
                markers = (
                    (isnan(IP_heuristic_time) ? "" : "H")
                    * (isnan(insertion_time) ? "" : "I")
                ),
                IP_heuristic_cost = IP_heuristic_cost,
                IP_heuristic_time = IP_heuristic_time,
                insertion_heuristic_cost = insertion_cost,
                insertion_heuristic_time = insertion_time,
            ))
        end
        if status != :optimal
            break
        end
    end

    if (
        status == :optimal
        && !isfinite(upper_bound)
    )
        status = :infeasible
    end
    lower_bound = minimum((n.lower_bound for n in open_nodes); init = upper_bound)
    gap = relative_gap(upper_bound, lower_bound)
    bp_result = BPResult(
        status, incumbent, upper_bound, lower_bound, gap,
        n_nodes, length(open_nodes), time() - start_time,
        root_ng_neighborhoods, node_log,
    )
    if bp_options.verbose ≥ 1
        println()
        show(stdout, MIME"text/plain"(), bp_result)
    end
    return bp_result
end
