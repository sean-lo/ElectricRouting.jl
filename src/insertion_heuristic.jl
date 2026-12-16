using Random
using Graphs

"""
Multi-start regret insertion heuristic for primal solutions
(`run_insertion_heuristic`), with the helpers that branch-and-price uses to
tell whether a solution fits a node (`check_solution_fits_node`).

A route is a node sequence from a start depot to an end depot. There is one
route per vehicle, starting at its depot in `data.V`; a route with no
customer is either the empty self-loop `[a, a]`, or, for a route that must
end at another depot `b`, a chain of stations from `a` to `b`
(`build_initial_routes_meeting_end_depot_requirements`). Customers are
inserted one at a time by regret-2 insertion (Potvin & Rousseau 1993): the
customer inserted next is the one whose cheapest insertion over all routes
beats its second-cheapest by the most. An insertion is a candidate only if it
uses arcs of the graph, keeps the load within capacity, does not push an
arc-set row away from its bound (see `check_route_change_respects_rows`) and
leaves the route feasible (`check_node_sequence_feasibility`). The customer
is linked to each neighbor directly or through a charging station, and if
the route runs out of charge, stations are inserted elsewhere
(`find_cheapest_station_repair`, `find_greedy_multi_station_repair`).
Feasibility is decided exactly, after cheap necessary tests
(`check_node_sequence_passes_quick_tests`).
"""

"Travel cost of the route `nodes`."
compute_route_travel_cost(nodes::Vector{Int}, data::EVRPData) = data.travel_cost_coeff * sum(
    (data.c[nodes[k], nodes[k+1]] for k in 1:length(nodes)-1);
    init = 0,
)

"Number of arcs of the route `nodes` in `row.arcs`."
count_arc_set_row_usage_of_route(row::ArcSetRow, nodes::Vector{Int}) = count(
    (k::Int) -> (nodes[k], nodes[k+1]) in row.arcs,
    1:length(nodes)-1,
)

"Number of arcs of the routes `routes` in each row of `rows`."
compute_arc_set_row_usage_of_routes(rows::Vector{ArcSetRow}, routes::Vector{Vector{Int}}) = Int[
    sum((count_arc_set_row_usage_of_route(row, route) for route in routes); init = 0)
    for row in rows
]

"""
    count_arc_set_row_usage(row, paths)

Number of times the routes `paths`, given as `(value, path)`, use the arcs of
`row`, weighted by their values: the left-hand side of the master row.
"""
count_arc_set_row_usage(row::ArcSetRow, paths::Vector{Tuple{Float64, Path}}) = sum(
    (val * compute_arc_set_coefficient(row, p) for (val, p) in paths);
    init = 0.0,
)

"""
    check_solution_fits_node(paths, rows, removed_arcs)

Whether the solution `paths`, given as `(value, path)`, satisfies the
branching decisions of a node: no route uses an arc of `removed_arcs`, and
every arc-set row of `rows` holds. An empty solution fits no node.
"""
function check_solution_fits_node(
    paths::Vector{Tuple{Float64, Path}},
    rows::AbstractSet{ArcSetRow},
    removed_arcs::Set{Tuple{Int, Int}},
)
    if isempty(paths)
        return false
    end
    for (_, p) in paths
        if any(in(removed_arcs), p.arcs)
            return false
        end
    end
    for row in rows
        usage = count_arc_set_row_usage(row, paths)
        if (
            row.sense == :ge
            && usage < row.rhs - 1e-6
        )
            return false
        end
        if (
            row.sense == :le
            && usage > row.rhs + 1e-6
        )
            return false
        end
    end
    return true
end

"""
    check_route_change_respects_rows(old_nodes, new_nodes, rows, usage)

Whether replacing the route `old_nodes` by `new_nodes` keeps the arc-set rows
`rows`, whose current left-hand sides are `usage`, as satisfied as they were:
it does not push a `:le` row above its bound unless it lowers it, and does not
push a `:ge` row below its bound unless it raises it. A row already violated
may stay violated.
"""
function check_route_change_respects_rows(
    old_nodes::Vector{Int},
    new_nodes::Vector{Int},
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
)
    for (i, row) in enumerate(rows)
        new_usage = (
            usage[i]
            - count_arc_set_row_usage_of_route(row, old_nodes)
            + count_arc_set_row_usage_of_route(row, new_nodes)
        )
        if (
            row.sense == :le
            && new_usage > row.rhs
            && new_usage > usage[i]
        )
            return false
        end
        if (
            row.sense == :ge
            && new_usage < row.rhs
            && new_usage < usage[i]
        )
            return false
        end
    end
    return true
end

"""
    check_node_sequence_passes_quick_tests(nodes, data, settings)

Necessary conditions for the route `nodes` to be feasible, as
`(time_ok, charge_ok)`:
- `time_ok`: the route meets the time windows (or the horizon `T`) when it
  never charges. Charging only delays the route, so a route that fails this
  is infeasible whatever stations it visits.
- `charge_ok`: no stretch between two charging points (stations, or the
  depots at the ends) uses more than `B`. A route that fails this may be
  repaired by visiting a station.
"""
function check_node_sequence_passes_quick_tests(
    nodes::Vector{Int},
    data::EVRPData,
    settings::ProblemSettings,
)
    current_time = 0.0
    charge_used = 0.0
    charge_ok = true
    for k in 2:length(nodes)
        (i, j) = (nodes[k-1], nodes[k])
        current_time += data.t[i, j]
        if settings.use_time_windows
            current_time = max(current_time, Float64(data.α[j]))
            if current_time > data.β[j] + TIME_CHARGE_TOL
                return (false, charge_ok)
            end
        end
        if current_time > data.T + TIME_CHARGE_TOL
            return (false, charge_ok)
        end
        charge_used += data.q[i, j]
        if charge_used > data.B + TIME_CHARGE_TOL
            charge_ok = false
        end
        if j in data.N_charging
            charge_used = 0.0
        end
    end
    return (true, charge_ok)
end

"Whether the route `nodes` is feasible under `settings` (load, time windows, charge)."
check_route_feasibility(nodes::Vector{Int}, data::EVRPData, settings::ProblemSettings) = first(
    check_node_sequence_feasibility(
        nodes, data;
        use_load = settings.use_load,
        use_time_windows = settings.use_time_windows,
        charging_function = settings.charging_function,
    )
)

"""
    find_cheapest_station_repair(old_nodes, candidate, position, data, graph,
        settings, rows, usage)

The cheapest feasible route obtained by inserting one charging station into
`candidate`, the route `old_nodes` with a customer inserted at `position`, as
`(cost, nodes)`, or `nothing` if there is none. The station goes between the
last charging point (station or start depot) before the customer and the
first one after it, on arcs of `graph`, without pushing a row of `rows` away
from its bound. Candidates are tried from the cheapest detour, so the first
feasible one is returned.
"""
function find_cheapest_station_repair(
    old_nodes::Vector{Int},
    candidate::Vector{Int},
    position::Int,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
)
    is_charging_point(i::Int) = (
        i in data.N_charging
        || i in data.N_depots
    )

    first_gap = findlast(is_charging_point, candidate[1:position-1])
    last_gap = position - 1 + findfirst(is_charging_point, candidate[position+1:end])
    repairs = Tuple{Int, Int, Int}[]  # (detour cost, gap, station)
    for gap in first_gap:last_gap, s in data.N_charging
        (a, b) = (candidate[gap], candidate[gap+1])
        if (
            s == a
            || s == b
            || !((a, s) in graph.A)
            || !((s, b) in graph.A)
        )
            continue
        end
        detour = data.travel_cost_coeff * (data.c[a, s] + data.c[s, b] - data.c[a, b])
        push!(repairs, (detour, gap, s))
    end
    sort!(repairs)
    for (_, gap, s) in repairs
        repaired = vcat(candidate[1:gap], s, candidate[gap+1:end])
        if !check_route_change_respects_rows(old_nodes, repaired, rows, usage)
            continue
        end
        (time_ok, charge_ok) = check_node_sequence_passes_quick_tests(repaired, data, settings)
        if (
            !time_ok
            || !charge_ok
        )
            continue
        end
        if check_route_feasibility(repaired, data, settings)
            return (compute_route_travel_cost(repaired, data), repaired)
        end
    end
    return nothing
end

"""
    find_greedy_multi_station_repair(old_nodes, candidate, data, graph,
        settings, rows, usage; max_added_stations = 3)

A feasible route obtained by inserting up to `max_added_stations` charging
stations into `candidate` (the route `old_nodes` with a customer inserted),
as `(cost, nodes)`, or `nothing`. Used when no single station repairs it
(`find_cheapest_station_repair`), e.g. when a customer far from every depot
needs a station on each side. Greedy: while some stretch between charging
points uses more than `B`, insert, before the first arc where it runs out,
the station with the cheapest detour that the start of the stretch can
reach and that keeps the route within its time windows when it never
charges. The result must then pass the exact check and the rows.
"""
function find_greedy_multi_station_repair(
    old_nodes::Vector{Int},
    candidate::Vector{Int},
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
    ;
    max_added_stations::Int = 3,
)
    nodes = candidate
    for _ in 1:max_added_stations
        # The first arc where the charge runs out, and where its stretch starts
        stretch_start = 1
        charge_used = 0.0
        failure = 0
        for k in 2:length(nodes)
            charge_used += data.q[nodes[k-1], nodes[k]]
            if charge_used > data.B + TIME_CHARGE_TOL
                failure = k
                break
            end
            if nodes[k] in data.N_charging
                charge_used = 0.0
                stretch_start = k
            end
        end
        if failure == 0
            break
        end

        best = nothing
        charge_to_gap = 0.0  # charge used from the stretch start to nodes[gap]
        for gap in stretch_start:failure-1
            if gap > stretch_start
                charge_to_gap += data.q[nodes[gap-1], nodes[gap]]
            end
            for s in data.N_charging
                (a, b) = (nodes[gap], nodes[gap+1])
                if (
                    s == a
                    || s == b
                    || !((a, s) in graph.A)
                    || !((s, b) in graph.A)
                    || charge_to_gap + data.q[a, s] > data.B + TIME_CHARGE_TOL
                )
                    continue
                end
                detour = data.travel_cost_coeff * (data.c[a, s] + data.c[s, b] - data.c[a, b])
                if (
                    !isnothing(best)
                    && detour ≥ best[1]
                )
                    continue
                end
                repaired = vcat(nodes[1:gap], s, nodes[gap+1:end])
                (time_ok, _) = check_node_sequence_passes_quick_tests(repaired, data, settings)
                if !time_ok
                    continue
                end
                best = (detour, repaired)
            end
        end
        if isnothing(best)
            return nothing
        end
        nodes = best[2]
    end

    if !check_route_change_respects_rows(old_nodes, nodes, rows, usage)
        return nothing
    end
    (time_ok, charge_ok) = check_node_sequence_passes_quick_tests(nodes, data, settings)
    if (
        !time_ok
        || !charge_ok
        || !check_route_feasibility(nodes, data, settings)
    )
        return nothing
    end
    return (compute_route_travel_cost(nodes, data), nodes)
end

"""
    find_best_insertion_into_route(u, nodes, data, graph, settings, rows, usage;
        replaced_nodes = nodes)

The cheapest feasible insertion of the customer `u` into the route `nodes`,
as `(cost increase, new nodes)`, or `nothing` if there is none. The rows
`rows` are checked against `replaced_nodes`, the route that the new route
replaces in the solution (`nodes` unless the route is built on another
one, see `build_routes_by_regret_insertion`). At each
position, `u` is linked to each neighbor either directly or through a
charging station (some customers have no arc to or from the depots), on arcs
of `graph`; these links are tried from the cheapest. A candidate that runs
out of charge is repaired by inserting stations elsewhere in the route:
`find_cheapest_station_repair` (one station, tried only when `u` is linked
directly on both sides), then `find_greedy_multi_station_repair`.
"""
function find_best_insertion_into_route(
    u::Int,
    nodes::Vector{Int},
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
    ;
    replaced_nodes::Vector{Int} = nodes,
)
    if settings.use_load
        load = sum((data.d[i] for i in nodes if i in data.N_customers); init = 0)
        if load + data.d[u] > data.C
            return nothing
        end
    end
    old_cost = compute_route_travel_cost(nodes, data)
    best = nothing
    for k in 1:length(nodes)-1
        (a, b) = (nodes[k], nodes[k+1])
        # The nodes between a and u, and between u and b: none, or a station
        left_links = Vector{Int}[
            [s]
            for s in data.N_charging
                if (
                    s != a
                    && (a, s) in graph.A
                    && (s, u) in graph.A
                )
        ]
        if (a, u) in graph.A
            push!(left_links, Int[])
        end
        right_links = Vector{Int}[
            [s]
            for s in data.N_charging
                if (
                    s != b
                    && (u, s) in graph.A
                    && (s, b) in graph.A
                )
        ]
        if (u, b) in graph.A
            push!(right_links, Int[])
        end
        # (cost increase, route, whether u is linked directly on both sides)
        candidates = Tuple{Int, Vector{Int}, Bool}[]
        for left in left_links, right in right_links
            candidate = vcat(nodes[1:k], left, u, right, nodes[k+1:end])
            push!(candidates, (
                compute_route_travel_cost(candidate, data) - old_cost,
                candidate,
                (
                    isempty(left)
                    && isempty(right)
                ),
            ))
        end
        sort!(candidates, by = first)
        for (increase, candidate, is_direct) in candidates
            # Candidates are sorted, and repairs only add to the cost
            if (
                !isnothing(best)
                && increase ≥ best[1]
            )
                break
            end
            if !check_route_change_respects_rows(replaced_nodes, candidate, rows, usage)
                continue
            end
            (time_ok, charge_ok) = check_node_sequence_passes_quick_tests(candidate, data, settings)
            if !time_ok
                continue
            end
            if (
                charge_ok
                && check_route_feasibility(candidate, data, settings)
            )
                best = (Float64(increase), candidate)
                break
            end
            repair = nothing
            if is_direct
                repair = find_cheapest_station_repair(
                    replaced_nodes, candidate, k + 1,
                    data, graph, settings, rows, usage,
                )
            end
            if isnothing(repair)
                repair = find_greedy_multi_station_repair(
                    replaced_nodes, candidate,
                    data, graph, settings, rows, usage,
                )
            end
            if isnothing(repair)
                continue
            end
            (repaired_cost, repaired) = repair
            if (
                isnothing(best)
                || repaired_cost - old_cost < best[1]
            )
                best = (Float64(repaired_cost - old_cost), repaired)
            end
        end
    end
    return best
end

"""
    find_cheapest_station_chain_between_depots(a, b, data, graph, settings)

The cheapest route from depot `a` to depot `b` that visits only charging
stations, on arcs of `graph` (the arc `(a, b)` itself if it is in `graph`),
or `nothing` if there is none or it is infeasible under `settings`. Depots
may be too far apart for one charge.
"""
function find_cheapest_station_chain_between_depots(
    a::Int,
    b::Int,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
)
    G = SimpleDiGraph{Int}(data.n_nodes)
    for (i, j) in graph.A
        if (
            (
                i == a
                || i in data.N_charging
            )
            && (
                j == b
                || j in data.N_charging
            )
        )
            add_edge!(G, i, j)
        end
    end
    nodes = enumerate_paths(dijkstra_shortest_paths(G, a, Float64.(data.c)), b)
    if (
        isempty(nodes)
        || !check_route_feasibility(nodes, data, settings)
    )
        return nothing
    end
    return nodes
end

"""
    build_initial_routes_meeting_end_depot_requirements(data, chains)

One route per vehicle, from its start depot and without customers, with end
depots such that at least `v_end[n]` routes end at each depot `n`. Each
route first ends at its start depot (the empty route). Then, while a depot
`n` needs more routes, a route ending at a depot with routes to spare is
sent to `n` instead, along `chains[(start depot, n)]` (see
`find_cheapest_station_chain_between_depots`). Among the routes that can be
sent, the one whose chain is cheapest is. Returns `nothing` if the
requirements cannot be met.
"""
function build_initial_routes_meeting_end_depot_requirements(
    data::EVRPData,
    chains::Dict{Tuple{Int, Int}, Union{Nothing, Vector{Int}}},
)
    starts = [
        depot
        for depot in sort(collect(keys(data.V)))
            for _ in data.V[depot]
    ]
    routes = [[a, a] for a in starts]
    for n in data.N_depots
        while count((route::Vector{Int}) -> route[end] == n, routes) < get(data.v_end, n, 0)
            best = nothing
            for (v, route) in enumerate(routes)
                current_end = route[end]
                if (
                    current_end == n
                    || count((route2::Vector{Int}) -> route2[end] == current_end, routes) ≤ get(data.v_end, current_end, 0)
                )
                    continue
                end
                chain = (
                    starts[v] == n
                    ? [n, n]
                    : chains[(starts[v], n)]
                )
                if isnothing(chain)
                    continue
                end
                chain_cost = compute_route_travel_cost(chain, data)
                if (
                    isnothing(best)
                    || chain_cost < best[1]
                )
                    best = (chain_cost, v, chain)
                end
            end
            if isnothing(best)
                return nothing
            end
            (_, v, chain) = best
            routes[v] = copy(chain)
        end
    end
    return routes
end

"""
    build_routes_by_regret_insertion(initial_routes, chains, data, graph,
        settings, rows, noise, rng, deadline)

Insert every customer into `initial_routes` by regret-2 insertion and return
the routes, or `nothing` if some customer cannot be inserted or `time()`
passes `deadline`. The cost increase of each insertion is multiplied by a
factor drawn uniformly from [1 - `noise`, 1 + `noise`] with `rng`. The best
insertion of each customer into each route is cached and recomputed only
for the routes that change, and for all routes when a `:le` row's left-hand
side rises (other routes' insertions may then exceed it). Among identical
empty routes, only the first is a candidate: the others would tie with it and
give a regret of 0.

An empty route from depot `a` may also take a customer on a route to
another depot `b`, built on `chains[(a, b)]` (see
`find_cheapest_station_chain_between_depots`), as long as at least
`v_end[a]` other routes end at `a`: customers near a depot where no vehicle
starts can then be served by a vehicle that ends there.
"""
function build_routes_by_regret_insertion(
    initial_routes::Vector{Vector{Int}},
    chains::Dict{Tuple{Int, Int}, Union{Nothing, Vector{Int}}},
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    noise::Float64,
    rng::AbstractRNG,
    deadline::Float64,
)
    function recompute_best_insertions_into_route!(r::Int)
        current = routes[r]
        is_candidate = (
            length(current) > 2
            || r == findfirst(==(current), routes)
        )
        # The routes to insert into: the route itself and, for an empty route
        # whose start depot keeps enough routes without it, the chains from
        # its start depot to the other depots
        bases = [current]
        a = current[1]
        if (
            length(current) == 2
            && current[2] == a
            && count((route::Vector{Int}) -> route[end] == a, routes) > get(data.v_end, a, 0)
        )
            for b in data.N_depots
                if (
                    b != a
                    && !isnothing(chains[(a, b)])
                )
                    push!(bases, chains[(a, b)])
                end
            end
        end
        current_cost = compute_route_travel_cost(current, data)
        for u in unrouted
            if !is_candidate
                best_insertions[(u, r)] = nothing
                continue
            end
            best = nothing
            for base in bases
                insertion = find_best_insertion_into_route(
                    u, base,
                    data, graph, settings, rows, usage,
                    ;
                    replaced_nodes = current,
                )
                if isnothing(insertion)
                    continue
                end
                (increase, nodes) = insertion
                increase += compute_route_travel_cost(base, data) - current_cost
                if (
                    isnothing(best)
                    || increase < best[1]
                )
                    best = (increase, nodes)
                end
            end
            if isnothing(best)
                best_insertions[(u, r)] = nothing
                continue
            end
            factor = (
                noise > 0
                ? 1 + noise * (2 * rand(rng) - 1)
                : 1.0
            )
            best_insertions[(u, r)] = (best[1] * factor, best[2])
        end
    end

    routes = deepcopy(initial_routes)
    usage = compute_arc_set_row_usage_of_routes(rows, routes)
    unrouted = Set{Int}(data.N_customers)
    best_insertions = Dict{Tuple{Int, Int}, Union{Nothing, Tuple{Float64, Vector{Int}}}}()
    for r in eachindex(routes)
        recompute_best_insertions_into_route!(r)
    end

    while !isempty(unrouted)
        if time() > deadline
            return nothing
        end
        chosen = (0, 0)
        chosen_key = (-Inf, Inf)  # (regret, best cost increase)
        for u in sort(collect(unrouted))
            best = Inf
            second_best = Inf
            best_route = 0
            for r in eachindex(routes)
                insertion = best_insertions[(u, r)]
                if isnothing(insertion)
                    continue
                end
                if insertion[1] < best
                    second_best = best
                    best = insertion[1]
                    best_route = r
                elseif insertion[1] < second_best
                    second_best = insertion[1]
                end
            end
            if best_route == 0
                return nothing
            end
            regret = second_best - best
            if (
                regret > chosen_key[1]
                || (
                    regret == chosen_key[1]
                    && best < chosen_key[2]
                )
            )
                chosen = (u, best_route)
                chosen_key = (regret, best)
            end
        end

        (u, r) = chosen
        (_, new_nodes) = best_insertions[(u, r)]
        old_nodes = routes[r]
        new_usage = (
            usage
            .- Int[count_arc_set_row_usage_of_route(row, old_nodes) for row in rows]
            .+ Int[count_arc_set_row_usage_of_route(row, new_nodes) for row in rows]
        )
        le_row_rose = any(
            rows[i].sense == :le
            && new_usage[i] > usage[i]
            for i in eachindex(rows)
        )
        usage = new_usage
        routes[r] = new_nodes
        delete!(unrouted, u)
        if le_row_rose
            for r2 in eachindex(routes)
                recompute_best_insertions_into_route!(r2)
            end
            continue
        end
        recompute_best_insertions_into_route!(r)
        # An identical empty route may now be the first of its kind, or may
        # no longer leave its start depot
        for r2 in eachindex(routes)
            if routes[r2] == old_nodes
                recompute_best_insertions_into_route!(r2)
            end
        end
    end
    return routes
end

"""
    insert_station_visits_for_unmet_station_rows!(routes, data, graph,
        settings, rows, usage)

For each `:ge` row of `rows` on the arcs into one charging station `s` (a
station-visits decision) that `routes` do not meet, insert `s` at the
cheapest feasible position of any route, until the row holds or no
insertion is feasible. Updates `usage`.
"""
function insert_station_visits_for_unmet_station_rows!(
    routes::Vector{Vector{Int}},
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
)
    for (i, row) in enumerate(rows)
        targets = unique(j for (_, j) in row.arcs)
        if (
            row.sense != :ge
            || length(targets) != 1
            || !(only(targets) in data.N_charging)
        )
            continue
        end
        s = only(targets)
        while usage[i] < row.rhs
            best = nothing
            for r in eachindex(routes), k in 1:length(routes[r])-1
                nodes = routes[r]
                (a, b) = (nodes[k], nodes[k+1])
                if (
                    s == a
                    || s == b
                    || !((a, s) in graph.A)
                    || !((s, b) in graph.A)
                )
                    continue
                end
                candidate = vcat(nodes[1:k], s, nodes[k+1:end])
                increase = (
                    compute_route_travel_cost(candidate, data)
                    - compute_route_travel_cost(nodes, data)
                )
                if (
                    !isnothing(best)
                    && increase ≥ best[1]
                )
                    continue
                end
                if !check_route_change_respects_rows(nodes, candidate, rows, usage)
                    continue
                end
                (time_ok, charge_ok) = check_node_sequence_passes_quick_tests(candidate, data, settings)
                if (
                    !time_ok
                    || !charge_ok
                    || !check_route_feasibility(candidate, data, settings)
                )
                    continue
                end
                best = (increase, r, candidate)
            end
            if isnothing(best)
                break
            end
            (_, r, candidate) = best
            usage .+= (
                Int[count_arc_set_row_usage_of_route(row2, candidate) for row2 in rows]
                .- Int[count_arc_set_row_usage_of_route(row2, routes[r]) for row2 in rows]
            )
            routes[r] = candidate
        end
    end
    return
end

"""
    remove_unneeded_charging_stations!(routes, data, graph, settings, rows, usage)

Remove from `routes` each station visit whose removal leaves its route
feasible, lowers its cost, uses an arc of `graph` (or leaves an empty
self-loop route) and keeps the rows `rows` as satisfied as they were.
Updates `usage`.
"""
function remove_unneeded_charging_stations!(
    routes::Vector{Vector{Int}},
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
)
    for r in eachindex(routes)
        k = 2
        while k < length(routes[r])
            nodes = routes[r]
            if !(nodes[k] in data.N_charging)
                k += 1
                continue
            end
            candidate = vcat(nodes[1:k-1], nodes[k+1:end])
            (a, b) = (nodes[k-1], nodes[k+1])
            is_empty_self_loop = (
                length(candidate) == 2
                && a == b
            )
            if (
                (
                    !is_empty_self_loop
                    && !((a, b) in graph.A)
                )
                || compute_route_travel_cost(candidate, data) ≥ compute_route_travel_cost(nodes, data)
                || !check_route_change_respects_rows(nodes, candidate, rows, usage)
                || !check_route_feasibility(candidate, data, settings)
            )
                k += 1
                continue
            end
            usage .+= (
                Int[count_arc_set_row_usage_of_route(row, candidate) for row in rows]
                .- Int[count_arc_set_row_usage_of_route(row, nodes) for row in rows]
            )
            routes[r] = candidate
        end
    end
    return
end

"""
    move_route_end_depots_to_cheaper_depots!(routes, data, graph, settings, rows, usage)

Move the end depot of each route of `routes` to the depot that makes it
cheapest, keeping at least `v_end[n]` routes ending at each depot `n`, the
route feasible, its last arc in `graph` (an empty route may become a
self-loop) and the rows `rows` as satisfied as they were. Updates `usage`.
"""
function move_route_end_depots_to_cheaper_depots!(
    routes::Vector{Vector{Int}},
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    rows::Vector{ArcSetRow},
    usage::Vector{Int},
)
    for r in eachindex(routes)
        nodes = routes[r]
        current_end = nodes[end]
        if count((route::Vector{Int}) -> route[end] == current_end, routes) ≤ get(data.v_end, current_end, 0)
            continue
        end
        best = (compute_route_travel_cost(nodes, data), nodes)
        for m in data.N_depots
            candidate = vcat(nodes[1:end-1], m)
            is_empty_self_loop = (
                length(candidate) == 2
                && candidate[1] == m
            )
            if (
                m == current_end
                || (
                    !is_empty_self_loop
                    && !((candidate[end-1], m) in graph.A)
                )
                || compute_route_travel_cost(candidate, data) ≥ best[1]
                || !check_route_change_respects_rows(nodes, candidate, rows, usage)
                || !check_route_feasibility(candidate, data, settings)
            )
                continue
            end
            best = (compute_route_travel_cost(candidate, data), candidate)
        end
        (_, candidate) = best
        usage .+= (
            Int[count_arc_set_row_usage_of_route(row, candidate) for row in rows]
            .- Int[count_arc_set_row_usage_of_route(row, nodes) for row in rows]
        )
        routes[r] = candidate
    end
    return
end

"""
    run_insertion_heuristic(data, graph, settings; rows = Set{ArcSetRow}(),
        n_starts = 10, noise = 0.2, seed = 0, time_limit = Inf)

A feasible solution built by multi-start regret insertion, as
`(cost, paths)` with `paths` given as `(value, path)` (identical routes,
such as the empty routes of unused vehicles, are grouped with their count as
value), or `nothing` if no start inserts every customer.

Routes use only the arcs of `graph`: at a branch-and-price node, pass the
node graph, so that the arcs removed by its branching decisions are not
used. Its arc-set rows `rows` are kept as satisfied as they are (see
`check_route_change_respects_rows`); after insertion, unmet station-visit
`:ge` rows are met by inserting station visits where feasible. The solution
is valid for the problem even if it violates a row.

Start 1 is deterministic; starts 2 to `n_starts` multiply each insertion
cost by a random factor in [1 - `noise`, 1 + `noise`], drawn from
`MersenneTwister(seed + start)`. Each start then drops unneeded station
visits and moves end depots to cheaper ones. The cheapest solution is
returned. Stops starting new starts, and abandons the current one, after
`time_limit` seconds.
"""
function run_insertion_heuristic(
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    ;
    rows::AbstractSet{ArcSetRow} = Set{ArcSetRow}(),
    n_starts::Int = 10,
    noise::Float64 = 0.2,
    seed::Int = 0,
    time_limit::Float64 = Inf,
)
    deadline = time() + time_limit
    # A fixed order, so that results do not depend on the order of the set
    rows_vector = sort(
        collect(rows),
        by = (row::ArcSetRow) -> (row.sense, row.rhs, sort(collect(row.arcs))),
    )
    chains = Dict{Tuple{Int, Int}, Union{Nothing, Vector{Int}}}(
        (a, b) => find_cheapest_station_chain_between_depots(a, b, data, graph, settings)
        for a in data.N_depots
            for b in data.N_depots
                if a != b
    )
    initial_routes = build_initial_routes_meeting_end_depot_requirements(data, chains)
    if isnothing(initial_routes)
        return nothing
    end

    best = nothing
    for start in 1:n_starts
        if time() > deadline
            break
        end
        routes = build_routes_by_regret_insertion(
            initial_routes, chains,
            data, graph, settings, rows_vector,
            (start == 1 ? 0.0 : noise),
            MersenneTwister(seed + start),
            deadline,
        )
        if isnothing(routes)
            continue
        end
        usage = compute_arc_set_row_usage_of_routes(rows_vector, routes)
        insert_station_visits_for_unmet_station_rows!(
            routes,
            data, graph, settings, rows_vector, usage,
        )
        remove_unneeded_charging_stations!(
            routes,
            data, graph, settings, rows_vector, usage,
        )
        move_route_end_depots_to_cheaper_depots!(
            routes,
            data, graph, settings, rows_vector, usage,
        )
        cost = sum(compute_route_travel_cost(route, data) for route in routes)
        if (
            isnothing(best)
            || cost < best[1]
        )
            best = (cost, routes)
        end
    end
    if isnothing(best)
        return nothing
    end

    (_, routes) = best
    route_counts = Dict{Vector{Int}, Int}()
    for route in routes
        route_counts[route] = get(route_counts, route, 0) + 1
    end
    paths = [
        (Float64(n), convert_node_sequence_to_path(route, data, settings))
        for (route, n) in sort(collect(route_counts))
    ]
    (valid, errors, _) = check_solution_feasibility(
        paths, data;
        use_load = settings.use_load,
        use_time_windows = settings.use_time_windows,
        charging_function = settings.charging_function,
    )
    if !valid
        error("The insertion heuristic built an invalid solution: $(join(errors, "; "))")
    end
    cost = sum(val * compute_path_cost(data, p) for (val, p) in paths)
    return (Float64(cost), paths)
end
