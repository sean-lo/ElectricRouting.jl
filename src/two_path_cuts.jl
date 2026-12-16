# Separation of 2-path cuts (Kohl et al. 1999), as in Desaulniers et al.
# (2016, §4.2).
#
# Let W be a set of customers and charging stations, with at least one
# customer, such that no single route can serve all its customers. Every
# solution then has at least two routes entering W:
#
#     Σ_p (number of arcs (i, j) of p with i ∉ W, j ∈ W) z_p ≥ 2.
#
# The cut is robust: its dual is subtracted from the modified cost of every
# arc entering W (`compute_arc_modified_costs` in path_formulation.jl), so
# pricing is unchanged.
#
# Separation enumerates the sets W of at most `max_set_size` vertices that
# are connected in the support graph of the LP solution and that less than
# two units of flow enter. W gives a violated cut if its customers exceed the
# load capacity, or cannot be visited by a single route within their time
# windows: a TSP with time windows, which ignores the battery (a relaxation,
# so the cut remains valid). The paper found that also checking the battery
# found few more cuts at a much higher cost.
#
# Needs utils_core.jl only.

"Least violation, `2 −` inflow, of a 2-path cut to separate."
const TWO_PATH_VIOLATION_TOL = 1e-3

"Least flow on an arc for it to be in the support graph."
const SUPPORT_FLOW_TOL = 1e-6

"""
    compute_arc_flows(paths)

Flow on each arc in the LP solution with support `paths` (as `(value,
path)`): the sum over paths of the value times the number of times the path
uses the arc. Artificial paths are skipped.
"""
function compute_arc_flows(paths::Vector{Tuple{Float64, Path}})
    flows = Dict{Tuple{Int, Int}, Float64}()
    for (val, p) in paths
        if p.artificial
            continue
        end
        for a in p.arcs
            flows[a] = get(flows, a, 0.0) + val
        end
    end
    return flows
end

"""
    compute_shortest_travel_times(data)

Shortest travel time between each pair of nodes, through any nodes
(Floyd–Warshall on `data.t`). `data.t` comes from rounded distances, so it
may violate the triangle inequality: a route can then be faster through
another node.
"""
function compute_shortest_travel_times(data::EVRPData)
    τ = Float64.(data.t)
    for k in data.N_nodes
        for j in data.N_nodes
            for i in data.N_nodes
                τ[i, j] = min(τ[i, j], τ[i, k] + τ[k, j])
            end
        end
    end
    return τ
end

"""
    check_single_route_can_serve_customers(K, data, settings, τ)

Whether a single route can serve all the customers `K` (at most about 10),
ignoring the battery: their load is at most the capacity (if
`settings.use_load`), and some order of `K` respects their time windows (if
`settings.use_time_windows`; otherwise only the horizon `data.T`), starting
at time 0 from a depot where vehicles start and ending at any depot, with
the travel times `τ` (`compute_shortest_travel_times`).

Decided exactly by dynamic programming on the earliest time at which
service can start at the last customer of a route that has served a subset
of `K`: waiting is allowed, so the earliest time dominates.
"""
function check_single_route_can_serve_customers(
    K::Vector{Int},
    data::EVRPData,
    settings::ProblemSettings,
    τ::Matrix{Float64},
)
    get_time_window(j::Int) = (
        settings.use_time_windows
        ? (data.α[j], min(data.β[j], data.T))
        : (0, data.T)
    )

    if (
        settings.use_load
        && sum(data.d[K]) > data.C
    )
        return false
    end
    depots = get_start_depots(data)

    # earliest[S + 1, k]: the subset S (as bits) has been served, the last
    # customer being K[k]
    n = length(K)
    full = (1 << n) - 1
    earliest = fill(Inf, full + 1, n)
    for k in 1:n
        (α, β) = get_time_window(K[k])
        arrival = max(minimum(τ[o, K[k]] for o in depots), α)
        if arrival ≤ β
            earliest[(1 << (k - 1)) + 1, k] = arrival
        end
    end
    # A subset is reached only from smaller ones
    for S in 1:full, k in 1:n
        if !isfinite(earliest[S + 1, k])
            continue
        end
        for l in 1:n
            if S & (1 << (l - 1)) != 0
                continue
            end
            (α, β) = get_time_window(K[l])
            arrival = max(earliest[S + 1, k] + τ[K[k], K[l]], α)
            if arrival ≤ β
                S_next = S | (1 << (l - 1))
                earliest[S_next + 1, l] = min(earliest[S_next + 1, l], arrival)
            end
        end
    end
    return any(
        earliest[full + 1, k] + minimum(τ[K[k], d] for d in data.N_depots) ≤ data.T
        for k in 1:n
    )
end

"""
    enumerate_connected_vertex_sets(neighbors, max_size)

All sets of at most `max_size` vertices that are connected in the
undirected graph with adjacency `neighbors` (vertex => its neighbors), as
sorted vectors. Built by size, adding one neighbor at a time.
"""
function enumerate_connected_vertex_sets(neighbors::Dict{Int, Set{Int}}, max_size::Int)
    layer = [[v] for v in sort(collect(keys(neighbors)))]
    seen = Set(layer)
    for _ in 2:max_size
        next_layer = Vector{Int}[]
        for W in layer, v in W, u in neighbors[v]
            if u in W
                continue
            end
            W_next = sort!(vcat(W, u))
            if W_next in seen
                continue
            end
            push!(seen, W_next)
            push!(next_layer, W_next)
        end
        layer = next_layer
    end
    return collect(seen)
end

"""
    separate_two_path_cuts(lp_paths, data, settings; max_set_size = 10,
        max_cuts = 20, existing = Set{Vector{Int}}(), printlist = String[],
        verbose = false)

Find the 2-path cuts violated by the LP solution with support `lp_paths`
(see the top of this file), on vertex sets of customers and charging
stations of at most `max_set_size` vertices, other than the sets
`existing` (already in the master). Return at most `max_cuts` of them, the
most violated first, as `(violation, W)` for a sorted vertex set `W`.
"""
function separate_two_path_cuts(
    lp_paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    settings::ProblemSettings,
    ;
    max_set_size::Int = 10,
    max_cuts::Int = 20,
    existing::AbstractSet{Vector{Int}} = Set{Vector{Int}}(),
    printlist::Vector{String} = String[],
    verbose::Bool = false,
)
    # Support graph on customers and charging stations
    neighbors = Dict{Int, Set{Int}}()
    in_flows = Dict{Int, Vector{Tuple{Int, Float64}}}()
    for ((i, j), x) in compute_arc_flows(lp_paths)
        if x ≤ SUPPORT_FLOW_TOL
            continue
        end
        push!(get!(in_flows, j, Tuple{Int, Float64}[]), (i, x))
        if (
            i != j
            && (
                i in data.N_customers
                || i in data.N_charging
            )
            && (
                j in data.N_customers
                || j in data.N_charging
            )
        )
            push!(get!(neighbors, i, Set{Int}()), j)
            push!(get!(neighbors, j, Set{Int}()), i)
        end
    end

    τ = compute_shortest_travel_times(data)
    feasible = Dict{Vector{Int}, Bool}()
    cuts = Tuple{Float64, Vector{Int}}[]
    for W in enumerate_connected_vertex_sets(neighbors, max_set_size)
        if W in existing
            continue
        end
        K = filter(in(data.N_customers), W)
        if isempty(K)
            continue
        end
        inflow = sum(
            (
                x
                for j in W
                    for (i, x) in get(in_flows, j, Tuple{Int, Float64}[])
                        if !(i in W)
            );
            init = 0.0,
        )
        violation = 2 - inflow
        if violation ≤ TWO_PATH_VIOLATION_TOL
            continue
        end
        # Many sets differ only by stations
        if get!(
            () -> check_single_route_can_serve_customers(K, data, settings, τ),
            feasible,
            K,
        )
            continue
        end
        push!(cuts, (violation, W))
    end
    # Most violated first; ties to smaller sets, then deterministically
    sort!(
        cuts,
        by = ((violation, W)::Tuple{Float64, Vector{Int}}) -> (-violation, length(W), W),
    )
    add_message!(printlist, "Found 2-path cuts:\t\t$(length(cuts))\n", verbose)
    cuts = cuts[1:min(max_cuts, length(cuts))]
    add_message!(printlist, "Selected 2-path cuts:\t\t$(length(cuts))\n", verbose)
    return cuts
end
