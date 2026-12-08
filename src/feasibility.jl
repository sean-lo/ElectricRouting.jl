"""
Algorithm-independent feasibility checks for generated paths.

`check_path_feasibility` decides whether the node sequence of a `Path` admits
a feasible charging schedule, following Definition 1 of Jacquillat & Lo
(arXiv:2407.02640). It does not trust the times, charges or charging amounts
that the pricing algorithm stored on the path.

Definition 1: for a node sequence (n_0, ..., n_m),
    t_0 = 0,  
    b_0 = B,
    t_{k+1} = max{t_k + τ_k + t_{n_k, n_{k+1}}, α_{n_{k+1}}}   if n_k ∈ V_S,
              max{t_k + t_{n_k, n_{k+1}}, α_{n_{k+1}}}         otherwise,
    b_{k+1} = g_C(b_k, τ_k) - b_{n_k, n_{k+1}}               if n_k ∈ V_S,
              b_k - b_{n_k, n_{k+1}}                         otherwise,
and the path is feasible iff there exist charging times τ_k ≥ 0 such that
(i) the load is at most the capacity, (ii) b_k ∈ [0, B] and
(iii) t_k ∈ [α_{n_k}, β_{n_k}] for all k (α = 0, β = T at depots and stations).

Existence of τ is decided by a forward recursion over departure state of
charge, the same recursion as (5)-(9) in Nafstad, Desaulniers & Stålhane
(2025): f[y+1] is the earliest departure time from the current node with
state of charge exactly y. It is evaluated exactly on the integer grid
y ∈ 0:B. This is exact for the current model, where all times and charges are
integers and charging is linear with rate 1 (charge is measured in units of
charging time, see `read_evrptw_instance`).
"""

const INFEASIBLE_TIME = typemax(Int) ÷ 4

function check_path_feasibility(
    p::Path,
    data::EVRPData,
    ;
    use_load::Bool = true,
    use_time_windows::Bool = true,
)
    # Artificial paths are infeasible by construction; nothing to check.
    if p.artificial
        return (true, "artificial path")
    end
    if length(p.arcs) == 0
        return (false, "path has no arcs")
    end

    # Structure: consecutive arcs, self-loops only at depots,
    # start and end at a depot, no depot in between.
    for k in 2:length(p.arcs)
        if p.arcs[k-1][2] != p.arcs[k][1]
            return (false, "arcs $(p.arcs[k-1]) and $(p.arcs[k]) are not consecutive")
        end
    end
    for (i, j) in p.arcs
        if i == j && !(i in data.N_depots)
            return (false, "self-loop at non-depot node $i")
        end
    end
    nodes = get_nodes(p)
    if !(nodes[1] in data.N_depots)
        return (false, "path starts at node $(nodes[1]), not a depot")
    end
    if !(nodes[end] in data.N_depots)
        return (false, "path ends at node $(nodes[end]), not a depot")
    end
    for node in nodes[2:end-1]
        if node in data.N_depots
            return (false, "path visits depot $node in the middle")
        end
    end

    # Stored `served` matches the node sequence
    served = zeros(Int, data.n_customers)
    for node in nodes
        if node in data.N_customers
            served[node] += 1
        end
    end
    if served != p.served
        return (false, "stored `served` does not match the node sequence")
    end

    # (i) Load
    if use_load
        load = sum(data.d[node] for node in nodes if node in data.N_customers; init = 0)
        if load > data.C
            return (false, "load $load exceeds capacity $(data.C)")
        end
    end

    # (ii)-(iii) Time and charge: forward recursion on the SoC grid
    B = data.B
    f = fill(INFEASIBLE_TIME, B + 1)
    f[B + 1] = 0                        # t_0 = 0, b_0 = B
    f_tw = fill(INFEASIBLE_TIME, B + 1)
    for k in 2:length(nodes)
        i, j = nodes[k-1], nodes[k]
        e, t = data.q[i, j], data.t[i, j]
        fill!(f_tw, INFEASIBLE_TIME)
        # Travel, then time window at j:
        # arriving at j with charge y ≥ 0 means leaving i with charge y + e ≤ B.
        for y in 0:(B - e)
            dep = f[y + e + 1]
            dep == INFEASIBLE_TIME && continue
            arr = dep + t
            if use_time_windows
                arr = max(arr, data.α[j])
                arr > data.β[j] && continue
            end
            arr > data.T && continue
            f_tw[y + 1] = arr
        end
        # Charging, at charging stations only (linear, rate 1, capped at B):
        # f(y) = min( f_tw(y), min_{y0 ≤ y} f_tw(y0) + (y - y0) )
        if j in data.N_charging
            best = INFEASIBLE_TIME
            for y in 0:B
                if f_tw[y + 1] != INFEASIBLE_TIME
                    best = min(best, f_tw[y + 1] - y)
                end
                charged = (best == INFEASIBLE_TIME ? INFEASIBLE_TIME : best + y)
                f[y + 1] = min(f_tw[y + 1], charged)
                if f[y + 1] > data.T
                    f[y + 1] = INFEASIBLE_TIME
                end
            end
        else
            f .= f_tw
        end
        if all(==(INFEASIBLE_TIME), f)
            return (false, "no feasible time/charge schedule reaching node $j (position $k)")
        end
    end

    return (true, "")
end

"""
Checks every path in a collection keyed like `some_paths`.
Returns a vector of `(key, index, reason)` for the infeasible ones.
"""
function check_paths_feasibility(
    some_paths::Dict{T, Vector{Path}},
    data::EVRPData,
    ;
    use_load::Bool = true,
    use_time_windows::Bool = true,
) where {T}
    failures = Tuple{T, Int, String}[]
    for (key, paths) in pairs(some_paths)
        for (ind, p) in enumerate(paths)
            (feasible, reason) = check_path_feasibility(
                p, data;
                use_load = use_load,
                use_time_windows = use_time_windows,
            )
            if !feasible
                push!(failures, (key, ind, reason))
            end
        end
    end
    return failures
end

"""
Checks that an integer solution, given as `(value, path)` pairs (e.g.
`CGIP_results["paths"]`), is a valid EVRPTW solution:
- values are integral and no artificial path is used;
- every customer is covered at least once;
- exactly `v_start[n]` vehicles start at each depot n, and at least
  `v_end[n]` end there;
- every route is feasible (`check_path_feasibility`).

Returns `(valid, errors, warnings)`. Customers covered more than once, or
visited more than once by the same route (allowed under ng-route
relaxations), are reported as warnings: the master problem only imposes
coverage ≥ 1.
"""
function check_solution_feasibility(
    sol_paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    ;
    use_load::Bool = true,
    use_time_windows::Bool = true,
    atol::Float64 = 1e-6,
)
    errors = String[]
    warnings = String[]
    coverage = zeros(Float64, data.n_customers)
    starts = Dict(n => 0.0 for n in data.N_depots)
    ends = Dict(n => 0.0 for n in data.N_depots)
    for (val, p) in sol_paths
        if abs(val - round(val)) > atol
            push!(errors, "fractional value $val for path $(p.arcs)")
        end
        if p.artificial
            push!(errors, "artificial path used with value $val")
            continue
        end
        (feasible, reason) = check_path_feasibility(
            p, data;
            use_load = use_load,
            use_time_windows = use_time_windows,
        )
        if !feasible
            push!(errors, "infeasible route $(get_nodes(p)): $reason")
        end
        if any(>(1), p.served)
            push!(warnings, "non-elementary route $(get_nodes(p))")
        end
        coverage .+= val .* p.served
        starts[p.arcs[1][1]] = get(starts, p.arcs[1][1], 0.0) + val
        ends[p.arcs[end][2]] = get(ends, p.arcs[end][2], 0.0) + val
    end
    for i in data.N_customers
        if coverage[i] < 1 - atol
            push!(errors, "customer $i covered $(coverage[i]) times")
        elseif coverage[i] > 1 + atol
            push!(warnings, "customer $i covered $(coverage[i]) times")
        end
    end
    for n in data.N_depots
        if abs(starts[n] - data.v_start[n]) > atol
            push!(errors, "$(starts[n]) vehicles start at depot $n, expected $(data.v_start[n])")
        end
        if ends[n] < data.v_end[n] - atol
            push!(errors, "$(ends[n]) vehicles end at depot $n, expected at least $(data.v_end[n])")
        end
    end
    return (isempty(errors), errors, warnings)
end
