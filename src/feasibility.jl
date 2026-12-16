"""
Algorithm-independent feasibility checks for generated paths, and the
conversion of a feasible node sequence to a `Path` with a charging schedule
(`convert_node_sequence_to_path`).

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

Existence of τ is decided exactly by the forward recursion (5)-(9) of Nafstad,
Desaulniers & Stålhane (2025), on continuous time and charge. f(y) is the
earliest departure time from the current node with state of charge at least
y; it is nondecreasing, continuous and piecewise linear on an interval
[0, y_max] (a `PiecewiseLinearFunction`). Starting from f(y) = 0 on [0, B]
at the depot (leaving with less than a full battery never helps):
- travel along (i, j) (`shift_along_arc`): y ↦ f(y + q_ij) + t_ij, for
  y ∈ [0, y_max - q_ij];
- arrival at j (`clamp_time_window_forward`): max(α_j, ·), keeping only the
  part ≤ β_j (and ≤ T);
- charging at a station (`compute_charging_envelope_forward`):
  f(y) = G(y) + min_{0 ≤ y0 ≤ min(y, y_max)} (f(y0) - G(y0)) for y ∈ [0, B],
  where G = g⁻¹ is the time needed to charge from empty to y (G(y) = y for
  `LinearCharging`); it is convex for a concave g, which this recursion does
  not need.
The path is feasible iff the domain never becomes empty. Comparisons allow
the tolerance TIME_CHARGE_TOL.
"""

function check_path_feasibility(
    p::Path,
    data::EVRPData,
    ;
    use_load::Bool = true,
    use_time_windows::Bool = true,
    charging_function::ChargingFunction = LinearCharging(),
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
        if (
            i == j
            && !(i in data.N_depots)
        )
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

    return check_node_sequence_feasibility(
        nodes, data;
        use_load = use_load,
        use_time_windows = use_time_windows,
        charging_function = charging_function,
    )
end

"""
    check_node_sequence_feasibility(nodes, data; use_load = true,
        use_time_windows = true, charging_function = LinearCharging())

Whether the node sequence `nodes` meets the load capacity (i) and admits a
charging schedule that keeps the charge in [0, B] (ii) and meets the time
windows (iii), as `(feasible, reason)`. It decides (ii)-(iii) by the forward
recursion described at the top of this file. It does not check the
structure of the sequence (start and end at a depot, no depot in between):
see `check_path_feasibility`.
"""
function check_node_sequence_feasibility(
    nodes::Vector{Int},
    data::EVRPData,
    ;
    use_load::Bool = true,
    use_time_windows::Bool = true,
    charging_function::ChargingFunction = LinearCharging(),
)
    # (i) Load
    if use_load
        load = sum(data.d[node] for node in nodes if node in data.N_customers; init = 0)
        if load > data.C
            return (false, "load $load exceeds capacity $(data.C)")
        end
    end

    # (ii)-(iii) Time and charge: forward recursion on the earliest departure
    # time as a piecewise-linear function of the state of charge
    G = PiecewiseLinearFunction(invert(charging_function), data.B)
    f = PiecewiseLinearFunction([0.0, data.B], [0.0, 0.0])
    for k in 2:length(nodes)
        i, j = nodes[k-1], nodes[k]
        f = shift_along_arc(f, data.q[i, j], data.t[i, j])
        if isnothing(f)
            return (
                false,
                "not enough charge to travel from node $i to node $j (position $k)",
            )
        end
        (α, β) = use_time_windows ? (data.α[j], min(data.β[j], data.T)) : (0, data.T)
        f = clamp_time_window_forward(f, α, β)
        if isnothing(f)
            return (
                false,
                "no feasible time/charge schedule reaching node $j (position $k)",
            )
        end
        if j in data.N_charging
            f = clamp_time_window_forward(
                compute_charging_envelope_forward(f, G, data.B),
                0,
                data.T,
            )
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
    charging_function::ChargingFunction = LinearCharging(),
) where {T}
    failures = Tuple{T, Int, String}[]
    for (key, paths) in pairs(some_paths)
        for (ind, p) in enumerate(paths)
            (feasible, reason) = check_path_feasibility(
                p, data;
                use_load = use_load,
                use_time_windows = use_time_windows,
                charging_function = charging_function,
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
    charging_function::ChargingFunction = LinearCharging(),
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
            charging_function = charging_function,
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
            push!(
                errors,
                "$(starts[n]) vehicles start at depot $n, expected $(data.v_start[n])",
            )
        end
        if ends[n] < data.v_end[n] - atol
            push!(
                errors,
                "$(ends[n]) vehicles end at depot $n, expected at least $(data.v_end[n])",
            )
        end
    end
    return (isempty(errors), errors, warnings)
end

"""
    compute_charging_targets_for_node_sequence(nodes, data, G)

A feasible charging schedule for the route `nodes`, as the state of charge
to leave each station with (`NaN` at other positions). Replays the forward
recursion, keeping the earliest departure function at each position and, at
stations, the arrival function before charging. Then, backward from the end
depot reached with an empty battery, it picks at each station the arrival
charge minimizing (arrival time - G(arrival charge)), which leaves the station
with the required charge at its earliest departure time. Charging to these
targets, and not at all at a station reached with more, starting from a full
battery at time α of the start depot, then meets every time window (see
`convert_node_sequence_to_path`).
"""
function compute_charging_targets_for_node_sequence(
    nodes::Vector{Int},
    data::EVRPData,
    G::PiecewiseLinearFunction,
)
    m = length(nodes)
    arrivals = Vector{PiecewiseLinearFunction}(undef, m)
    α = Float64(data.α[nodes[1]])
    f = PiecewiseLinearFunction([0.0, data.B], [α, α])
    for k in 2:m
        i, j = nodes[k-1], nodes[k]
        f = shift_along_arc(f, data.q[i, j], data.t[i, j])
        if isnothing(f)
            error("Route $nodes runs out of charge at position $k.")
        end
        f = clamp_time_window_forward(f, data.α[j], data.β[j])
        if isnothing(f)
            error("Route $nodes misses the time window at position $k.")
        end
        arrivals[k] = f
        if j in data.N_charging
            f = clamp_time_window_forward(
                compute_charging_envelope_forward(f, G, data.B),
                data.α[j], data.β[j],
            )
        end
    end

    targets = fill(NaN, m)
    y = 0.0 # arrival charge at the end depot
    for k in m:-1:2
        j = nodes[k]
        if j in data.N_charging
            targets[k] = y
            # the arrival charge y0 ≤ y minimizing a(y0) - G(y0)
            a = arrivals[k]
            hi = min(y, a.xs[end])
            best_y0 = hi
            best = a(hi) - G(hi)
            for x in Iterators.flatten((a.xs, G.xs))
                if 0 ≤ x < hi
                    v = a(x) - G(x)
                    if v < best - 1e-9
                        (best, best_y0) = (v, x)
                    end
                end
            end
            y = best_y0
        end
        y += data.q[nodes[k-1], j]
    end
    return targets
end

"""
    convert_node_sequence_to_path(nodes, data, settings)

The `Path` of the route `nodes`, a start depot to an end depot, with the
charging schedule of `compute_charging_targets_for_node_sequence`: start at
the start depot at time α with a full battery, wait for time windows, and at
each station charge up to the target if below it. By induction along the
route, this schedule is never later and never has less charge than the one
the targets come from, so it is feasible. Time windows are ignored
(relaxed to [0, T]) if `settings.use_time_windows` is false. Errors if the
route is infeasible.
"""
function convert_node_sequence_to_path(
    nodes::Vector{Int},
    data::EVRPData,
    settings::ProblemSettings,
)
    if !settings.use_time_windows
        data = relax_time_windows(data)
    end
    G = PiecewiseLinearFunction(invert(settings.charging_function), data.B)
    targets = compute_charging_targets_for_node_sequence(nodes, data, G)

    p = Path(
        subpaths = Subpath[],
        charging_arcs = ChargingArc[],
        served = zeros(Int, data.n_customers),
        load = 0,
        arcs = NTuple{2, Int}[],
    )
    current_time = Float64(data.α[nodes[1]])
    current_charge = Float64(data.B)
    current_subpath = Subpath(
        n_customers = data.n_customers,
        starting_node = nodes[1],
        starting_time = current_time,
        starting_charge = current_charge,
        current_time = current_time,
        current_charge = current_charge,
    )
    for k in 2:length(nodes)
        i, j = nodes[k-1], nodes[k]
        current_time = max(Float64(data.α[j]), current_time + data.t[i, j])
        current_charge -= data.q[i, j]
        @assert current_time ≤ data.β[j] + TIME_CHARGE_TOL
        @assert current_charge ≥ - TIME_CHARGE_TOL
        current_subpath.current_node = j
        current_subpath.current_time = current_time
        current_subpath.current_charge = current_charge
        push!(current_subpath.arcs, (i, j))
        if settings.use_load
            current_subpath.load += data.d[j]
        end
        if j in data.N_customers
            current_subpath.served[j] += 1
        end
        if j in data.N_charging
            push!(p.subpaths, current_subpath)
            charge_end = max(current_charge, targets[k])
            time_diff = compute_charging_duration(
                settings.charging_function, current_charge, charge_end,
            )
            push!(
                p.charging_arcs,
                ChargingArc(
                    node = j,
                    time_start = current_time,
                    time_end = current_time + time_diff,
                    time_diff = time_diff,
                    charge_start = current_charge,
                    charge_end = charge_end,
                    charge_diff = charge_end - current_charge,
                ),
            )
            current_time += time_diff
            current_charge = charge_end
            @assert current_time ≤ data.β[j] + TIME_CHARGE_TOL
            current_subpath = Subpath(
                n_customers = data.n_customers,
                starting_node = j,
                starting_time = current_time,
                starting_charge = current_charge,
                current_time = current_time,
                current_charge = current_charge,
            )
        end
    end
    push!(p.subpaths, current_subpath)
    p.served = sum(s.served for s in p.subpaths)
    p.load = sum(s.load for s in p.subpaths)
    p.arcs = vcat([s.arcs for s in p.subpaths]...)
    return p
end
