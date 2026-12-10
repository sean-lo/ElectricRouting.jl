using Pkg
Pkg.activate("$(@__DIR__)/..")

include("$(@__DIR__)/../src/utils.jl")
include("$(@__DIR__)/../src/read_evrptw_data.jl")

using Glob
using Plots

"""
    unserviceable_customers(data)

Customers that no vehicle can serve on its own: no route leaves a start depot
at time 0 fully charged, reaches the customer by its due date, and then reaches
a depot by the horizon `T`, charging at depots and charging stations on the way
(one unit of time per unit of charge). Such a customer makes the instance
infeasible.

At each charging node the search tries no charge, a full charge, and just
enough charge for the next arc (before a customer: for the arc and then the
nearest charging node). So a customer it reports as unserviceable could in
principle be served by a route that charges to some other level; one it does
not report always can be served.
"""
function unserviceable_customers(data)
    chargers = collect(data.N_depots_charging)
    min_q_to_charger = [
        minimum(data.q[i, k] for k in chargers if k != i)
        for i in data.N_nodes
    ]

    # (time, charge) labels at each of `targets` reachable from `labels`
    # through charging nodes, keeping Pareto-optimal labels at charging nodes
    function reach(labels, targets)
        reached = Dict{Int, Vector{Tuple{Int, Int}}}()
        kept = Dict{Int, Vector{Tuple{Int, Int}}}()
        queue = copy(labels)
        while !isempty(queue)
            (i, t, b) = popfirst!(queue)
            if i in data.N_depots_charging
                L = get!(kept, i, Tuple{Int, Int}[])
                any(l -> l[1] ≤ t && l[2] ≥ b, L) && continue
                filter!(l -> !(t ≤ l[1] && b ≥ l[2]), L)
                push!(L, (t, b))
            end
            for j in union(chargers, targets)
                j == i && continue
                levels = [b]
                if i in data.N_depots_charging
                    need = data.q[i, j] + (j in data.N_customers ? min_q_to_charger[j] : 0)
                    append!(levels, filter(>(b), [data.B, min(data.B, need)]))
                end
                for level in levels
                    level < data.q[i, j] && continue
                    t_j = t + (level - b) + data.t[i, j]
                    t_j > data.T && continue
                    j in targets && push!(get!(reached, j, Tuple{Int, Int}[]), (t_j, level - data.q[i, j]))
                    j in data.N_depots_charging && push!(queue, (j, t_j, level - data.q[i, j]))
                end
            end
        end
        return reached
    end

    starts = [(k, 0, data.B) for k in data.N_depots if data.v_start[k] > 0]
    arrivals = reach(starts, collect(data.N_customers))
    return filter(data.N_customers) do i
        on_time = [
            (i, max(t, data.α[i]), b)
            for (t, b) in get(arrivals, i, Tuple{Int, Int}[])
                if t ≤ data.β[i]
        ]
        isempty(reach(on_time, collect(data.N_depots)))
    end
end

n_depots = 4
depot_pattern = "grid"
customer_pattern = "random_box"
charging_pattern = "grid_clipped"
# Minimum distance from a customer to any other customer, depot or charging
# station, in block units (a block has side 1)
customer_spread = 0.1
load_tolerance = 2.0

inverse_refueling_rate = 0.2
(ymin, ymax) = (0.0, 4.0)
xmin = 0.0
B = 20000
n_vehicles = 10

xmax_k_range = [
    (2.0, 6.0),
    (3.0, 7.0),
    (4.0, 8.0),
    (5.0, 9.0),
]
# density = 5.0
density_range = [
    2.0,
    3.0,
    4.0,
    5.0, 
]
# time_windows_min_width, time_windows_max_width = 0.5, 0.5
time_windows_min_max_type_width_range = [
    (0.5, 0.5, "small"),
    (1.0, 1.0, "big"),
]
seed_range = 1:5

for (
    (xmax, k),
    density,
    (
        time_windows_min_width, 
        time_windows_max_width,
        time_windows_type,
    ),
    seed,
) in Iterators.product(
    xmax_k_range,
    density_range,
    time_windows_min_max_type_width_range,
    seed_range,
)
    T = Int(B * k * (1 + inverse_refueling_rate))
    n_customers = Int(density * (xmax - xmin) * (ymax - ymin))
    n_charging = Int((xmax - xmin + 1)*(ymax - ymin + 1) - 4)


    filename = @sprintf(
        "%03d_%02d_%s_%02d", 
        n_customers,
        Int(xmax * ymax),
        time_windows_type,
        seed,
    )

    data = generate_instance(
        n_depots = n_depots,
        n_customers = n_customers,
        n_charging = n_charging,
        n_vehicles = n_vehicles,
        depot_pattern = depot_pattern,
        customer_pattern = customer_pattern,
        charging_pattern = charging_pattern,
        customer_spread = customer_spread,
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        T = T,
        seed = seed,
        B = B,
        inverse_refueling_rate = inverse_refueling_rate,
        travel_cost_coeff = 1,
        load_tolerance = load_tolerance,
        load_precision = 10,
        vehicle_locations = "gradiated",
        time_windows_distribution = "gradiated",
        time_windows_min_width = time_windows_min_width,
        time_windows_max_width = time_windows_max_width,
    )

    write_instance_evrptw_format(
        data,
        "$(@__DIR__)/../data/evrptw_multidepot/Instances/$filename.txt",
        ;
        multidepot = true,
    )

    # Check the instance as the experiments read it: writing rounds the
    # coordinates and time windows
    written_data = read_evrptw_instance(
        filename, n_vehicles, 1,
        ;
        multidepot = true,
        data_dir = "$(@__DIR__)/../data/evrptw_multidepot",
    )
    unserviceable = unserviceable_customers(written_data)
    if !isempty(unserviceable)
        error(
            "$filename is infeasible: no vehicle can serve customers "
            * "$unserviceable within their time windows and return to a depot"
        )
    end
end
