using DataFrames
using Distances
using Distributions
using LinearAlgebra: norm
using Printf
using Random
using StatsBase

"""
    generate_locations(; n_depots, n_customers, n_charging, depot_pattern,
        customer_pattern, charging_pattern, customer_spread, xmin, xmax, ymin,
        ymax, seed, ...)

Return the customer, depot and charging-station coordinates (scaled by `pr`),
all coordinates, and their pairwise distances.

`customer_spread` is in unscaled units (a `"random_box"` block has side 1).
With `customer_pattern = "random_box"`, each customer is at least
`customer_spread` from every depot, every charging station and every other
customer: customers are drawn one at a time in their blocks, and a draw that is
too close is redrawn. With `"random_uniform_polar"`, only customers are kept
`customer_spread` apart.
"""
function generate_locations(
    ;
    n_depots::Int,
    n_customers::Int,
    n_charging::Int,
    depot_pattern::String,
    customer_pattern::String,
    charging_pattern::String,
    customer_spread::Float64 = 1e-3,
    xmin::Float64,
    xmax::Float64,
    ymin::Float64,
    ymax::Float64,
    seed::Int,
    separate_source_sink::Bool = false,
    data_dir::String = "data/",
    pr::Float64 = 100.0,
)
    function compute_circle_coords(
        n::Int,
        xmin::Float64 = -1.0,
        xmax::Float64 = 1.0,
        ymin::Float64 = -1.0,
        ymax::Float64 = 1.0,
    )
        coords = hcat(
            [round.(collect(reim(exp(2 * pi * j * im / n))), digits = 5)
            for j in 1:n]...
        )
        unit_coords = (coords .+ 1) ./ 2 # fit into 0-1 box
        return [xmin; ymin] .+ unit_coords .* [xmax - xmin; ymax - ymin]
    end

    function get_rectangle_dimensions(
        n::Int,
    )
        a = Int(ceil(sqrt(n)))
        b = n ÷ a
        while b * a != n
            a -= 1
            b = n ÷ a
        end
        return a, b
    end

    function compute_grid_coords(
        a::Int,
        b::Int,
        xmin::Float64 = -1.0,
        xmax::Float64 = 1.0,
        ymin::Float64 = -1.0,
        ymax::Float64 = 1.0,
    )
        return hcat(
            [
                [
                    xmin + ((xmax - xmin) * i) / (a - 1), 
                    ymin + ((ymax - ymin) * j) / (b - 1),
                ]
                for i in 0:a-1, j in 0:b-1
            ]...
        )
    end

    function read_circle_packing_coords(
        n::Int,
        xmin::Float64 = -1.0,
        xmax::Float64 = 1.0,
        ymin::Float64 = -1.0,
        ymax::Float64 = 1.0,
        ;
        data_dir::String = "data/",
    )
        lines = readlines(joinpath(data_dir, "cci_coords/cci$n.txt"))
        coords = hcat(
            [
                [parse(Float64, x[2]), parse(Float64, x[3])]
                for x in split.(lines)
            ]...
        )
        unit_coords = (coords .+ 1) ./ 2 # fit into 0-1 box
        return [xmin; ymin] .+ unit_coords .* [xmax - xmin; ymax - ymin]
    end

    function sample_polar_coords(
        n::Int, 
        seed::Int,
        xmin::Float64 = -1.0,
        xmax::Float64 = 1.0,
        ymin::Float64 = -1.0,
        ymax::Float64 = 1.0,
        customer_spread::Float64 = 0.0,
    )
        Random.seed!(seed)
        unit_coords = zeros(Float64, 2, n)
        while true
            deg = rand(n) * 2 * pi
            scale = rand(n)
            coords = hcat(
                [round.(collect(reim(scale[j] * exp(deg[j] * im))), digits = 5)
                for j in 1:n]...
            )
            unit_coords = (coords .+ 1) ./ 2 # fit into 0-1 box
            d = Distances.pairwise(Euclidean(), unit_coords, dims = 2)
            if minimum(d + I * customer_spread) ≥ customer_spread
                break
            end
        end
        return [xmin; ymin] .+ unit_coords .* [xmax - xmin; ymax - ymin]
    end

    # Customer i is drawn uniformly in block mod1(i, n_blocks) (blocks are the
    # unit squares of the box, y varying fastest); a draw closer than
    # `customer_spread` to a column of `fixed_coords` or to an earlier customer
    # is redrawn.
    function sample_uniform_coords_in_blocks(
        n::Int,
        seed::Int,
        xmin::Float64,
        xmax::Float64,
        ymin::Float64,
        ymax::Float64,
        customer_spread::Float64,
        fixed_coords::Matrix{Float64},
        ;
        max_draws::Int = 10_000,
    )
        rng = MersenneTwister(seed)
        blocks = [
            [x, y] for (y, x) in Iterators.product(ymin:ymax-1, xmin:xmax-1)
        ]
        coords = zeros(Float64, 2, n)
        for i in 1:n
            corner = blocks[mod1(i, length(blocks))]
            accepted = false
            for _ in 1:max_draws
                point = corner .+ rand(rng, 2)
                if (
                    all(norm(point - f) ≥ customer_spread for f in eachcol(fixed_coords))
                    && all(norm(point - coords[:, j]) ≥ customer_spread for j in 1:i-1)
                )
                    coords[:, i] = point
                    accepted = true
                    break
                end
            end
            if !accepted
                error(
                    "Customer $i: no location found in $max_draws draws "
                    * "with customer_spread = $customer_spread."
                )
            end
        end
        return coords
    end

    if depot_pattern == "circular"
        depot_coords = compute_circle_coords(n_depots, xmin, xmax, ymin, ymax)
    elseif depot_pattern == "grid"
        (a, b) = get_rectangle_dimensions(n_depots)
        depot_coords = compute_grid_coords(a, b, xmin, xmax, ymin, ymax)
    elseif depot_pattern == "two_lines"
        # One line of depots at x = xmin and one at x = xmax, each on the
        # integer grid points from ymin to ymax. Columns alternate between the
        # two lines, starting at x = xmin, as "grid" does with 4 depots.
        n_depots_per_line = Int(ymax - ymin) + 1
        if n_depots != 2 * n_depots_per_line
            error(
                "depot_pattern = \"two_lines\" needs n_depots = "
                * "2 * (ymax - ymin + 1) = $(2 * n_depots_per_line), "
                * "got $n_depots."
            )
        end
        depot_coords = compute_grid_coords(
            2, n_depots_per_line,
            xmin, xmax, ymin, ymax,
        )
    elseif depot_pattern == "circular_packing"
        depot_coords = read_circle_packing_coords(
            n_depots,
            xmin, xmax, ymin, ymax,
            data_dir = data_dir,
        )
    end
    if separate_source_sink
        depot_coords = hcat(depot_coords, depot_coords)
    end
    
    if charging_pattern == "circular"
        charging_coords = compute_circle_coords(n_charging, xmin, xmax, ymin, ymax)
    elseif charging_pattern == "grid"
        (a, b) = get_rectangle_dimensions(n_charging)
        charging_coords = compute_grid_coords(a, b, xmin, xmax, ymin, ymax)
    elseif charging_pattern == "grid_clipped"
        a = Int(xmax - xmin + 1)
        b = Int(ymax - ymin + 1)
        charging_coords = compute_grid_coords(a, b, xmin, xmax, ymin, ymax)
        # Drop the grid points that hold a depot
        charging_coords = hcat(
            setdiff(eachcol(charging_coords), eachcol(depot_coords))...
        )
        if size(charging_coords, 2) != n_charging
            error(
                "charging_pattern = \"grid_clipped\" places "
                * "$(size(charging_coords, 2)) charging stations "
                * "(grid points without a depot), got n_charging = $n_charging."
            )
        end
    elseif charging_pattern == "circular_packing"
        charging_coords = read_circle_packing_coords(
            n_charging,
            xmin, xmax, ymin, ymax,
            data_dir = data_dir,
        )
    end

    if customer_pattern == "random_box"
        customer_coords = sample_uniform_coords_in_blocks(
            n_customers, seed, xmin, xmax, ymin, ymax, customer_spread,
            hcat(depot_coords, charging_coords),
        )
    elseif customer_pattern == "random_uniform_polar"
        customer_coords = sample_polar_coords(
            n_customers,
            seed,
            xmin, xmax, ymin, ymax,
            customer_spread,
        )
    end

    customer_coords .*= pr
    depot_coords .*= pr 
    charging_coords .*= pr 

    coords = hcat(
        customer_coords,
        depot_coords,
        charging_coords,
    )

    distances = Distances.pairwise(Euclidean(), coords, dims=2)

    return (
        customer_coords,
        depot_coords,
        charging_coords,
        coords,
        distances,
    )
end

function generate_time_windows(
    T_start::Int,
    T_end::Int,
    n_customers::Int,
    seed::Int,
    time_windows_min_width::Float64,
    time_windows_max_width::Float64,
)
    if !(
        0 <= time_windows_min_width ≤ time_windows_max_width <= 1
    )
        error("`time_windows_min_width` and `time_windows_max_width` out of bounds!")
    end
    Random.seed!(seed)
    if time_windows_min_width < time_windows_max_width
        time_window_dist = Uniform(
            time_windows_min_width * (T_end - T_start),
            time_windows_max_width * (T_end - T_start),
        )
        time_window_widths = Int.(round.(rand(time_window_dist, n_customers)))
    else
        time_window_widths = Int.(round.(time_windows_min_width * (T_end - T_start)))
    end
    time_window_posdist = Uniform(0.0, 1.0)
    time_window_pos = rand(time_window_posdist, n_customers)
    α = T_start .+ Int.(round.(
        time_window_pos .* ((T_end - T_start) .- time_window_widths)
    ))
    β = α .+ time_window_widths

    return (α, β)
end


function generate_instance(
    ;
    n_depots::Int, 
    n_customers::Int,
    n_charging::Int,
    n_vehicles::Int,
    depot_pattern::String,
    customer_pattern::String,
    charging_pattern::String,
    customer_spread::Float64,
    xmin::Float64,
    xmax::Float64,
    ymin::Float64,
    ymax::Float64,
    T::Int, # Length of time horizon
    seed::Int,
    B::Int, # Battery capacity
    inverse_refueling_rate::Float64, # Inverse refueling rate
    travel_cost_coeff::Int,
    load_tolerance::Float64,
    load_precision::Int,
    vehicle_locations::String = "random",
    time_windows_distribution::String = "random",
    time_windows_min_width::Float64 = 0.0,
    time_windows_max_width::Float64 = 1.0,
    separate_source_sink::Bool = false,
    data_dir::String = "data/",
)

    n_depots_ = (separate_source_sink ? 2 * n_depots : n_depots)
    n_nodes = n_depots_ + n_customers + n_charging

    seeds = abs.(rand(MersenneTwister(seed), Int, 6))

    N_customers = 1:n_customers
    N_depots = n_customers+1:n_customers+n_depots_
    N_vehicles = 1:n_vehicles
    N_charging = n_customers+n_depots_+1:n_customers+n_depots_+n_charging
    N_depots_charging = n_customers+1:n_customers+n_depots_+n_charging
    N_nodes = 1:n_customers+n_depots_+n_charging

    node_labels = merge(Dict(
        i => "Depot $ind" for (ind, i) in enumerate(N_depots)
    ), Dict(
        i => "Customer $ind" for (ind, i) in enumerate(N_customers)
    ), Dict(
        i => "Charging $ind" for (ind, i) in enumerate(N_charging)
    ))

    (
        customer_coords,
        depot_coords,
        charging_coords,
        coords,
        distances,
    ) = generate_locations(
        n_depots = n_depots, 
        n_customers = n_customers,
        n_charging = n_charging,
        depot_pattern = depot_pattern,
        customer_pattern = customer_pattern,
        charging_pattern = charging_pattern,
        customer_spread = customer_spread,
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        seed = seeds[1],
        separate_source_sink = separate_source_sink,
        data_dir = data_dir,
    )

    if vehicle_locations == "random"
        start_depots = StatsBase.sample(
            MersenneTwister(seeds[4]),
            N_depots, n_vehicles,
            replace = true,
        )
        V = Dict(i => findall((x::Int) -> x == i, start_depots) for i in N_depots)
        v_start = Dict(i => length(V[i]) for i in N_depots)
        v_end  = Dict(i => 1 for i in N_depots)
    elseif vehicle_locations == "gradiated"
        @assert (
            depot_pattern == "two_lines"
            || (depot_pattern == "grid" && n_depots == 4)
        )
        @assert time_windows_distribution == "gradiated"
        # Depots alternate between the left (x = xmin) and right (x = xmax)
        # sides. Vehicles are split equally among the left depots to start,
        # and among the right depots to end.
        start_depots = N_depots[1:2:n_depots]
        end_depots = N_depots[2:2:n_depots]
        if n_vehicles % length(start_depots) != 0
            error(
                "vehicle_locations = \"gradiated\" needs n_vehicles to be a "
                * "multiple of the $(length(start_depots)) start depots, "
                * "got $n_vehicles."
            )
        end
        n_vehicles_per_depot = n_vehicles ÷ length(start_depots)
        V = Dict{Int, Vector{Int}}(
            i => collect(
                (k - 1) * n_vehicles_per_depot + 1
                : k * n_vehicles_per_depot
            )
            for (k, i) in enumerate(start_depots)
        )
        for i in end_depots
            V[i] = Int[]
        end
        v_start = Dict(i => length(V[i]) for i in N_depots)
        v_end = Dict(
            i => (
                i in end_depots
                ? n_vehicles_per_depot
                : 0
            )
            for i in N_depots
        )
    end
    
    # c = Int.(round.(100 .* distances))
    # t = Int.(round.(100 .* distances)) # travel times are integer
    # q = Int.(round.(100 .* distances)) # charge costs are integer
    c = Int.(round.(distances .* 100))
    t = Int.(round.(distances .* 100))
    q = Int.(round.(distances .* 100 .* inverse_refueling_rate))

    Random.seed!(seeds[2])
    d = (rand(Truncated(Geometric(0.5), 0, 4), n_customers) .+ 1) * load_precision
    d = vcat(d, repeat([0], n_depots_ + n_charging))
    C = sum(d) * load_tolerance / n_vehicles
    C = Int(round(C / load_precision) * load_precision)

    if time_windows_distribution == "random"
        (α, β) = generate_time_windows(
            0, T, n_customers, seeds[5],
            time_windows_min_width,
            time_windows_max_width,
        )
    elseif time_windows_distribution == "gradiated"
        n_blocks = Int(round((xmax - xmin) * (ymax - ymin)))
        n_customers_block = Int(n_customers / ((xmax - xmin) * (ymax - ymin)))
        Random.seed!(seeds[5])
        seeds_TW = abs.(rand(Int, n_blocks))
        T_div = Int(round(T / (xmax - xmin)))
        α = zeros(Int, n_customers)
        β = zeros(Int, n_customers)
        for (i, (y, x)) in enumerate(Iterators.product(
            ymin:ymax-1,
            xmin:xmax-1,
        ))
            α_, β_ = generate_time_windows(
                Int(T_div * x), Int(T_div * (x+1)), n_customers_block,
                seeds_TW[i],
                time_windows_min_width,
                time_windows_max_width,
            )
            α[i:n_blocks:n_customers] .= α_
            β[i:n_blocks:n_customers] .= β_
        end
    end
    α_charge = vcat(α, repeat([0], n_depots_ + n_charging))
    β_charge = vcat(β, repeat([T], n_depots_ + n_charging))

    data = EVRPData(
        n_depots_,
        n_customers,
        n_vehicles,
        n_charging,
        n_depots_ + n_charging,
        n_nodes,
        N_customers,
        N_depots,
        N_vehicles,
        N_charging,
        N_depots_charging,
        N_nodes,
        node_labels,
        depot_pattern,
        customer_pattern,
        charging_pattern,
        xmin, 
        xmax, 
        ymin,
        ymax, 
        customer_coords,
        depot_coords,
        charging_coords,
        coords,
        distances,
        V,
        v_start,
        v_end,
        c,
        t,
        q,
        d,
        C,
        T,
        α_charge,
        β_charge,
        inverse_refueling_rate,
        Int(round(B * inverse_refueling_rate)),
        travel_cost_coeff,
    )
    return data
end


function write_instance_evrptw_format(
    data::EVRPData,
    fp::String,
    ;
    multidepot::Bool = false,
    pr::Float64 = 100.0,
)

    depot_df = DataFrame()
    depot_df[!, :StringID] = ["D$(i-data.n_customers)" for i in data.N_depots]
    depot_df[!, :Type] = ["d" for i in data.N_depots]
    depot_coords = Int.(floor.(data.depot_coords))'
    depot_df[!, :x] .= depot_coords[:,1]
    depot_df[!, :y] .= depot_coords[:,2]
    depot_df[!, :demand] .= 0
    depot_df[!, :ReadyTime] .= Int.(floor.(data.α[data.N_depots] ./ pr))
    depot_df[!, :DueDate] .= Int.(floor.(data.β[data.N_depots] ./ pr))
    depot_df[!, :ServiceTime] .= 0

    charging_df = DataFrame()
    charging_df[!, :StringID] = [
        "S$(i-data.n_customers-data.n_depots)"
        for i in data.N_charging
    ]
    charging_df[!, :Type] = ["f" for i in data.N_charging]
    charging_coords = Int.(floor.(data.charging_coords))'
    charging_df[!, :x] .= charging_coords[:,1]
    charging_df[!, :y] .= charging_coords[:,2]
    charging_df[!, :demand] .= 0
    charging_df[!, :ReadyTime] .= Int.(floor.(data.α[data.N_charging] ./ pr))
    charging_df[!, :DueDate] .= Int.(floor.(data.β[data.N_charging] ./ pr))
    charging_df[!, :ServiceTime] .= 0

    customer_df = DataFrame()
    customer_df[!, :StringID] = ["C$i" for i in data.N_customers]
    customer_df[!, :Type] = ["c" for i in data.N_customers]
    customer_coords = Int.(floor.(data.customer_coords))'
    customer_df[!, :x] .= customer_coords[:,1]
    customer_df[!, :y] .= customer_coords[:,2]
    customer_df[!, :demand] .= data.d[data.N_customers]
    customer_df[!, :ReadyTime] .= Int.(floor.(data.α[data.N_customers] ./ pr))
    customer_df[!, :DueDate] .= Int.(floor.(data.β[data.N_customers] ./ pr))
    customer_df[!, :ServiceTime] .= 0

    df = vcat(
        depot_df,
        charging_df,
        customer_df,
    )

    # Write the DataFrame to a file with fixed-width columns
    open(fp, "w") do io::IO
        for col in names(df)
            print(io, lpad(col, 10))
        end
        print(io, "\n")
        for row in eachrow(df)
            for col in names(row)
                print(io, lpad(row[col], 10))
            # println(io, rpad(row[:StringID], 10), rpad(row[:Type], 5), 
            #             lpad(row[:x], 10), lpad(row[:y], 10), 
            #             lpad(row[:demand], 10), lpad(row[:ReadyTime], 10), 
            #             lpad(row[:DueDate], 10), lpad(row[:ServiceTime], 10))
            end
            print(io, "\n")
        end
    end

    B_ = data.B ./ (pr * data.inverse_refueling_rate)
    C = data.C

    open(fp, "a+") do io::IO
        println(io, "")
        println(io, "Vehicle fuel tank capacity /$B_/")
        println(io, "Vehicle load capacity /$C/")
        println(io, "Fuel consumption rate /1.0/")
        println(io, "Inverse refueling rate /$(data.inverse_refueling_rate)/")
        println(io, "Average Velocity /1.0/")
    end

    if !multidepot
        return
    end

    open(fp, "a+") do io::IO
        println(io, "")
        println(io, "Vehicle start locations")
        for i in data.N_depots
            @printf(io, "D%d:   %2d\n", i-data.n_customers, data.v_start[i])
        end
        println(io, "Vehicle end locations")
        for i in data.N_depots
            @printf(io, "D%d:   %2d\n", i-data.n_customers, data.v_end[i])
        end
    end

    return
end
