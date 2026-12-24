using Pkg
Pkg.activate("$(@__DIR__)/../")

using ElectricRouting

using Glob
using Plots
using Printf


n_depots = 8
depot_pattern = "two_lines"
customer_pattern = "random_box"
charging_pattern = "grid_clipped"
customer_spread = 0.1
load_tolerance = 2.0

inverse_refueling_rate = 0.2
(ymin, ymax) = (0.0, 3.0)
xmin = 0.0
B = 20000
n_vehicles = 8

xmax_k_range = [
    (4.0, 4.0),
    (5.0, 5.0),
    (6.0, 6.0),
    (7.0, 7.0),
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
    n_charging = Int((xmax - xmin - 1) * (ymax - ymin + 1))

    filename = @sprintf(
        "%03d_%d_%d_%d_%d_%s_%02d", 
        n_customers,
        xmax, ymax, k, n_vehicles,
        time_windows_type,
        seed,
    )
    println(filename)

    data = read_evrptw_instance(
        filename,
        1,
        ;
        data_dir = "data/evrptw_multidepot",
        multidepot = true,
    )
    graph = generate_graph_from_data(data)
    p = plot_instance(
        data; 
        graph = graph,
        alpha = 0.7,
        legend = :outerbottom,
        add_text_labels = false,
    )
    Plots.plot!(
        p,
        xlabel = "x",
        ylabel = "y",
        left_margin = 1Plots.mm,
        right_margin = 1Plots.mm,
        top_margin = 1Plots.mm,
        bottom_margin = -8Plots.mm,
        size = (500, 525),
        framestyle = :box,
    )
    Plots.savefig(p, "$(@__DIR__)/../data/evrptw_multidepot/Plots/$filename.png")
    Plots.display(p)

    # One horizontal segment per customer, from the start to the end of its
    # time window, sorted by start time (ties by end time)
    customer_α = data.α[data.N_customers]
    customer_β = data.β[data.N_customers]
    customer_order = sortperm(collect(zip(customer_α, customer_β)))
    p_TW = Plots.plot(
        [customer_α[customer_order] customer_β[customer_order]]',
        [1:data.n_customers 1:data.n_customers]',
        color = :black,
        linewidth = 2,
        legend = false,
        xlabel = "Time",
        ylabel = "Customer (sorted by time window start)",
        xlims = (0, data.T),
        ylims = (0, data.n_customers + 1),
        size = (500, 500),
        framestyle = :box,
    )
    Plots.savefig(p_TW, "$(@__DIR__)/../data/evrptw_multidepot/Plots/$(filename)_TW.png")
    Plots.display(p_TW)
end
