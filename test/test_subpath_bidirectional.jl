# Tests for method "subpath_bidirectional": bidirectional partial-path
# labeling on subpaths generated forward. Reversed subpath labels must equal
# the labels of the reversed node sequences in the reversed instance, and
# pricing must find the same minimum reduced cost from each start depot as
# "subpath_monodirectional", with columns whose reduced cost matches their
# arcs and cuts.
# Run from the repo root: julia --project=. test/test_subpath_bidirectional.jl

using Test
using ElectricRouting
using ElectricRouting: SubpathLabel, create_new_subpath_label, compute_new_subpath,
    generate_all_subpath_labels, reverse_all_subpath_labels, prepare_cuts, count_cuts,
    compute_SR3_coefficient

const ROOT = normpath(joinpath(@__DIR__, ".."))
const DATA_DIR = joinpath(ROOT, "data", "evrptw_multidepot")

data = read_evrptw_instance("024_4_3_4_8_small_01", 1; multidepot = true, data_dir = DATA_DIR)
graph = generate_graph_from_data(data)
ng_neighborhoods = compute_ngroute_neighborhoods(data, 5, 1)
cuts = prepare_cuts(
    Dict(
        (1, 2, 3) => -2.0,
        (2, 4, 5) => -1.5,
        (3, 6, 7) => -1.0,
    ),
    data.n_nodes,
)
# Asymmetric arc costs, some negative
modified_costs = Float64.(data.c) .- 3.0 .* [
    (2i + j) % 5
    for i in 1:data.n_nodes, j in 1:data.n_nodes
]

# The reversed instance in reversed time T - τ: arc (j, i) carries the cost,
# time and charge of arc (i, j), and node i the time window [T - β_i, T - α_i].
reversed_data = EVRPData(
    data;
    c = permutedims(data.c),
    t = permutedims(data.t),
    q = permutedims(data.q),
    α = data.T .- data.β,
    β = data.T .- data.α,
)
# Reversed arcs, without pruning bounds: only the resource arithmetic is tested
reversed_graph = EVRPGraph(
    reverse(graph.G),
    Set((j, i) for (i, j) in graph.A),
    zeros(data.n_nodes),
    zeros(data.n_nodes),
)

"""
The subpath label of `nodes` in the reversed instance, built arc by arc with
`compute_new_subpath`, or `nothing` if an extension is infeasible.
"""
function build_reversed_subpath_label(
    nodes::Vector{Int},
    settings::ProblemSettings,
)
    s = create_new_subpath_label(
        nodes[1], reversed_data;
        n_cuts = count_cuts(cuts), ng_neighborhoods = ng_neighborhoods,
    )
    for k in 2:length(nodes)
        (feasible, s) = compute_new_subpath(
            s,
            reversed_data, reversed_graph,
            permutedims(modified_costs),
            nodes[k-1], nodes[k],
            settings, ng_neighborhoods, cuts,
        )
        if !feasible
            return nothing
        end
    end
    return s
end

@testset "Reversed subpath labels, $(use_time_windows ? "time windows" : "no time windows")" for
    use_time_windows in [true, false]

    settings = ProblemSettings(use_load = true, use_time_windows = use_time_windows)
    (timed_out, _, subpath_labels) = generate_all_subpath_labels(
        data, graph, modified_costs, settings, ng_neighborhoods, cuts,
    )
    @test !timed_out
    reversed_subpath_labels = reverse_all_subpath_labels(subpath_labels, data, settings)

    n_compared = 0
    for (starting_node, labels) in pairs(subpath_labels)
        for end_node in data.N_depots_charging
            reversed_bucket = reversed_subpath_labels[end_node][starting_node]
            @test length(reversed_bucket) == length(labels[end_node])
            for r in reversed_bucket
                expected = build_reversed_subpath_label(r.nodes, settings)
                @test expected !== nothing
                if expected === nothing
                    continue
                end
                @test r.cost ≈ expected.cost
                @test r.time_taken == expected.time_taken
                @test r.time_end_earliest == expected.time_end_earliest
                @test r.time_start_latest == expected.time_start_latest
                @test r.P == expected.P
                @test r.Q == expected.Q
                @test r.charge_taken == expected.charge_taken
                @test r.load == expected.load
                @test r.ng_fset == expected.ng_fset
                @test r.ng_bset == expected.ng_bset
                @test r.ng_residue == expected.ng_residue
                @test r.cut_flabels == expected.cut_flabels
                n_compared += 1
            end
        end
    end
    # Enough subpaths, through cut customers, to be a meaningful test
    @test n_compared > 100
    @test any(
        any(r.cut_flabels)
        for bucket_by_start in values(reversed_subpath_labels)
        for bucket in values(bucket_by_start)
        for r in bucket
    )
end

# Duals for pricing: each customer is worth 1.5 times half its cheapest depot
# round trip, so that many routes, through stations too, have negative
# reduced cost; and three SR3 cuts with negative duals
customer_duals = zeros(data.n_nodes)
for j in data.N_customers
    customer_duals[j] = 1.5 * minimum(
        data.c[d, j] + data.c[j, d]
        for d in data.N_depots
    ) / 2
end
pricing_modified_costs = [
    Float64(data.c[i, j]) - customer_duals[j]
    for i in 1:data.n_nodes, j in 1:data.n_nodes
]
pricing_λ = Dict(
    (1, 2, 3) => -0.3 * customer_duals[2],
    (4, 5, 6) => -0.2 * customer_duals[5],
    (2, 7, 9) => -0.25 * customer_duals[7],
)

@testset "Pricing matches subpath_monodirectional, $(use_pruned_graph ? "pruned" : "full") graph, $(use_time_windows ? "time windows" : "no time windows")" for
    use_pruned_graph in [false, true],
    use_time_windows in [true, false]

    settings = ProblemSettings(use_load = true, use_time_windows = use_time_windows)
    pricing_graph = (
        use_pruned_graph
        ? prune_graph(data, graph, pricing_modified_costs; k = 5)
        : graph
    )
    (forward, bidirectional) = [
        solve_pricing_problem(
            method,
            data, pricing_graph, settings,
            pricing_modified_costs, pricing_λ;
            ng_neighborhoods = ng_neighborhoods,
        )
        for method in [SubpathMonodirectional(), SubpathBidirectional()]
    ]
    @test !bidirectional.timed_out
    @test keys(bidirectional.min_reduced_cost) == keys(forward.min_reduced_cost)
    for (depot, min_reduced_cost) in pairs(forward.min_reduced_cost)
        @test bidirectional.min_reduced_cost[depot] ≈ min_reduced_cost atol = 1e-6
    end

    generated = [
        (c, p)
        for paths in values(bidirectional.paths)
        for (c, p) in paths
    ]
    @test !isempty(generated)
    # Some columns charge, so labels were joined at stations
    @test any(
        !isempty(p.charging_arcs)
        for (_, p) in generated
    )
    for (c, p) in generated
        @test c < 0
        rebuilt_reduced_cost = (
            sum(pricing_modified_costs[i, j] for (i, j) in p.arcs)
            - sum(λ * compute_SR3_coefficient(p, S) for (S, λ) in pairs(pricing_λ))
        )
        @test c ≈ rebuilt_reduced_cost atol = 1e-6
        (feasible, _) = check_path_feasibility(
            p, data;
            use_load = true, use_time_windows = use_time_windows,
        )
        @test feasible
    end
end

@testset "Nonlinear charging is rejected" begin
    settings = ProblemSettings(
        use_load = true, use_time_windows = true,
        charging_function = montoya_charging_function(data.B),
    )
    @test_throws ArgumentError solve_pricing_problem(
        SubpathBidirectional(),
        data, graph, settings,
        pricing_modified_costs, pricing_λ;
        ng_neighborhoods = ng_neighborhoods,
    )
end
