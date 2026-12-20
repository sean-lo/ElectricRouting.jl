# Tests for method "subpath_bidirectional": bidirectional partial-path
# labeling on subpaths generated forward.
# Run from the repo root: julia --project=. test/test_subpath_bidirectional.jl

using Test
using ElectricRouting
using ElectricRouting: SubpathLabel, create_new_subpath_label, compute_new_subpath,
    generate_all_subpath_labels, reverse_all_subpath_labels, prepare_cuts, count_cuts

const ROOT = normpath(joinpath(@__DIR__, ".."))
const DATA_DIR = joinpath(ROOT, "data", "evrptw_multidepot")

data = read_evrptw_instance("016_08_small_01", 1; multidepot = true, data_dir = DATA_DIR)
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
