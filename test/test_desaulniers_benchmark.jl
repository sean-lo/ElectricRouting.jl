# Unit tests for the Desaulniers et al. (2016) benchmark labels.
# Run from the repo root: julia --project=. test/test_desaulniers_benchmark.jl

using Test
using ElectricRouting
using Graphs: has_edge
using ElectricRouting: NoCuts, create_new_bpath_label, compute_new_bpath,
    reverse_data, reverse_graph

const DATA_DIR = joinpath(@__DIR__, "..", "data", "evrptw_multidepot")

# Figure 3 of Desaulniers et al. (2016): path o-1-r-2-3 with H = 50. Our
# battery is B = 4000, so all times are scaled by 80; the extension functions
# are piecewise linear and scale exactly.
const SCALE = 80

"""
Instance with the Figure 3 path laid on nodes of a real instance: depot `o`,
customers 1, 2, 3 and the first charging station `r`. Returns the data and the
node sequence.
"""
function figure3_instance(; window_3 = (190, 220))
    base = read_evrptw_instance("016_08_big_01", 10, 1; multidepot = true, data_dir = DATA_DIR)
    @assert base.B == 50 * SCALE
    o, r = first(base.N_depots), first(base.N_charging)
    nodes = [o, 1, r, 2, 3]
    t, q = copy(base.t), copy(base.q)
    α, β = copy(base.α), copy(base.β)
    for ((i, j), tij, hij) in zip(zip(nodes[1:end-1], nodes[2:end]), [45, 33, 70, 19], [18, 13, 28, 8])
        t[i, j] = t[j, i] = SCALE * tij
        q[i, j] = q[j, i] = SCALE * hij
    end
    for (i, (e, l)) in zip(nodes, [(0, 400), (60, 100), (0, 400), (165, 185), window_3])
        α[i], β[i] = SCALE * e, SCALE * l
    end
    return (EVRPData(base; t = t, q = q, α = α, β = β), nodes)
end

"""
Extend the start label at `nodes[1]` along `nodes`; return the labels, or
`nothing` as soon as an extension is infeasible.
"""
function extend_along(data, nodes)
    n = data.n_nodes
    graph = generate_graph_from_data(data)
    settings = ElectricRouting.ProblemSettings(use_load = false, use_time_windows = true)
    labels = [create_new_bpath_label(nodes[1], data)]
    for (i, j) in zip(nodes[1:end-1], nodes[2:end])
        (feasible, p) = compute_new_bpath(
            labels[end], data, graph, zeros(n, n), i, j, settings, falses(n, n), NoCuts(),
        )
        feasible || return nothing
        push!(labels, p)
    end
    return labels
end

@testset "Desaulniers et al. (2016) benchmark labels" begin

    @testset "Figure 3: forward extension functions" begin
        (data, nodes) = figure3_instance()
        labels = extend_along(data, nodes)
        @test labels !== nothing
        # (T^tMin, T^tMax, T^rtMax) at o, 1, r, 2, 3 (Figure 3 table)
        expected = [(0, 0, 0), (60, 60, 18), (93, 93, 31), (172, 185, 50), (199, 204, 50)]
        for (p, (tmin, tmax, rtmax)) in zip(labels, expected)
            @test p.time_mincharge ≈ SCALE * tmin
            @test p.time_maxcharge ≈ SCALE * tmax
            @test p.time_maxrecharge ≈ SCALE * rtmax
        end
        # S and X at the extensions out of r and 2 (Figure 3 table)
        @test labels[4].slacks[end] ≈ SCALE * 2
        @test labels[4].excesses[end] ≈ SCALE * 7
        @test labels[5].slacks[end] ≈ SCALE * 0
        @test labels[5].excesses[end] ≈ SCALE * 8
        @test labels[end].recharged == 1
    end

    @testset "reversed route is feasible in the reversed instance" begin
        (data, nodes) = figure3_instance()
        labels = extend_along(reverse_data(data), reverse(nodes))
        @test labels !== nothing
        # starts at -β of the end node, and stays within the reversed windows
        @test labels[1].time_mincharge == -data.β[nodes[end]]
        for (p, i) in zip(labels, reverse(nodes))
            @test -data.β[i] ≤ p.time_mincharge ≤ -data.α[i]
        end
    end

    @testset "infeasible route stays infeasible when reversed" begin
        # Figure 3 needs T^tMin = 199 at customer 3; close its window at 198
        (data, nodes) = figure3_instance(; window_3 = (190, 198))
        @test extend_along(data, nodes) === nothing
        @test extend_along(reverse_data(data), reverse(nodes)) === nothing
    end

    @testset "reverse_data and reverse_graph" begin
        data = read_evrptw_instance("016_08_small_01", 10, 1; multidepot = true, data_dir = DATA_DIR)
        rdata = reverse_data(data)
        @test rdata.t == permutedims(data.t)
        @test rdata.q == permutedims(data.q)
        @test rdata.c == permutedims(data.c)
        @test rdata.α == -data.β && rdata.β == -data.α
        @test reverse_data(rdata).α == data.α
        graph = generate_graph_from_data(data)
        rgraph = reverse_graph(graph, rdata)
        @test rgraph.A == Set((j, i) for (i, j) in graph.A)
        @test all(has_edge(rgraph.G, j, i) for (i, j) in graph.A)
    end
end
