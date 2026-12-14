# Unit test for the separation of 2-path cuts (src/two_path_cuts.jl):
# shortest travel times, the single-route test against brute force over the
# orders of the customers, the enumeration of connected vertex sets against
# brute force over all sets, and separation on a hand-built LP solution.
# Run from the repo root: julia --project=. test/test_two_path_cuts.jl

using Test
using Random
using Combinatorics: combinations, permutations
using ElectricRouting
using ElectricRouting: shortest_travel_times, single_route_feasible,
    connected_vertex_sets, separate_two_path_cuts

const ROOT = normpath(joinpath(@__DIR__, ".."))

data = read_evrptw_instance(
    "016_08_small_01", 10, 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
settings = ProblemSettings(use_load = true, use_time_windows = true)
τ = shortest_travel_times(data)
d = first(data.N_depots)

"A path through `nodes`, with only the fields that separation reads."
path(nodes...) = Path(
    subpaths = Subpath[], charging_arcs = ChargingArc[], served = zeros(Int, data.n_customers),
    load = 0, arcs = [(nodes[k], nodes[k+1]) for k in 1:length(nodes)-1],
)

"`data` with the time windows of the customers `cs` set to `[α, β]`."
with_windows(cs, α, β) = EVRPData(
    data;
    α = [i in cs ? α : data.α[i] for i in data.N_nodes],
    β = [i in cs ? β : data.β[i] for i in data.N_nodes],
)

"Whether some order of `K` is a feasible single route (load, time windows, horizon)."
function brute_force_feasible(K, data, settings, τ)
    settings.use_load && sum(data.d[K]) > data.C && return false
    window(j) = settings.use_time_windows ? (data.α[j], min(data.β[j], data.T)) : (0, data.T)
    start_depots = [o for o in data.N_depots if data.v_start[o] > 0]
    for order in permutations(K)
        time = minimum(τ[o, order[1]] for o in start_depots)
        feasible = true
        for k in eachindex(order)
            k > 1 && (time += τ[order[k-1], order[k]])
            (α, β) = window(order[k])
            time = max(time, α)
            if time > β
                feasible = false
                break
            end
        end
        if feasible && time + minimum(τ[order[end], e] for e in data.N_depots) ≤ data.T
            return true
        end
    end
    return false
end

@testset "Shortest travel times" begin
    @test all(τ .≤ data.t)
    @test all(
        τ[i, j] ≤ τ[i, k] + τ[k, j]
        for i in data.N_nodes, j in data.N_nodes, k in data.N_nodes
    )
end

@testset "Single-route test, $name" for (name, test_data) in [
    ("instance windows", data),
    # Windows a quarter as wide, so that more sets are infeasible
    ("narrow windows", EVRPData(
        data;
        β = [i in data.N_customers ? data.α[i] + (data.β[i] - data.α[i]) ÷ 4 : data.β[i] for i in data.N_nodes],
    )),
]
    rng = MersenneTwister(0)
    outcomes = Bool[]
    for size in 1:6, _ in 1:30
        K = randperm(rng, data.n_customers)[1:size]
        for test_settings in [settings, ProblemSettings(use_load = false, use_time_windows = true)]
            feasible = single_route_feasible(K, test_data, test_settings, τ)
            @test feasible == brute_force_feasible(K, test_data, test_settings, τ)
            push!(outcomes, feasible)
        end
    end
    # Both outcomes occur, so the comparison is not trivial
    @test any(outcomes) && !all(outcomes)
end

@testset "Single-route test, load and horizon" begin
    # Each customer of the instance can be served alone
    @test all(single_route_feasible([c], data, settings, τ) for c in data.N_customers)
    # The two largest demands exceed the capacity
    K = sortperm(data.d[data.N_customers], rev = true)[1:2]
    @test sum(data.d[K]) > data.C
    @test !single_route_feasible(K, data, settings, τ)
    @test single_route_feasible(K, data, ProblemSettings(use_load = false, use_time_windows = false), τ)
end

@testset "Connected vertex sets" begin
    # A path 1 - 2 - 3 - 4, a triangle 4 - 5 - 6, and an isolated edge 7 - 8
    edges = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 6), (7, 8)]
    neighbors = Dict{Int, Set{Int}}()
    for (i, j) in edges
        push!(get!(neighbors, i, Set{Int}()), j)
        push!(get!(neighbors, j, Set{Int}()), i)
    end
    function connected(W)
        reached = Set([W[1]])
        frontier = [W[1]]
        while !isempty(frontier)
            v = pop!(frontier)
            for u in neighbors[v]
                if u in W && !(u in reached)
                    push!(reached, u)
                    push!(frontier, u)
                end
            end
        end
        return length(reached) == length(W)
    end
    vertices = sort(collect(keys(neighbors)))
    for max_size in 1:5
        expected = Set(
            W for size in 1:max_size for W in combinations(vertices, size) if connected(W)
        )
        sets = connected_vertex_sets(neighbors, max_size)
        @test length(sets) == length(expected)
        @test Set(sets) == expected
    end
end

@testset "Separation" begin
    # Two customers that must both be served at the same time X, which each
    # can reach from a depot: no single route serves both
    (c1, c2, c3) = data.N_customers[1:3]
    X = ceil(Int, maximum(τ[o, c] for o in data.N_depots for c in (c1, c2)))
    pair_data = with_windows((c1, c2), X, X)
    # Half a route through both, and half a route to each alone: 1.5 units
    # of flow enter {c1, c2}. A route to c3 alone is not connected to them.
    lp_paths = [
        (0.5, path(d, c1, c2, d)),
        (0.5, path(d, c1, d)),
        (0.5, path(d, c2, d)),
        (1.0, path(d, c3, d)),
    ]
    cuts = separate_two_path_cuts(lp_paths, pair_data, settings)
    @test length(cuts) == 1
    (violation, W) = cuts[1]
    @test W == sort([c1, c2])
    @test violation ≈ 0.5
    # Sets already in the master, a set size of 1, or a route that can serve
    # both customers give no cut
    @test isempty(separate_two_path_cuts(lp_paths, pair_data, settings; existing = Set([W])))
    @test isempty(separate_two_path_cuts(lp_paths, pair_data, settings; max_set_size = 1))
    @test isempty(separate_two_path_cuts(lp_paths, pair_data, ProblemSettings(use_load = true)))
    # A station between the customers joins the set, which stays violated
    s = first(data.N_charging)
    station_paths = [
        (0.5, path(d, c1, s, c2, d)),
        (0.5, path(d, c1, d)),
        (0.5, path(d, c2, d)),
    ]
    cuts = separate_two_path_cuts(station_paths, pair_data, settings)
    @test Set(W for (_, W) in cuts) == Set([sort([c1, c2, s])])
    @test cuts[1][1] ≈ 0.5
    @test length(separate_two_path_cuts(station_paths, pair_data, settings; max_cuts = 0)) == 0
end
