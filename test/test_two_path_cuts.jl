# Unit test for the separation of 2-path cuts (src/two_path_cuts.jl):
# shortest travel times, the single-route test against brute force over the
# orders of the customers, the enumeration of connected vertex sets against
# brute force over all sets, separation on a hand-built LP solution, and
# 2-path cut rounds in `solve_node!` and in the column generation driver
# with every pricing method.
# Run from the repo root: julia --project=. test/test_two_path_cuts.jl

using Test
using Random
using Combinatorics: combinations, permutations
using Gurobi
using ElectricRouting
using ElectricRouting: compute_shortest_travel_times, check_single_route_can_serve_customers,
    enumerate_connected_vertex_sets, separate_two_path_cuts,
    ColumnPool, add_column!, generate_artificial_paths, add_empty_paths!,
    build_restricted_master, solve_node!

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GRB_ENV = Gurobi.Env()

data = read_evrptw_instance(
    "024_4_3_4_8_small_01", 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
settings = ProblemSettings(use_load = true, use_time_windows = true)
τ = compute_shortest_travel_times(data)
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
            feasible = check_single_route_can_serve_customers(K, test_data, test_settings, τ)
            @test feasible == brute_force_feasible(K, test_data, test_settings, τ)
            push!(outcomes, feasible)
        end
    end
    # Both outcomes occur, so the comparison is not trivial
    @test any(outcomes) && !all(outcomes)
end

@testset "Single-route test, load and horizon" begin
    # Each customer of the instance can be served alone
    @test all(check_single_route_can_serve_customers([c], data, settings, τ) for c in data.N_customers)
    # The fewest largest demands whose sum exceeds the capacity
    customers_by_demand = sortperm(data.d[data.N_customers], rev = true)
    n_over_capacity = findfirst(
        n -> sum(data.d[customers_by_demand[1:n]]) > data.C,
        1:data.n_customers,
    )
    K = customers_by_demand[1:n_over_capacity]
    @test length(K) ≥ 2
    @test sum(data.d[K]) > data.C
    @test !check_single_route_can_serve_customers(K, data, settings, τ)
    @test check_single_route_can_serve_customers(K, data, ProblemSettings(use_load = false, use_time_windows = false), τ)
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
        sets = enumerate_connected_vertex_sets(neighbors, max_size)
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

# On 024_4_3_4_8_small_05, every method proves this optimum with linear and
# with nonlinear charging, and the root LP has violated 2-path cuts with and
# without SR3 cuts
const OPTIMUM = 208850.0
node_data = read_evrptw_instance(
    "024_4_3_4_8_small_05", 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
node_graph = generate_graph_from_data(node_data)

"Solve the root LP of `node_data` with `solve_node!` and record its phases."
function solve_root(method, node_settings; kwargs...)
    options = CGOptions(; pricing_method = method, ngroute_neighborhood_size = 5, verbose = false, kwargs...)
    initial_paths = generate_artificial_paths(node_data)
    add_empty_paths!(initial_paths, node_data)
    pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(pool, node_data, p, state_pair)
    end
    rmp = build_restricted_master(node_data, pool; Env = GRB_ENV)
    phases = Symbol[]
    result = solve_node!(
        rmp, node_data, node_graph, node_settings, options,
        compute_ngroute_neighborhoods(node_data, options);
        on_phase = phase -> push!(phases, phase.phase),
    )
    return (result, phases, rmp)
end

@testset "2-path cuts in solve_node!, $(nameof(typeof(method))), $(nonlinear ? "nonlinear" : "linear")" for
    (method, nonlinear) in [
        (method, nonlinear)
        for method in [SubpathMonodirectional(), SubpathBidirectional(), PathMonodirectional(), PathBidirectional()]
        for nonlinear in [false, true]
            if !(method isa SubpathBidirectional && nonlinear)
    ]

    node_settings = ProblemSettings(
        use_load = true, use_time_windows = true,
        charging_function = nonlinear ? montoya_charging_function(node_data.B) : LinearCharging(),
    )
    (no_cuts, _, _) = solve_root(method, node_settings; use_SR3_cuts = false)
    (two_path, phases, rmp) = solve_root(method, node_settings; use_SR3_cuts = false, use_two_path_cuts = true)
    @test no_cuts.status == two_path.status == :optimal
    @test no_cuts.n_two_path_rounds == 0
    @test two_path.n_two_path_rounds == count(==(:two_path), phases) > 0
    @test length(rmp.two_path_cuts) > 0
    # The cuts are valid: they raise the LP value, but not above the optimum
    @test two_path.objective > no_cuts.objective + 1e-6
    @test two_path.objective ≤ OPTIMUM + 1e-6
    # The LP solution satisfies every cut
    @test isempty(separate_two_path_cuts(two_path.paths, node_data, node_settings))

    # With SR3 cuts too, 2-path cuts come first
    (both, phases, _) = solve_root(method, node_settings; use_two_path_cuts = true)
    @test both.status == :optimal
    @test both.objective ≤ OPTIMUM + 1e-6
    @test findfirst(==(:two_path), phases) < something(findfirst(==(:SR3), phases), length(phases) + 1)
end

@testset "2-path cuts in the column generation driver, $method" for
    method in ["subpath_monodirectional", "subpath_bidirectional", "path_monodirectional", "path_bidirectional"]

    run(; kwargs...) = solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts(
        node_data, node_graph;
        Env = GRB_ENV, method = method,
        use_time_windows = true, use_load = true,
        ngroute_neighborhood_size = 5, verbose = false,
        kwargs...,
    )
    (no_cuts_LP, _, _, _, no_cuts_params) = run(use_SR3_cuts = false)
    (LP, IP, _, _, params) = run(use_SR3_cuts = false, use_two_path_cuts = true)
    @test all(p["implemented_two_path_cuts_count"] == 0 for p in no_cuts_params)
    rounds = [p for p in params if p["method"] == "use_two_path_cuts"]
    @test !isempty(rounds)
    @test all(p["implemented_two_path_cuts_count"] > 0 for p in rounds)
    @test LP[end]["objective"] > no_cuts_LP[end]["objective"] + 1e-6
    @test LP[end]["objective"] ≤ OPTIMUM + 1e-6 ≤ IP[end]["objective"] + 2e-6

    # With SR3 cuts too, no SR3 round comes before the first 2-path round
    (LP, _, _, _, params) = run(use_two_path_cuts = true)
    methods = [p["method"] for p in params]
    @test findfirst(==("use_two_path_cuts"), methods) < something(findfirst(==("use_SR3_cuts"), methods), length(methods) + 1)
    @test LP[end]["objective"] ≤ OPTIMUM + 1e-6
end
