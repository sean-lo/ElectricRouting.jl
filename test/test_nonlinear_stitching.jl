# Unit test for the nonlinear-charging branch of `compute_new_path` (ours).
# Run from the repo root: julia --project=. test/test_nonlinear_stitching.jl

using Test

const ROOT = normpath(joinpath(@__DIR__, ".."))
for f in [
    "utils",
    "nonlinear_charging",
    "read_evrptw_data",
    "path_formulation",
    "subpath_stitching",
]
    include(joinpath(ROOT, "src", f * ".jl"))
end

data = read_evrptw_instance(
    "016_08_small_01", 10, 1;
    multidepot = true, data_dir = joinpath(ROOT, "data", "evrptw_multidepot"),
)
graph = generate_graph_from_data(data)

# Concave charging function reaching exactly data.B: slope 2 on [0, a], slope 1 on [a, a + b]
a = data.B ÷ 4
b = data.B - 2a
g = PiecewiseLinearIncreasingConcaveFunction([a, b], [2, 1])
ginv = invert(g)
@assert g.inv_max_val == data.B

current_node = first(data.N_charging)
next_node = first(data.N_depots)

# Partial path ending at `current_node` at time 100 with charge y0 (on the slope-2 segment)
y0 = data.B ÷ 8
p = PPathLabel(
    0.0,                            # cost
    100,                            # time_end_earliest
    y0,                             # charge_end_max
    0,                              # load
    SUBPATH_VKEY_TYPE[],            # subpath_label_vkeys
    Int[],                          # charging_amounts_max
    Int[],                          # charging_amounts
    zeros(Int, data.n_customers),   # served
    [first(data.N_depots), current_node],
    falses(data.n_nodes),           # ng_fset
    falses(0),                      # cut_flabels
)

# Subpath needing y0 + 8 charge, whose latest waiting-free start is P = 110,
# so the path can charge for τ = (P - 100)⁺ = 10 time units before it.
s = SubpathLabel(
    0.0,                            # cost
    50,                             # time_taken
    0,                              # time_end_earliest
    data.T,                         # time_start_latest
    110,                            # P
    150,                            # Q
    y0 + 8,                         # charge_taken
    0,                              # load
    zeros(Int, data.n_customers),   # served
    [current_node, next_node],      # nodes
    falses(data.n_nodes),           # ng_fset
    falses(data.n_nodes),           # ng_bset
    falses(data.n_nodes),           # ng_residue
    falses(0),                      # cut_flabels
    falses(0),                      # cut_blabels
    falses(0),                      # cut_mlabels
)

@testset "compute_new_path, nonlinear charging" begin
    (feasible, new_p) = compute_new_path(
        p, data, graph, current_node, next_node, s,
        false,      # use_load
        true,       # use_time_windows
        true,       # use_nonlinear_charging
        true,       # use_ngroute
        "NoCuts",
        Float64[],
        ;
        charging_function = g,
    )
    @test feasible
    # Charge after charging for τ = 10 from y0, computed from first principles
    τ = 10
    charge_before_subpath = min(data.B, max(g(ginv(y0) + τ), s.charge_taken))
    @test charge_before_subpath == y0 + 20    # stays on the slope-2 segment
    @test new_p.charge_end_max == charge_before_subpath - s.charge_taken
    # Minimum charging time to reach s.charge_taken = y0 + 8 is 8 / 2 = 4
    @test new_p.time_end_earliest == max(s.time_end_earliest, 100 + 4 + s.time_taken)
end
