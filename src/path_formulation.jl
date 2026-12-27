using JuMP
using Gurobi
using Suppressor
using StatsBase: mean, sample
using Combinatorics
using Printf

"""
    Column(path, cost, state_pair)

A column of the master problem: 
- a route, 
- its cost, and 
- its start and end (location, time, charge) states.
"""
struct Column
    path::Path
    cost::Int
    state_pair::StatePair
end

"""
    ColumnPool()

The columns of the master problem. A column's id is its position in
`columns`, and the master's variable for it is `z[id]`. 
- Ids are stable: removing a column only sets `removed[id]`. 
- `lookup` maps a hash of a path's arcs to the ids of the columns with those arcs, 
  to find duplicates without scanning the pool.
"""
struct ColumnPool
    columns::Vector{Column}
    removed::BitVector
    lookup::Dict{UInt64, Vector{Int}}
end

ColumnPool() = ColumnPool(Column[], BitVector(), Dict{UInt64, Vector{Int}}())

get_active_column_ids(pool::ColumnPool) = findall(!, pool.removed)

count_active_columns(pool::ColumnPool) = count(!, pool.removed)

"Id of the active column whose path equals `p`, or `nothing`."
function find_active_column_id(pool::ColumnPool, p::Path)
    for id in get(pool.lookup, hash(p.arcs), Int[])
        if (
            !pool.removed[id]
            && isequal(pool.columns[id].path, p)
        )
            return id
        end
    end
    return nothing
end

"""
Id of an active, non-artificial column whose path has the arcs `arcs`, or
`nothing`. Unlike `find_active_column_id`, it ignores the charging schedule:
the same route may come with another schedule from another algorithm.
"""
function find_active_column_id_with_arcs(pool::ColumnPool, arcs::Vector{NTuple{2, Int}})
    for id in get(pool.lookup, hash(arcs), Int[])
        if (
            !pool.removed[id]
            && !pool.columns[id].path.artificial
            && pool.columns[id].path.arcs == arcs
        )
            return id
        end
    end
    return nothing
end

"Add the path `p` to the pool and return its id."
function add_column!(
    pool::ColumnPool,
    data::EVRPData,
    p::Path,
    state_pair::StatePair,
)
    push!(pool.columns, Column(p, compute_path_cost(data, p), state_pair))
    push!(pool.removed, false)
    id = length(pool.columns)
    push!(get!(pool.lookup, hash(p.arcs), Int[]), id)
    return id
end

"""
    build_state_pair_dicts(pool, z)

The active columns keyed by state pair, in id order: the dicts `some_paths`
(paths) and `z` (variables, keyed by state pair and position) that the
column generation driver returns.
"""
function build_state_pair_dicts(pool::ColumnPool, z::Vector{VariableRef})
    some_paths = Dict{StatePair, Vector{Path}}()
    z_dict = Dict{Tuple{StatePair, Int}, VariableRef}()
    for id in get_active_column_ids(pool)
        c = pool.columns[id]
        paths = get!(some_paths, c.state_pair, Path[])
        push!(paths, c.path)
        z_dict[(c.state_pair, length(paths))] = z[id]
    end
    return (some_paths, z_dict)
end

"Values of the master's variables by column id (0 for removed columns)."
get_column_values(z::Vector{VariableRef}, pool::ColumnPool) = [
    pool.removed[id] ? 0.0 : value(z[id])
    for id in eachindex(pool.columns)
]

"Whether an artificial column is used in the solution with values `z_values`."
uses_artificial_columns(z_values::Vector{Float64}, pool::ColumnPool) = any(
    z_values[id] > 1e-3
    for id in eachindex(pool.columns)
        if pool.columns[id].path.artificial
)

"Start and end states of the path `p`."
get_path_state_pair(p::Path) = (
    (
        p.subpaths[1].starting_node,
        p.subpaths[1].starting_time,
        p.subpaths[1].starting_charge,
    ),
    (
        p.subpaths[end].current_node,
        p.subpaths[end].current_time,
        p.subpaths[end].current_charge,
    ),
)

"""
    ArcSetRow(arcs, sense, rhs)

A master row on the number of times the routes use the arcs in `arcs`:
`Σ_p (number of arcs of p in arcs) z_p ≥ rhs` if `sense == :ge`, or `≤ rhs`
if `sense == :le`. Branching decisions are imposed as such rows. Two rows are
equal if their arcs, sense and right-hand side are.
"""
struct ArcSetRow
    arcs::Set{Tuple{Int, Int}}
    sense::Symbol
    rhs::Int
    function ArcSetRow(
        arcs::Union{AbstractVector{Tuple{Int, Int}}, AbstractSet{Tuple{Int, Int}}},
        sense::Symbol,
        rhs::Int,
    )
        if !(sense in (:ge, :le))
            throw(ArgumentError("sense must be :ge or :le, got :$sense"))
        end
        return new(Set{Tuple{Int, Int}}(arcs), sense, rhs)
    end
end

Base.:(==)(r1::ArcSetRow, r2::ArcSetRow) = (
    r1.arcs == r2.arcs 
    && r1.sense == r2.sense 
    && r1.rhs == r2.rhs
)
Base.hash(r::ArcSetRow, h::UInt) = hash((r.arcs, r.sense, r.rhs), h)

"""
Coefficient of the path `p` in the row `row`: the number of its arcs in
`row.arcs` (0 for artificial paths).
"""
compute_arc_set_coefficient(row::ArcSetRow, p::Path) = (
    p.artificial
    ? 0
    : count(in(row.arcs), p.arcs)
)

"""
Objective coefficient of the slack of an arc-set row: the cost of an
artificial column, so that slacks, like artificial columns, are used only
when the master is otherwise infeasible.
"""
const ARC_SET_SLACK_COST = 1e7

"""
    RestrictedMaster

The restricted master problem:
- the JuMP `model`, with rows `κ` (vehicles starting at each depot),
  `μ` (vehicles ending at each depot) and `ν` (customers covered);
- the variable `z[id]` of each column of `pool`;
- the SR3 rows by customer triple;
- the arc-set rows, each with its slack variable; and
- the 2-path cut rows by vertex set (sorted), each with its slack variable.
"""
struct RestrictedMaster
    model::Model
    z::Vector{VariableRef}
    pool::ColumnPool
    SR3_constraints::Dict{NTuple{3, Int}, ConstraintRef}
    arc_set_rows::Dict{ArcSetRow, Tuple{ConstraintRef, VariableRef}}
    two_path_cuts::Dict{Vector{Int}, Tuple{ConstraintRef, VariableRef}}
end

"""
    Duals

Optimal duals of the restricted master: `κ` and `μ` by depot, `ν` by
customer, `λ` by SR3 customer triple, `arc_set` by arc-set row and
`two_path` by 2-path cut vertex set.
"""
struct Duals
    κ::Dict{Int, Float64}
    μ::Dict{Int, Float64}
    ν::Vector{Float64}
    λ::Dict{NTuple{3, Int}, Float64}
    arc_set::Dict{ArcSetRow, Float64}
    two_path::Dict{Vector{Int}, Float64}
end

function Duals(rmp::RestrictedMaster, data::EVRPData)
    return Duals(
        Dict(zip(data.N_depots, dual.(rmp.model[:κ]).data)),
        Dict(zip(data.N_depots, dual.(rmp.model[:μ]).data)),
        dual.(rmp.model[:ν]).data,
        Dict{NTuple{3, Int}, Float64}(
            S => JuMP.dual(con)
            for (S, con) in pairs(rmp.SR3_constraints)
        ),
        Dict{ArcSetRow, Float64}(
            row => JuMP.dual(con)
            for (row, (con, _)) in pairs(rmp.arc_set_rows)
        ),
        Dict{Vector{Int}, Float64}(
            W => JuMP.dual(con)
            for (W, (con, _)) in pairs(rmp.two_path_cuts)
        ),
    )
end

"""
    combine_duals(center, duals, α)

The duals `α center + (1 − α) duals`, entry by entry, over the rows of
`duals`. A row that is not in `center` gets the dual 0 there.
"""
function combine_duals(
    center::Duals,
    duals::Duals,
    α::Float64,
)
    function combine_dicts(
        center_dict::Dict{K, Float64},
        dict::Dict{K, Float64},
    ) where {K}
        return Dict{K, Float64}(
            key => α * get(center_dict, key, 0.0) + (1 - α) * val
            for (key, val) in pairs(dict)
        )
    end

    return Duals(
        combine_dicts(center.κ, duals.κ),
        combine_dicts(center.μ, duals.μ),
        α .* center.ν .+ (1 - α) .* duals.ν,
        combine_dicts(center.λ, duals.λ),
        combine_dicts(center.arc_set, duals.arc_set),
        combine_dicts(center.two_path, duals.two_path),
    )
end

"""
    compute_arc_modified_costs(data, duals::Duals)

Arc costs minus the duals of the rows that each arc enters or leaves,
minus the duals of the arc-set rows that contain it, and minus the duals
of the 2-path cuts whose vertex set it enters.
"""
function compute_arc_modified_costs(data::EVRPData, duals::Duals)
    modified_costs = compute_arc_modified_costs(data, duals.κ, duals.μ, duals.ν)
    for (row, dual_val) in pairs(duals.arc_set), (i, j) in row.arcs
        modified_costs[i, j] -= dual_val
    end
    for (W, dual_val) in pairs(duals.two_path), j in W, i in data.N_nodes
        if !(i in W)
            modified_costs[i, j] -= dual_val
        end
    end
    return modified_costs
end

"""
    compute_path_reduced_cost(p, modified_costs, duals)

Reduced cost of the path `p` at the duals `duals`: the sum of the modified
costs `modified_costs` (`compute_arc_modified_costs(data, duals)`) of its
arcs, minus the duals of the SR3 rows that it enters.
"""
function compute_path_reduced_cost(
    p::Path,
    modified_costs::Matrix{Float64},
    duals::Duals,
)
    return (
        sum(modified_costs[i, j] for (i, j) in p.arcs)
        - sum(
            (
                λ * compute_SR3_coefficient(p, S)
                for (S, λ) in pairs(duals.λ)
            );
            init = 0.0,
        )
    )
end

"""
    compute_dual_objective(duals, data)

Value of the duals `duals` in the objective of the dual of the master: each
dual times the right-hand side of its row. At the optimal duals of the master,
this is its LP value.
"""
function compute_dual_objective(duals::Duals, data::EVRPData)
    return (
        sum(duals.κ[d] * get(data.v_start, d, 0) for d in data.N_depots)
        + sum(duals.μ[d] * get(data.v_end, d, 0) for d in data.N_depots)
        + sum(duals.ν)
        + sum(values(duals.λ); init = 0.0)
        + sum(
            (
                dual_val * row.rhs
                for (row, dual_val) in pairs(duals.arc_set)
            );
            init = 0.0,
        )
        + 2 * sum(values(duals.two_path); init = 0.0)
    )
end

"""
    compute_lagrangian_bound(duals, data, min_reduced_cost)

Lagrangian bound on the LP value of the master at the duals `duals`, given
`min_reduced_cost[d]`, the minimum reduced cost at `duals` of the routes from
each start depot `d`, found by exact pricing:

    L(π) = π·b + Σ_d v_start[d] · min(min_reduced_cost[d], 0)

The rows `κ` stay in the Lagrangian subproblem, so each of the `v_start[d]`
vehicles from depot `d` takes a route of least reduced cost. The minimum is
capped at 0 to account for the columns that pricing does not generate
(artificial and empty routes): they are in the master from the start, so
their reduced cost is nonnegative at its optimal duals, and at any convex
combination of these. Capping at 0 can only lower the bound, so it stays
valid. The bound holds for any duals of the right signs, not only for
optimal ones.
"""
function compute_lagrangian_bound(
    duals::Duals,
    data::EVRPData,
    min_reduced_cost::Dict{Int, Float64},
)
    return (
        compute_dual_objective(duals, data)
        + sum(
            data.v_start[d] * min(min_reduced_cost[d], 0.0)
            for d in get_start_depots(data)
        )
    )
end

function generate_artificial_paths(
    data::EVRPData,
)
    artificial_paths = Dict{
        StatePair,
        Vector{Path},
    }()
    start_depots = zeros(Int, data.n_vehicles)
    for (k, v_list) in pairs(data.V)
        for v in v_list
            start_depots[v] = k
        end
    end
    end_depots = Int[]
    for k in data.N_depots
        append!(end_depots, repeat([k], data.v_end[k]))
    end
    append!(
        end_depots,
        repeat(
            data.N_depots,
            outer = Int(ceil(
                (data.n_vehicles - sum(values(data.v_end)))
                / data.n_depots
            )),
        ),
    )
    end_depots = end_depots[1:data.n_vehicles]
    
    for (v, (starting_node, current_node)) in enumerate(zip(start_depots, end_depots))
        starting_time = 0.0
        starting_charge = data.B
        key = (
            (starting_node, starting_time, starting_charge),  
            (current_node, starting_time, starting_charge)
        )
        # initialise a proportion of the customers to be served
        served = zeros(Int, data.n_customers)
        for i in 1:length(served)
            if mod1(i, data.n_vehicles) == v
                served[i] = 1
            end
        end
        s = Subpath(
            n_customers = data.n_customers,
            starting_node = starting_node,
            starting_time = starting_time,
            starting_charge = starting_charge,
            current_node = current_node,
            arcs = [(starting_node, current_node)],
            current_time = starting_time,
            current_charge = starting_charge,
            load = 0,
            served = served,
            artificial = true,
        )
        p = Path(
            subpaths = [s],
            charging_arcs = ChargingArc[],
            served = served,
            load = 0,
            arcs = [(starting_node, current_node)],
            artificial = true,
        )
        if !(key in keys(artificial_paths))
            artificial_paths[key] = Path[]
        end
        push!(artificial_paths[key], p)
    end
    return artificial_paths
end

function add_empty_paths!(
    some_paths::Dict{
        StatePair,
        Vector{Path},
    },
    data::EVRPData,
)
    for starting_node in data.N_depots
        starting_time = 0.0
        starting_charge = data.B
        current_node = starting_node
        key = (
            (starting_node, starting_time, starting_charge),  
            (current_node, starting_time, starting_charge)
        )
        s = Subpath(
            n_customers = data.n_customers,
            starting_node = starting_node,
            starting_time = starting_time,
            starting_charge = starting_charge,
            current_node = current_node,
            arcs = [(starting_node, current_node)],
            current_time = starting_time,
            current_charge = starting_charge,
            load = 0,
            served = zeros(Int, data.n_customers),
            artificial = false,
        )
        p = Path(
            subpaths = [s],
            charging_arcs = ChargingArc[],
            served = zeros(Int, data.n_customers),
            load = 0,
            arcs = [(starting_node, current_node)],
            artificial = false,
        )
        if !(key in keys(some_paths))
            some_paths[key] = Path[]
        end
        push!(some_paths[key], p)
    end
    return
end

function add_path_to_generated_paths!(
    generated_paths::Dict{
        StatePair, 
        Vector{Tuple{Float64, Path}},
    },
    c::Float64,
    p::Path,
)
    state_pair = get_path_state_pair(p)
    if state_pair in keys(generated_paths)
        if !any(isequal(p, p2) for p2 in generated_paths[state_pair])
            push!(generated_paths[state_pair], (c, p))
        end
    else
        generated_paths[state_pair] = [(c, p)]
    end
    return
end


function build_restricted_master(
    data::EVRPData,
    pool::ColumnPool,
    ;
    Env::Union{Nothing, Gurobi.Env} = nothing,
)
    if isnothing(Env)
        model = @suppress Model(Gurobi.Optimizer)
    else
        model = @suppress Model(() -> Gurobi.Optimizer(Env))
    end
    # Solve IPs to optimality: route costs are integers, so an absolute gap
    # below 1 proves it. Gurobi stops at either gap, and its default relative
    # gap (1e-4) would otherwise stop first, short of the optimum.
    JuMP.set_attribute(model, "MIPGap", 0.0)
    JuMP.set_attribute(model, "MIPGapAbs", 1e-3)
    JuMP.set_string_names_on_creation(model, false)

    z = VariableRef[@variable(model, lower_bound = 0) for _ in pool.columns]
    ids = get_active_column_ids(pool)
    @constraint(
        model, 
        κ[n1 in data.N_depots],
        sum(
            z[id]
            for id in ids
                if (
                    pool.columns[id].state_pair[1][1] == n1
                    && pool.columns[id].state_pair[1][2] == 0
                    && pool.columns[id].state_pair[1][3] == data.B
                )
        )
        == data.v_start[n1]
    )
    @constraint(
        model,
        μ[n2 in data.N_depots],
        sum(
            z[id]
            for id in ids
                if pool.columns[id].state_pair[2][1] == n2
        )
        ≥ data.v_end[n2]
    )
    @constraint(
        model,
        ν[j in data.N_customers],
        sum(
            pool.columns[id].path.served[j] * z[id]
            for id in ids
        )
        >= 1
    )
    @expression(
        model, 
        path_costs_expr,
        sum(
            pool.columns[id].cost * z[id]
            for id in ids
        )
    )
    @objective(model, Min, path_costs_expr)

    return RestrictedMaster(
        model, z, pool,
        Dict{NTuple{3, Int}, ConstraintRef}(),
        Dict{ArcSetRow, Tuple{ConstraintRef, VariableRef}}(),
        Dict{Vector{Int}, Tuple{ConstraintRef, VariableRef}}(),
    )
end

"""
    add_row_with_slack!(rmp, coefficient, sense, rhs)

Add to the master the row `Σ_p coefficient(p) z_p ≥ rhs` (`sense == :ge`) or
`≤ rhs` (`sense == :le`) over its active columns, with a nonnegative slack
variable at cost `ARC_SET_SLACK_COST` that relaxes it. Return `(con, slack)`.
"""
function add_row_with_slack!(
    rmp::RestrictedMaster,
    coefficient::Function,
    sense::Symbol,
    rhs::Int,
)
    (; model, z, pool) = rmp
    slack = @variable(model, lower_bound = 0)
    set_objective_coefficient(model, slack, ARC_SET_SLACK_COST)
    lhs = AffExpr(0.0)
    for id in get_active_column_ids(pool)
        val = coefficient(pool.columns[id].path)
        if val > 0
            add_to_expression!(lhs, val, z[id])
        end
    end
    con = if sense == :ge
        @constraint(model, lhs + slack ≥ rhs)
    else
        @constraint(model, lhs - slack ≤ rhs)
    end
    return (con, slack)
end

"""
    add_arc_set_row!(rmp, row)

Add the arc-set row `row` to the master, over its active columns, with a
nonnegative slack variable at cost `ARC_SET_SLACK_COST`.
"""
function add_arc_set_row!(rmp::RestrictedMaster, row::ArcSetRow)
    if haskey(rmp.arc_set_rows, row)
        throw(ArgumentError("Arc-set row already in the master: $row"))
    end
    rmp.arc_set_rows[row] = add_row_with_slack!(
        rmp,
        (p::Path) -> compute_arc_set_coefficient(row, p),
        row.sense, row.rhs,
    )
    return
end

"""
    compute_two_path_coefficient(W, p)

Coefficient of the path `p` in the 2-path cut on the vertex set `W`: the
number of its arcs that enter `W` (0 for artificial paths).
"""
compute_two_path_coefficient(W::Vector{Int}, p::Path) = (
    p.artificial
    ? 0
    : count(
        ((i, j)::Tuple{Int, Int}) -> (
            j in W
            && !(i in W)
        ),
        p.arcs,
    )
)

"""
    add_two_path_cuts!(rmp, cuts)

Add to the master the 2-path cut `Σ_p (arcs of p entering W) z_p ≥ 2` for
each `(violation, W)` in `cuts`, over its active columns, with a nonnegative
slack variable at cost `ARC_SET_SLACK_COST`: the current columns need not
satisfy a new cut.
"""
function add_two_path_cuts!(
    rmp::RestrictedMaster,
    cuts::Vector{Tuple{Float64, Vector{Int}}},
)
    for (_, W) in cuts
        if haskey(rmp.two_path_cuts, W)
            throw(ArgumentError("2-path cut already in the master: $W"))
        end
        rmp.two_path_cuts[W] = add_row_with_slack!(
            rmp,
            (p::Path) -> compute_two_path_coefficient(W, p),
            :ge, 2,
        )
    end
    return
end

"Remove the arc-set row `row` and its slack from the master."
function remove_arc_set_row!(rmp::RestrictedMaster, row::ArcSetRow)
    (con, slack) = pop!(rmp.arc_set_rows, row)
    JuMP.delete(rmp.model, con)
    JuMP.delete(rmp.model, slack)
    return
end

"Remove the SR3 row on the customer triple `S` from the master."
function remove_SR3_constraint!(rmp::RestrictedMaster, S::NTuple{3, Int})
    JuMP.delete(rmp.model, pop!(rmp.SR3_constraints, S))
    return
end

function compute_SR3_coefficient(
    path::Path,
    S::NTuple{3, Int},
)
    return Int(floor(sum(path.served[collect(S)]) / 2))
end

function add_paths_to_master!(
    rmp::RestrictedMaster,
    generated_paths::Dict{
        StatePair,
        Vector{Tuple{Float64, Path}},
    },
    data::EVRPData,
)
    (; model, z, pool) = rmp
    mp_constraint_start_time = time()
    for state_pair in keys(generated_paths)
        for (c, p_new) in generated_paths[state_pair]
            if !isnothing(find_active_column_id(pool, p_new))
                throw(ErrorException("""
                Generated path already in the column pool!
                Reduced cost: $c
                Generated path: $p_new
                """))
            end

            # 1: add to the pool, with its cost
            id = add_column!(pool, data, p_new, state_pair)
            # 2: create variable
            push!(z, @variable(model, lower_bound = 0))
            (state1, state2) = state_pair
            # 3: modify constraints starting from depot, ending at depot
            set_normalized_coefficient(model[:κ][state1[1]], z[id], 1)
            set_normalized_coefficient(model[:μ][state2[1]], z[id], 1)
            # 4: modify customer service constraints
            for l in data.N_customers
                set_normalized_coefficient(model[:ν][l], z[id], p_new.served[l])
            end
            # 5: modify objective
            set_objective_coefficient(model, z[id], pool.columns[id].cost)
            # 6: add variable to violated SR3 constraints (if applicable)
            for (SR3_key, SR3_con) in pairs(rmp.SR3_constraints)
                val = compute_SR3_coefficient(p_new, SR3_key)
                if val > 0
                    set_normalized_coefficient(SR3_con, z[id], val)
                end
            end
            # 7: add variable to arc-set rows (if applicable)
            for (row, (con, _)) in pairs(rmp.arc_set_rows)
                val = compute_arc_set_coefficient(row, p_new)
                if val > 0
                    set_normalized_coefficient(con, z[id], val)
                end
            end
            # 8: add variable to 2-path cuts (if applicable)
            for (W, (con, _)) in pairs(rmp.two_path_cuts)
                val = compute_two_path_coefficient(W, p_new)
                if val > 0
                    set_normalized_coefficient(con, z[id], val)
                end
            end
        end
    end
    mp_constraint_end_time = time()
    mp_constraint_time = round(
        mp_constraint_end_time - mp_constraint_start_time,
        digits = 3,
    )
    return mp_constraint_time
end

function solve_master_linear_relaxation!(
    rmp::RestrictedMaster,
    CG_params::Dict{String, Any},
    printlist::Vector{String},
    data::EVRPData,
    ;
    verbose::Bool = true,
)
    (; model, z, pool) = rmp
    mp_solution_start_time = time()
    @suppress optimize!(model)
    mp_solution_end_time = time()
    # Any status without both a primal and a dual solution
    # (e.g. NUMERICAL_ERROR, not only INFEASIBLE or TIME_LIMIT)
    # leaves no objective value or duals to read.
    if (
        JuMP.primal_status(model) != JuMP.FEASIBLE_POINT
        || JuMP.dual_status(model) != JuMP.FEASIBLE_POINT
    )
        CGLP_results = Dict(
            "errored" => true,
            "artificial" => false,
        )
        # Printed even when not verbose, so that the status reaches the job's log
        add_message!(
            printlist,
            "CGLP model errored: termination status $(JuMP.termination_status(model)).\n",
            true,
        )
        return CGLP_results
    end
    CGLP_results = Dict(
        "errored" => false,
        "objective" => objective_value(model),
        "z" => get_column_values(z, pool),
        "duals" => Duals(rmp, data),
    )
    duals = CGLP_results["duals"]
    CGLP_results["κ"] = duals.κ
    CGLP_results["μ"] = duals.μ
    CGLP_results["ν"] = duals.ν
    CGLP_results["λ"] = duals.λ
    CGLP_results["artificial"] = uses_artificial_columns(CGLP_results["z"], pool)
    push!(CG_params["objective"], CGLP_results["objective"])
    push!(CG_params["κ"], CGLP_results["κ"])
    push!(CG_params["μ"], CGLP_results["μ"])
    push!(CG_params["ν"], CGLP_results["ν"])
    push!(CG_params["λ"], CGLP_results["λ"])
    push!(
        CG_params["lp_relaxation_solution_time_taken"],
        round(mp_solution_end_time - mp_solution_start_time, digits = 3),
    )

    return CGLP_results
end

function find_negative_reduced_cost_paths(
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    options::CGOptions,
    CG_params::Dict{String, Any},
    priced_duals::Duals,
    master_duals::Duals,
    printlist::Vector{String},
    ;
    ng_neighborhoods::BitMatrix,
    time_limit::Float64 = Inf,
)
    """
    For a given iteration, run the pricing method in `options` at the duals
    `priced_duals` to find nondominated paths with negative reduced cost.
    If `priced_duals` are smoothed duals, not the optimal duals
    `master_duals` of the master, keep only the paths with negative reduced
    cost at `master_duals`: the others cannot enter the basis, and may
    already be in the master. Return whether pricing timed out, the paths
    found, their number, and the Lagrangian bound at `priced_duals` (see
    `compute_lagrangian_bound`), or `NaN` if exact pricing did not run to
    the end.
    """
    function keep_paths_with_negative_reduced_cost_at_master_duals(
        paths::Dict{StatePair, Vector{Tuple{Float64, Path}}},
        master_modified_costs::Matrix{Float64},
    )
        kept_paths = Dict{StatePair, Vector{Tuple{Float64, Path}}}()
        n_kept_paths = 0
        for (state_pair, paths_list) in pairs(paths), (_, p) in paths_list
            master_reduced_cost = compute_path_reduced_cost(
                p,
                master_modified_costs,
                master_duals,
            )
            # The tolerance of pricing: below -1e-3 per arc
            if master_reduced_cost ≥ -1e-3 * length(p.arcs)
                continue
            end
            push!(
                get!(kept_paths, state_pair, Tuple{Float64, Path}[]),
                (master_reduced_cost, p),
            )
            n_kept_paths += 1
        end
        return (kept_paths, n_kept_paths)
    end

    start_time = time()

    modified_costs = compute_arc_modified_costs(data, priced_duals)
    # Both are the same object unless smoothing moved the duals
    smoothed = priced_duals !== master_duals
    master_modified_costs = compute_arc_modified_costs(data, master_duals)

    subpath_labels_total_time = 0.0
    path_labels_total_time = 0.0

    found_paths_with_pruned_graph = false
    lagrangian_bound = NaN
    prune_graph_outdegree_sequence = [
        k for k in (
            options.use_pruned_graph 
            ? options.prune_graph_outdegree_sequence 
            : Int[]
        )
            if k < data.n_customers
    ]

    for k in prune_graph_outdegree_sequence
        pruned_graph = prune_graph(data, graph, modified_costs; k = k)

        result = solve_pricing_problem(
            options.pricing_method,
            data, pruned_graph, settings,
            modified_costs,
            priced_duals.λ, 
            ;
            pricing_exploration_method = options.pricing_exploration_method,
            ng_neighborhoods = ng_neighborhoods,
            time_limit = time_limit - (time() - start_time),
        )
        timed_out = result.timed_out
        generated_paths = result.paths
        generated_paths_count = result.n_negative_path_labels
        if smoothed
            (
                generated_paths,
                generated_paths_count,
            ) = keep_paths_with_negative_reduced_cost_at_master_duals(
                generated_paths,
                master_modified_costs,
            )
        end
        subpath_labels_time = result.subpath_labels_time
        path_labels_time = result.path_labels_time
        subpath_labels_total_time += subpath_labels_time
        path_labels_total_time += path_labels_time
        add_message!(
            printlist, 
            @sprintf(
                "              |            |            |           | %9.3f | %9.3f |           | %10d %s %2d\n", 
                subpath_labels_time,
                path_labels_time,
                generated_paths_count,
                "- H",
                k,
            ),
            options.verbose,
        )
        if timed_out
            push!(CG_params["sp_base_time_taken"], subpath_labels_total_time)
            push!(CG_params["sp_full_time_taken"], path_labels_total_time)
            push!(
                CG_params["sp_total_time_taken"],
                subpath_labels_total_time + path_labels_total_time,
            )
            push!(CG_params["number_of_new_paths"], generated_paths_count)
            return (true, generated_paths, generated_paths_count, NaN)
        end
        if generated_paths_count > 0
            found_paths_with_pruned_graph = true
            break
        end
    end

    if !found_paths_with_pruned_graph
        result = solve_pricing_problem(
            options.pricing_method,
            data, graph, settings,
            modified_costs,
            priced_duals.λ, 
            ;
            pricing_exploration_method = options.pricing_exploration_method,
            ng_neighborhoods = ng_neighborhoods,
            time_limit = time_limit - (time() - start_time),
        )
        timed_out = result.timed_out
        generated_paths = result.paths
        generated_paths_count = result.n_negative_path_labels
        if smoothed
            (
                generated_paths,
                generated_paths_count,
            ) = keep_paths_with_negative_reduced_cost_at_master_duals(
                generated_paths,
                master_modified_costs,
            )
        end
        subpath_labels_time = result.subpath_labels_time
        path_labels_time = result.path_labels_time
        subpath_labels_total_time += subpath_labels_time
        path_labels_total_time += path_labels_time
        add_message!(
            printlist, 
            @sprintf(
                "              |            |            |           | %9.3f | %9.3f |           | %10d %s\n", 
                subpath_labels_time,
                path_labels_time,
                generated_paths_count,
                (found_paths_with_pruned_graph ? "- H" : ""),
            ),
            options.verbose,
        )
        if timed_out
            push!(CG_params["sp_base_time_taken"], subpath_labels_total_time)
            push!(CG_params["sp_full_time_taken"], path_labels_total_time)
            push!(
                CG_params["sp_total_time_taken"],
                subpath_labels_total_time + path_labels_total_time,
            )
            push!(CG_params["number_of_new_paths"], generated_paths_count)
            return (true, generated_paths, generated_paths_count, NaN)
        end
        lagrangian_bound = compute_lagrangian_bound(
            priced_duals,
            data,
            result.min_reduced_cost,
        )
    end

    push!(CG_params["sp_base_time_taken"], subpath_labels_total_time)
    push!(CG_params["sp_full_time_taken"], path_labels_total_time)
    push!(
        CG_params["sp_total_time_taken"],
        subpath_labels_total_time + path_labels_total_time,
    )
    push!(CG_params["number_of_new_paths"], generated_paths_count)
    return (false, generated_paths, generated_paths_count, lagrangian_bound)
end

# `on_iteration`, if a function, is called after each iteration with
# `(iteration, objective, n_columns, n_new_columns)`: the LP value of the
# iteration, and the columns in the master after adding the new ones.
#
# With `options.dual_smoothing` set to Neame or Wentges smoothing, each
# iteration prices at α_k center + (1 − α_k) π_out (see `DualSmoothing`),
# where π_out are the optimal duals of the master and α_k = max(0, 1 − k(1 − α))
# at the k-th pricing at the same π_out. A mispricing, where no column has
# negative reduced cost at π_out, adds no column; the next iteration
# re-solves the unchanged master and prices with a smaller α_k. Column
# generation converges only when pricing at π_out itself finds no column.
# The stability center is reset at each call, since the rows of the master
# change between calls (cuts, ng-route expansion, branching).
#
# If `options.stop_on_lagrangian_bound`, column generation also stops, before
# adding the columns of the iteration, once the best Lagrangian bound of the
# call (`CG_params["best_lagrangian_bound"]`):
# - is within a relative 1e-6 of the LP value: it has converged
#   (`CG_params["converged_by_lagrangian_bound"]`);
# - is at least `cutoff`: the LP value is too (`CG_params["reached_cutoff"]`).
function run_column_generation!(
    rmp::RestrictedMaster,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    options::CGOptions,
    printlist::Vector{String},
    ;
    ng_neighborhoods::BitMatrix,
    time_limit::Float64 = Inf,
    cutoff::Float64 = Inf,
    on_iteration::Union{Nothing, Function} = nothing,
)

    start_time = time()
    counter = 0
    converged = false
    local CGLP_results = Dict{String, Any}()
    timed_out = false

    CG_params = Dict{String, Any}()
    CG_params["number_of_paths"] = [count_active_columns(rmp.pool)]
    CG_params["objective"] = Float64[]
    CG_params["κ"] = Dict{Int, Float64}[]
    CG_params["μ"] = Dict{Int, Float64}[]
    CG_params["ν"] = Vector{Float64}[]
    CG_params["λ"] = Dict{NTuple{3, Int}, Float64}[]
    CG_params["lp_relaxation_solution_time_taken"] = Float64[]
    CG_params["sp_base_time_taken"] = Float64[]
    CG_params["sp_full_time_taken"] = Float64[]
    CG_params["sp_total_time_taken"] = Float64[]
    CG_params["lp_relaxation_constraint_time_taken"] = Float64[]
    CG_params["number_of_new_paths"] = Int[]
    CG_params["lagrangian_bound"] = Float64[]
    CG_params["smoothing_α"] = Float64[]
    CG_params["n_mispricings"] = 0
    CG_params["best_lagrangian_bound"] = -Inf
    CG_params["converged_by_lagrangian_bound"] = false
    CG_params["reached_cutoff"] = false
    CG_params["converged"] = false
    CG_params["cycled"] = false

    smoothing = options.dual_smoothing
    # Stability center of smoothing (`nothing` until there is one) and, for
    # Wentges smoothing, the Lagrangian bound at it
    center = nothing
    center_bound = -Inf
    n_consecutive_mispricings = 0

    while (
        !converged
        && options.max_iters > counter
    )
        counter += 1

        CGLP_results = solve_master_linear_relaxation!(
            rmp,
            CG_params,
            printlist,
            data,
            ;
            verbose = options.verbose,
        )
        if CGLP_results["errored"]
            break
        end
        master_duals = CGLP_results["duals"]
        α = (
            smoothing isa NoSmoothing
            ? 0.0
            : max(0.0, 1 - (n_consecutive_mispricings + 1) * (1 - smoothing.α))
        )
        # α below 1e-9 is 0 up to rounding (e.g. 1 − 10 × (1 − 0.9))
        if (
            isnothing(center)
            || α < 1e-9
        )
            α = 0.0
            priced_duals = master_duals
        else
            priced_duals = combine_duals(center, master_duals, α)
        end
        push!(CG_params["smoothing_α"], α)

        (
            timed_out,
            generated_paths,
            generated_paths_count,
            lagrangian_bound,
        ) = find_negative_reduced_cost_paths(
            data,
            graph,
            settings,
            options,
            CG_params,
            priced_duals,
            master_duals,
            printlist,
            ;
            ng_neighborhoods = ng_neighborhoods,
            time_limit = time_limit - (time() - start_time),
        )
        push!(CG_params["lagrangian_bound"], lagrangian_bound)
        if timed_out
            break
        end
        if !isnan(lagrangian_bound)
            CG_params["best_lagrangian_bound"] = max(
                CG_params["best_lagrangian_bound"],
                lagrangian_bound,
            )
        end
        # Stop before adding columns, so that the LP solution stays current
        if options.stop_on_lagrangian_bound
            objective = CGLP_results["objective"]
            if (
                CG_params["best_lagrangian_bound"]
                ≥ objective - 1e-6 * max(1.0, abs(objective))
            )
                converged = true
                CG_params["converged_by_lagrangian_bound"] = true
                break
            end
            if CG_params["best_lagrangian_bound"] ≥ cutoff
                CG_params["reached_cutoff"] = true
                break
            end
        end
        mispriced = false
        if generated_paths_count > 0
            n_consecutive_mispricings = 0
        elseif priced_duals === master_duals
            converged = true
        else
            mispriced = true
            n_consecutive_mispricings += 1
            CG_params["n_mispricings"] += 1
        end
        # Move the stability center: Neame to the point priced at, Wentges
        # to it only if exact pricing gave it a better Lagrangian bound.
        # While artificial columns are in the LP solution, the duals are of
        # the order of their cost (1e7) and would make a poor center, so
        # smoothing starts once there are none.
        if (
            smoothing isa NeameSmoothing
            && !CGLP_results["artificial"]
        )
            center = priced_duals
        elseif (
            smoothing isa WentgesSmoothing
            && !CGLP_results["artificial"]
            && !isnan(lagrangian_bound)
            && lagrangian_bound > center_bound
        )
            center = priced_duals
            center_bound = lagrangian_bound
        end

        mp_constraint_time = add_paths_to_master!(rmp, generated_paths, data)

        push!(CG_params["number_of_paths"], count_active_columns(rmp.pool))
        push!(
            CG_params["lp_relaxation_constraint_time_taken"],
            mp_constraint_time,
        )
        if !isnothing(on_iteration)
            on_iteration((
                iteration = counter,
                objective = CG_params["objective"][counter],
                n_columns = count_active_columns(rmp.pool),
                n_new_columns = generated_paths_count,
            ))
        end
        add_message!(
            printlist, 
            @sprintf(
                "Iteration %3d | %.4e | %10d | %9.3f | %9.3f | %9.3f | %9.3f | %10d %s\n", 
                counter,
                CG_params["objective"][counter],
                CG_params["number_of_paths"][counter],
                CG_params["lp_relaxation_solution_time_taken"][counter],
                CG_params["sp_base_time_taken"][counter],
                CG_params["sp_full_time_taken"][counter],                
                CG_params["lp_relaxation_constraint_time_taken"][counter],
                CG_params["number_of_new_paths"][counter],
                (options.use_pruned_graph ? "- H" : "")
                * (mispriced ? " M" : ""),
            ),
            options.verbose,
        )

        # cycling detection
        if (
            length(CG_params["number_of_paths"]) >= 2
            && CG_params["number_of_paths"][end] == CG_params["number_of_paths"][end-1]
            && !converged
            && !mispriced
        )
            CG_params["cycled"] = true
            add_message!(printlist, "CG cycling error.\n", options.verbose)
            break
        end
    end

    CG_params["converged"] = converged
    CG_params["counter"] = counter
    end_time = time() 
    time_taken = round(end_time - start_time, digits = 3)
    CG_params["time_taken"] = time_taken
    CG_params["time_limit_reached"] = timed_out
    CG_params["errored"] = CGLP_results["errored"]
    CG_params["artificial"] = CGLP_results["artificial"]
    CG_params["lp_relaxation_time_taken"] = sum.(zip(
        CG_params["lp_relaxation_constraint_time_taken"],
        CG_params["lp_relaxation_solution_time_taken"],
    ))
    CG_params["lp_relaxation_time_taken_total"] = sum(CG_params["lp_relaxation_time_taken"])
    CG_params["sp_base_time_taken_total"] = sum(CG_params["sp_base_time_taken"])
    CG_params["sp_full_time_taken_total"] = sum(CG_params["sp_full_time_taken"])
    CG_params["sp_time_taken_total"] = (
        CG_params["sp_base_time_taken_total"]
        + CG_params["sp_full_time_taken_total"]
    )
    CG_params["lp_relaxation_time_taken_mean"] = (
        CG_params["lp_relaxation_time_taken_total"]
        / length(CG_params["lp_relaxation_time_taken"])
    )
    CG_params["sp_base_time_taken_mean"] = (
        CG_params["sp_base_time_taken_total"]
        / length(CG_params["sp_base_time_taken"])
    )
    CG_params["sp_full_time_taken_mean"] = (
        CG_params["sp_full_time_taken_total"]
        / length(CG_params["sp_full_time_taken"])
    )
    CG_params["sp_time_taken_mean"] = (
        CG_params["sp_base_time_taken_mean"]
        + CG_params["sp_full_time_taken_mean"]
    )

    add_message!(
        printlist, 
        @sprintf(
            "Total         |            | %10d | %9.3f | %9.3f | %9.3f | %9.3f | \n", 
            CG_params["number_of_paths"][end],
            sum(CG_params["lp_relaxation_solution_time_taken"]),
            sum(CG_params["sp_base_time_taken"]),
            sum(CG_params["sp_full_time_taken"]),
            sum(CG_params["lp_relaxation_constraint_time_taken"]),
        ),
        options.verbose,
    )

    return (timed_out, CGLP_results, CG_params)
end

function solve_master_integer_program!(
    rmp::RestrictedMaster,
    printlist::Vector{String},
    ;
    verbose::Bool = true,
    show_gurobi_log::Bool = false,
)
    (; model, z, pool) = rmp
    for id in get_active_column_ids(pool)
        JuMP.set_integer(z[id])
    end

    CGIP_solution_start_time = time()
    if show_gurobi_log
        optimize!(model)
    else
        @suppress optimize!(model)
    end
    CGIP_solution_end_time = time()
    # A solve stopped early (e.g. at a time limit) still returns the best
    # solution found, if any
    if JuMP.primal_status(model) != JuMP.FEASIBLE_POINT
        CGIP_results = Dict(
            "errored" => true,
            "artificial" => false,
        )
        add_message!(printlist, "CGIP model errored.\n", verbose)
    else
        CGIP_results = Dict(
            "errored" => false,
            "objective" => objective_value(model),
            "z" => get_column_values(z, pool),
            "time_taken" => round(
                CGIP_solution_end_time - CGIP_solution_start_time,
                digits = 3,
            ),
        )
        CGIP_results["artificial"] = uses_artificial_columns(CGIP_results["z"], pool)
    end

    for id in get_active_column_ids(pool)
        JuMP.unset_integer(z[id])
    end

    return CGIP_results
end


function detect_cycle_in_path(
    p::Path,
    node::Int,
)
    # Assumes that `node` is a customer.

    # finds first and last occurrences of node
    nodes = get_nodes(p)
    start_ind = findfirst((x::Int) -> x == node, nodes)
    end_ind = findlast((x::Int) -> x == node, nodes)
    return nodes[start_ind:end_ind]
end


function detect_cycles_in_path_solution(
    path_results::Vector{Path},
)
    cycles = Dict{Int, Set{Int}}()
    for p in path_results
        for node in findall((x::Int) -> x > 1, p.served)
            if !(node in keys(cycles))
                cycles[node] = Set{Int}()
            end
            union!(cycles[node], detect_cycle_in_path(p, node))
        end
    end
    return cycles
end


function modify_ng_neighborhoods_with_found_cycles!(
    ng_neighborhoods::BitMatrix,
    cycles_lookup::Dict{Int, Set{Int}},
)
    entries_changed = 0
    for (node, changed_nodes) in pairs(cycles_lookup)
        entries_changed += sum(.!ng_neighborhoods[node, collect(changed_nodes)])
        ng_neighborhoods[node, collect(changed_nodes)] .= 1
    end
    return entries_changed
end


function delete_paths_with_found_cycles_from_model!(
    rmp::RestrictedMaster,
    cycles_lookup::Dict{
        Int,
        Set{Int},
    },
    data::EVRPData,
)
    (; model, z, pool) = rmp
    for id in get_active_column_ids(pool)
        path = pool.columns[id].path
        # check if path needs to be removed
        for (node, changed_nodes) in pairs(cycles_lookup)
            if path.served[node] ≤ 1
                continue
            end
            cycle = detect_cycle_in_path(path, node)
            if !isempty(setdiff(intersect(cycle, changed_nodes), [node]))
                JuMP.delete(model, z[id])
                pool.removed[id] = true
                break
            end
        end
    end
end


function enumerate_violated_path_SR3_inequalities(
    paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
)
    S_list = Tuple{Float64, NTuple{3, Int}}[]
    for S in combinations(data.N_customers, 3)
        violation = sum(
            val * floor(sum(p.served[S]) / 2)
            for (val, p) in values(paths)
        ) - 1.0
        if violation > 1e-6
            push!(S_list, (violation, Tuple(S)))
        end
    end
    sort!(
        S_list,
        by = (x::Tuple{Float64, NTuple{3, Int}}) -> x[1],
        rev = true,
    )
    return S_list
end

function select_representative_violated_path_SR3_inequalities(
    SR3_list_in::Vector{Tuple{Float64, NTuple{3, Int}}},
    data::EVRPData,
)
    function find_closest_triplet(
        clique::Tuple{
            Float64,
            Tuple{Vararg{Int}},
            Tuple{Vararg{Int}},
            Tuple{Vararg{Int}},
        },
        data::EVRPData,
    )
        @assert length(clique[2]) ≥ 1
        @assert length(clique[3]) ≥ 1
        @assert length(clique[4]) ≥ 1
        (_, S) = minimum([
            (
                data.q[i,j] + data.q[j,k] + data.q[k,i],
                Tuple(sort([i,j,k]))
            )
            for i in clique[2] for j in clique[3] for k in clique[4]
        ])
        return S
    end

    found_cliques = Tuple{
        Float64,
        Tuple{Vararg{Int}},
        Tuple{Vararg{Int}},
        Tuple{Vararg{Int}},
    }[]
    SR3_list = copy(SR3_list_in)
    while length(SR3_list) != 0
        f_found = 0.0
        local found_triples
        local clique
        for (i, (f, S)) in enumerate(SR3_list)
            c1 = Tuple(vcat(
                [S[3]],
                [
                    setdiff(S_, S)[1]
                    for (f_, S_) in union(SR3_list[1:i-1], SR3_list[i+1:end])
                        if (
                            isapprox(f, f_, atol = 1e-12)
                            && S[1] in S_
                            && S[2] in S_
                        )
                ],
            ))
            c2 = Tuple(vcat(
                [S[2]],
                [
                    setdiff(S_, S)[1]
                    for (f_, S_) in union(SR3_list[1:i-1], SR3_list[i+1:end])
                        if (
                            isapprox(f, f_, atol = 1e-12)
                            && S[1] in S_
                            && S[3] in S_
                        )
                ],
            ))
            c3 = Tuple(vcat(
                [S[1]],
                [
                    setdiff(S_, S)[1]
                    for (f_, S_) in union(SR3_list[1:i-1], SR3_list[i+1:end])
                        if (
                            isapprox(f, f_, atol = 1e-12)
                            && S[2] in S_
                            && S[3] in S_
                        )
                ],
            ))
            clique = (f, c1, c2, c3)
            found_triples = [
                Tuple(sort([i, j, k]))
                for i in clique[2], j in clique[3], k in clique[4]
            ]
            matches_in_SR3_list = [
                (f_, S_)
                for (f_, S_) in SR3_list
                    if (
                        S_ in found_triples
                        && isapprox(f, f_, atol = 1e-12)
                    )
            ]
            if length(found_triples) == length(matches_in_SR3_list)
                f_found = f
                break
            end
        end
        if f_found == 0.0
            break
        end
        SR3_list = [
            (f_, S_)
            for (f_, S_) in SR3_list
                if !(
                    S_ in found_triples
                    && f_found ≈ f_
                )
        ]
        push!(found_cliques, clique)
    end
    select_triples = [
        find_closest_triplet(clique, data)
        for clique in found_cliques
    ]
    SR3_list_final = vcat(
        Tuple{Float64, NTuple{3, Int}}[
            (f, S)
            for (f, S) in SR3_list_in
                if S in select_triples
        ],
        SR3_list,
    )
    return sort(
        SR3_list_final,
        by = (x::Tuple{Float64, NTuple{3, Int}}) -> x[1],
        rev = true,
    )
end

function enumerate_violated_path_SRnk_inequalities(
    paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    n::Int,
    k::Int,
)
    S_list = Tuple{Float64, NTuple{n, Int}}[]
    for S in combinations(data.N_customers, n)
        violation = sum(
            val * floor(sum(p.served[S]) / k)
            for (val, p) in values(paths)
        ) - floor(n / k)
        if violation > 1e-6
            push!(S_list, (violation, Tuple(S)))
        end
    end
    sort!(
        S_list,
        by = (x::Tuple{Float64, Tuple{Vararg{Int}}}) -> x[1],
        rev = true,
    )
    return S_list
end

function add_SR3_constraints_to_master!(
    rmp::RestrictedMaster,
    generated_SR3_list::Vector{Tuple{Float64, NTuple{3, Int}}}, 
)
    (; model, z, pool) = rmp
    for item in generated_SR3_list
        S = item[2]
        rmp.SR3_constraints[S] = @constraint(
            model,
            sum(
                floor(sum(pool.columns[id].path.served[collect(S)]) / 2) * z[id]
                for id in get_active_column_ids(pool)
            ) ≤ 1
        )
    end
end

"""
    expand_ngroute_neighborhoods!(rmp, ng_neighborhoods, lp_paths, data;
        bound_disallowed_columns_to_zero = false)

Look for customers visited more than once by the paths `lp_paths` of an LP
solution. If there are any, add the nodes of each cycle to the
ng-neighborhood of its customer, and delete the columns with the cycles
found from `rmp`. With `bound_disallowed_columns_to_zero`, instead keep
every column and set an upper bound of 0 on those, other than artificial
ones, whose routes the grown neighborhoods do not allow: in
branch-and-price, the column pool is shared by nodes whose neighborhoods may
still allow them. Return whether a cycle was found and the number of
neighborhood entries added.
"""
function expand_ngroute_neighborhoods!(
    rmp::RestrictedMaster,
    ng_neighborhoods::BitMatrix,
    lp_paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    ;
    bound_disallowed_columns_to_zero::Bool = false,
)
    cycles_lookup = detect_cycles_in_path_solution([p for (_, p) in lp_paths])
    if isempty(cycles_lookup)
        return (false, 0)
    end
    entries_changed = modify_ng_neighborhoods_with_found_cycles!(
        ng_neighborhoods,
        cycles_lookup,
    )
    if bound_disallowed_columns_to_zero
        for id in get_active_column_ids(rmp.pool)
            p = rmp.pool.columns[id].path
            if (
                !p.artificial
                && !check_node_sequence_is_ngroute_feasible(get_nodes(p), ng_neighborhoods)
            )
                set_upper_bound(rmp.z[id], 0.0)
            end
        end
    else
        delete_paths_with_found_cycles_from_model!(rmp, cycles_lookup, data)
    end
    return (true, entries_changed)
end

"""
    separate_SR3_cuts(lp_paths, data, options, printlist)

Find the SR3 inequalities violated by the LP solution with paths `lp_paths`,
keep representative ones, and return at most `options.max_SR3_cuts` of them,
sampled by violation if `options.randomize_cuts` and the most violated
otherwise. Each item is `(violation, S)` for a customer triple `S`.
"""
function separate_SR3_cuts(
    lp_paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
    options::CGOptions,
    printlist::Vector{String},
)
    (; max_SR3_cuts, randomize_cuts, verbose) = options
    generated_SR3_list = enumerate_violated_path_SR3_inequalities(lp_paths, data)
    add_message!(
        printlist,
        "Found SR3 cuts:\t\t\t$(length(generated_SR3_list))\n",
        verbose,
    )
    if length(generated_SR3_list) != 0
        generated_SR3_list = select_representative_violated_path_SR3_inequalities(
            generated_SR3_list,
            data,
        )
        add_message!(
            printlist,
            "Selected SR3 cuts:\t\t$(length(generated_SR3_list))\n",
            verbose,
        )
    end

    # sample cuts if too many
    if length(generated_SR3_list) ≤ max_SR3_cuts
        implemented_SR3_list = generated_SR3_list
    elseif randomize_cuts
        implemented_SR3_list = sample(
            generated_SR3_list,
            Weights([val for (val, _) in generated_SR3_list]),
            max_SR3_cuts,
            replace = false,
        )
    else
        implemented_SR3_list = generated_SR3_list[1:max_SR3_cuts]
    end
    add_message!(
        printlist,
        "Sampled SR3 cuts:\t\t$(length(implemented_SR3_list))\n",
        verbose,
    )
    return implemented_SR3_list
end

"""
    separate_two_path_cuts(lp_paths, rmp, data, settings, options, printlist)

The 2-path cuts violated by the LP solution with paths `lp_paths`, other
than those in `rmp`, with the set size and number of cuts of `options`
(see `separate_two_path_cuts` in two_path_cuts.jl).
"""
function separate_two_path_cuts(
    lp_paths::Vector{Tuple{Float64, Path}},
    rmp::RestrictedMaster,
    data::EVRPData,
    settings::ProblemSettings,
    options::CGOptions,
    printlist::Vector{String},
)
    return separate_two_path_cuts(
        lp_paths,
        data, settings,
        ;
        max_set_size = options.max_two_path_set_size,
        max_cuts = options.max_two_path_cuts,
        existing = keys(rmp.two_path_cuts),
        printlist = printlist,
        verbose = options.verbose,
    )
end

"""
    NodeResult

Outcome of `solve_node!`:
- `status`: 
    - `:optimal` if column generation converged, or if its Lagrangian
      bound reached the cutoff (with `options.stop_on_lagrangian_bound`);
    - `:infeasible` if it converged with an artificial column, or the slack 
      of an arc-set row or a 2-path cut, in the solution;
    - `:timed_out`; 
    - or `:errored` if the LP failed or column generation cycled;
- `objective`, `z` (values by column id) and `paths` (support, as
  `(value, path)`) of the last LP solved; if the Lagrangian bound reached
  the cutoff, `objective` is that bound, a lower bound on the LP value;
- `elementary`: whether no path in `paths` visits a customer twice;
- `n_CG_iterations`: the number of column generation iterations;
- `n_ngroute_expansion_rounds` and `n_ngroute_entries`: the number of
  ng-route expansions, and of ng-neighborhood entries they added;
- `n_two_path_rounds` and `n_two_path_cuts`: the number of rounds of 2-path
  cuts, and of cuts they added;
- `n_SR3_rounds` and `n_SR3_cuts`: the same for SR3 cuts;
- `subpath_labels_time` and `path_labels_time`: the time spent in the two
  steps of pricing, generating subpath labels (0 for the path labeling
  methods) and path labels;
- `time_taken`.

`objective`, `z`, `paths` and `elementary` are meaningful only if
`status` is `:optimal` or `:infeasible`.
"""
struct NodeResult
    status::Symbol
    objective::Float64
    z::Vector{Float64}
    paths::Vector{Tuple{Float64, Path}}
    elementary::Bool
    n_CG_iterations::Int
    n_ngroute_expansion_rounds::Int
    n_ngroute_entries::Int
    n_two_path_rounds::Int
    n_two_path_cuts::Int
    n_SR3_rounds::Int
    n_SR3_cuts::Int
    subpath_labels_time::Float64
    path_labels_time::Float64
    time_taken::Float64
end

"""
Whether an arc-set row or a 2-path cut of `rmp` uses its slack in the last
LP solution. At convergence, this means that no combination of routes
satisfies them: the rows are branching decisions or valid inequalities.
"""
uses_slacks(rmp::RestrictedMaster) = any(
    value(slack) > 1e-6
    for (_, slack) in Iterators.flatten((
        values(rmp.arc_set_rows), 
        values(rmp.two_path_cuts)
    ))
)

"""
    solve_node!(rmp, data, graph, settings, options, ng_neighborhoods;
        max_SR3_rounds = typemax(Int), SR3_tailing_off_tol = 0.0,
        cutoff = Inf, time_limit = Inf, printlist = String[])

Solve the LP relaxation of the master `rmp`, with routes restricted to
`graph`, by column generation. Repeat until a stopping rule below holds:
1. run column generation to convergence; with
   `options.stop_on_lagrangian_bound`, stop if its Lagrangian bound reaches
   `cutoff`;
2. if `options.use_adaptive_ngroute` and a path of the LP solution has a
   cycle, grow `ng_neighborhoods`, set an upper bound of 0 on the columns
   they no longer allow (the columns are kept, for other nodes), and go to 1;
3. stop if the LP value is at least `cutoff`;
4. if `options.use_two_path_cuts`, add at most `options.max_two_path_cuts`
   violated 2-path cuts; if there are any, go to 1;
5. stop if `options.use_SR3_cuts` is false, if `max_SR3_rounds` rounds of
   SR3 cuts have been added, or if the LP value has risen by less than
   `SR3_tailing_off_tol` times its absolute value since the last round
   (including the rise from 2-path cuts added since);
6. otherwise add at most `options.max_SR3_cuts` violated SR3 cuts; stop if
   there are none, else go to 1.
2-path cuts are robust, so they are separated before SR3 cuts, without a
limit on rounds: a cut added is never violated again. They stay in `rmp`.
Return a `NodeResult`.

If `on_phase` is a function, it is called after each run of column generation
that converges, with a NamedTuple:
- `phase`: why the run was made: `:start` (the first run), `:ngroute` (after
  an ng-route expansion), `:two_path` (after a round of 2-path cuts) or
  `:SR3` (after a round of SR3 cuts);
- `change`: the ng-neighborhood entries added, or the cuts added (0 for
  `:start`);
- `objective`: the LP value at the end of the run;
- `n_CG_iterations`, `n_ngroute_expansion_rounds`, `n_two_path_rounds`,
  `n_SR3_rounds`: the node's totals so far, as in `NodeResult`.

If `on_iteration` is a function, it is called after each column generation
iteration with the same fields, `objective` and `n_CG_iterations` being those
of the iteration, and `n_columns` and `n_new_columns` (see
`run_column_generation!`).
"""
function solve_node!(
    rmp::RestrictedMaster,
    data::EVRPData,
    graph::EVRPGraph,
    settings::ProblemSettings,
    options::CGOptions,
    ng_neighborhoods::BitMatrix,
    ;
    max_SR3_rounds::Int = typemax(Int),
    SR3_tailing_off_tol::Float64 = 0.0,
    cutoff::Float64 = Inf,
    time_limit::Float64 = Inf,
    printlist::Vector{String} = String[],
    on_phase::Union{Nothing, Function} = nothing,
    on_iteration::Union{Nothing, Function} = nothing,
)
    function build_node_result(
        status::Symbol,
        objective::Float64,
        z::Vector{Float64},
        paths::Vector{Tuple{Float64, Path}},
    )
        return NodeResult(
            status, objective, z, paths,
            isempty(detect_cycles_in_path_solution([p for (_, p) in paths])),
            n_CG_iterations,
            n_ngroute_expansion_rounds, n_ngroute_entries,
            n_two_path_rounds, n_two_path_cuts,
            n_SR3_rounds, n_SR3_cuts,
            subpath_labels_time, path_labels_time,
            time() - start_time,
        )
    end
    function report_iteration(
        it::NamedTuple,
        phase_info::NamedTuple,
        n_CG_iterations_before::Int,
    )
        return on_iteration((;
            phase_info...,
            objective = it.objective,
            n_CG_iterations = n_CG_iterations_before + it.iteration,
            n_columns = it.n_columns,
            n_new_columns = it.n_new_columns,
        ))
    end

    start_time = time()
    n_CG_iterations = 0
    n_ngroute_expansion_rounds = 0
    n_ngroute_entries = 0
    n_two_path_rounds = 0
    n_two_path_cuts = 0
    n_SR3_rounds = 0
    n_SR3_cuts = 0
    subpath_labels_time = 0.0
    path_labels_time = 0.0
    objective_before_cuts = -Inf
    (phase, change) = (:start, 0)

    while true
        phase_info = (
            phase = phase,
            change = change,
            n_ngroute_expansion_rounds = n_ngroute_expansion_rounds,
            n_two_path_rounds = n_two_path_rounds,
            n_SR3_rounds = n_SR3_rounds,
        )
        n_CG_iterations_before = n_CG_iterations
        (timed_out, lp, CG_params) = run_column_generation!(
            rmp,
            data, graph, settings, options,
            printlist,
            ;
            ng_neighborhoods = ng_neighborhoods,
            time_limit = time_limit - (time() - start_time),
            cutoff = cutoff,
            on_iteration = (
                isnothing(on_iteration)
                ? nothing
                : (it::NamedTuple) -> report_iteration(
                    it,
                    phase_info, n_CG_iterations_before,
                )
            ),
        )
        n_CG_iterations += CG_params["counter"]
        subpath_labels_time += CG_params["sp_base_time_taken_total"]
        path_labels_time += CG_params["sp_full_time_taken_total"]
        if (
            lp["errored"]
            || CG_params["cycled"]
        )
            return build_node_result(:errored, NaN, Float64[], Tuple{Float64, Path}[])
        end
        lp_paths = collect_path_solution_support(lp, rmp.pool, data)
        if timed_out
            return build_node_result(:timed_out, lp["objective"], lp["z"], lp_paths)
        end
        # The Lagrangian bound, a lower bound on the LP value, reached the cutoff
        if CG_params["reached_cutoff"]
            return build_node_result(
                :optimal,
                CG_params["best_lagrangian_bound"],
                lp["z"], lp_paths,
            )
        end
        if !isnothing(on_phase)
            on_phase((;
                phase_info...,
                objective = lp["objective"],
                n_CG_iterations = n_CG_iterations,
            ))
        end
        # Read before the master is modified below, which discards the solution
        if (
            lp["artificial"]
            || uses_slacks(rmp)
        )
            return build_node_result(:infeasible, lp["objective"], lp["z"], lp_paths)
        end

        if options.use_adaptive_ngroute
            (found_cycles, entries_changed) = expand_ngroute_neighborhoods!(
                rmp,
                ng_neighborhoods,
                lp_paths,
                data,
                ;
                bound_disallowed_columns_to_zero = true,
            )
            if found_cycles
                n_ngroute_expansion_rounds += 1
                n_ngroute_entries += entries_changed
                (phase, change) = (:ngroute, entries_changed)
                add_message!(
                    printlist,
                    "Expanded ng-route neighborhoods by $(entries_changed)\n",
                    options.verbose,
                )
                continue
            end
        end

        objective = lp["objective"]
        if objective ≥ cutoff
            return build_node_result(:optimal, objective, lp["z"], lp_paths)
        end

        if options.use_two_path_cuts
            cuts = separate_two_path_cuts(
                lp_paths,
                rmp, data, settings, options,
                printlist,
            )
            if !isempty(cuts)
                add_two_path_cuts!(rmp, cuts)
                n_two_path_rounds += 1
                n_two_path_cuts += length(cuts)
                (phase, change) = (:two_path, length(cuts))
                continue
            end
        end

        if (
            !options.use_SR3_cuts
            || n_SR3_rounds ≥ max_SR3_rounds
            || (
                n_SR3_rounds > 0
                && objective - objective_before_cuts < SR3_tailing_off_tol * abs(objective)
            )
        )
            return build_node_result(:optimal, objective, lp["z"], lp_paths)
        end
        cuts = separate_SR3_cuts(lp_paths, data, options, printlist)
        if isempty(cuts)
            return build_node_result(:optimal, objective, lp["z"], lp_paths)
        end
        add_SR3_constraints_to_master!(rmp, cuts)
        n_SR3_rounds += 1
        n_SR3_cuts += length(cuts)
        (phase, change) = (:SR3, length(cuts))
        objective_before_cuts = objective
    end
end

function parse_pricing_method(method::String)
    if method == "subpath_monodirectional"
        return SubpathMonodirectional()
    end
    if method == "subpath_bidirectional"
        return SubpathBidirectional()
    end
    if method == "path_monodirectional"
        return PathMonodirectional()
    end
    if method == "path_bidirectional"
        return PathBidirectional()
    end
    throw(ArgumentError(
        "Unknown method \"$method\": "
        * "expected \"subpath_monodirectional\", \"subpath_bidirectional\", "
        * "\"path_monodirectional\" or \"path_bidirectional\"."
    ))
end

function parse_exploration_method(method::String)
    if method == "bestfirst"
        return BestFirst()
    end
    if method == "breadthfirst"
        return BreadthFirst()
    end
    throw(ArgumentError(
        "Unknown pricing_exploration_method \"$method\": "
        * "expected \"bestfirst\" or \"breadthfirst\"."
    ))
end

function parse_dual_smoothing(method::String, α::Float64)
    if method == "none"
        return NoSmoothing()
    end
    if method == "neame"
        return NeameSmoothing(α)
    end
    if method == "wentges"
        return WentgesSmoothing(α)
    end
    throw(ArgumentError(
        "Unknown dual_smoothing \"$method\": "
        * "expected \"none\", \"neame\" or \"wentges\"."
    ))
end

function solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts(
    data::EVRPData,
    graph::EVRPGraph,
    ;
    Env::Union{Nothing, Gurobi.Env} = nothing,
    method::String = "subpath_monodirectional",
    use_time_windows::Bool = false,
    use_load::Bool = false,
    use_nonlinear_charging::Bool = false,
    charging_function::PiecewiseLinearIncreasingConcaveFunction = montoya_charging_function(data.B),
    use_pruned_graph::Bool = true,
    prune_graph_outdegree_sequence::Vector{Int} = Int[3, 8],
    pricing_exploration_method::String = "bestfirst",
    dual_smoothing::String = "none",
    dual_smoothing_alpha::Float64 = 0.8,
    stop_on_lagrangian_bound::Bool = false,
    ngroute_neighborhood_size::Union{Int, Nothing} = nothing,
    ngroute_neighborhood_charging_size::Int = 1,
    ng_neighborhoods::Union{BitMatrix, Nothing} = nothing,
    use_adaptive_ngroute::Bool = true,
    use_two_path_cuts::Bool = false,
    max_two_path_set_size::Int = 10,
    max_two_path_cuts::Int = 20,
    use_SR3_cuts::Bool = true,
    max_SR3_cuts::Int = 5, 
    randomize_cuts::Bool = false,
    verbose::Bool = true,
    time_limit::Float64 = Inf,
    max_iters::Float64 = Inf,
)
    start_time = time()
    settings = ProblemSettings(
        use_load = use_load,
        use_time_windows = use_time_windows,
        charging_function = (
            use_nonlinear_charging
            ? charging_function
            : LinearCharging()
        ),
    )
    options = CGOptions(
        pricing_method = parse_pricing_method(method),
        pricing_exploration_method = parse_exploration_method(pricing_exploration_method),
        dual_smoothing = parse_dual_smoothing(dual_smoothing, dual_smoothing_alpha),
        stop_on_lagrangian_bound = stop_on_lagrangian_bound,
        use_pruned_graph = use_pruned_graph,
        prune_graph_outdegree_sequence = prune_graph_outdegree_sequence,
        ngroute_neighborhood_size = ngroute_neighborhood_size,
        ngroute_neighborhood_charging_size = ngroute_neighborhood_charging_size,
        use_adaptive_ngroute = use_adaptive_ngroute,
        use_two_path_cuts = use_two_path_cuts,
        max_two_path_set_size = max_two_path_set_size,
        max_two_path_cuts = max_two_path_cuts,
        use_SR3_cuts = use_SR3_cuts,
        max_SR3_cuts = max_SR3_cuts,
        randomize_cuts = randomize_cuts,
        verbose = verbose,
        max_iters = max_iters,
    )
    if isnothing(ng_neighborhoods)
        ng_neighborhoods = compute_ngroute_neighborhoods(data, options)
    end

    printlist = String[]

    start_printlist = String[]
    push!(start_printlist, 
        @sprintf(
            """
            Starting column generation on the path formulation.
            # customers:                    %3d
            # depots:                       %3d
            # charging stations:            %3d
            # vehicles:                     %3d
            use load?:                      %s
            use time windows?:              %s

            method:                         %s
            pricing exploration method:     %S
            """,
            data.n_customers,
            data.n_depots,
            data.n_charging,
            data.n_vehicles,
            use_load,
            use_time_windows,
            method,
            pricing_exploration_method,
        )
    )
    push!(start_printlist, 
        @sprintf(
            """
            ngroute neighborhood size:
                customers                   %3d
                depots                      %3d
                charging                    %3d
            """,
            get_customer_ngroute_neighborhood_size(data, options),
            1,
            options.ngroute_neighborhood_charging_size,
        )
    )
    push!(start_printlist,
        @sprintf(
            "use_adaptive_ngroute:           %s\n",
            use_adaptive_ngroute
        )
    )
    if use_two_path_cuts
        push!(start_printlist,
            @sprintf(
                """
                use_two_path_cuts?:             %s
                    max_two_path_set_size:      %3d
                    max_two_path_cuts:          %3d
                """,
                use_two_path_cuts,
                max_two_path_set_size,
                max_two_path_cuts,
            )
        )
    else
        push!(start_printlist,
            @sprintf(
                """
                use_two_path_cuts?:             %s
                """,
                use_two_path_cuts,
            )
        )
    end
    if use_SR3_cuts
        push!(start_printlist,
            @sprintf(
                """
                use_SR3_cuts?:                  %s
                    max_SR3_cuts:               %3d
                """,
                use_SR3_cuts,
                max_SR3_cuts,
            )
        )
    else
        push!(start_printlist,
            @sprintf(
                """
                use_SR3_cuts?:                  %s
                """,
                use_SR3_cuts,
            )
        )
    end

    for message in start_printlist
        add_message!(printlist, message, verbose)
    end

    initial_paths = generate_artificial_paths(data)
    add_empty_paths!(initial_paths, data)
    pool = ColumnPool()
    for (state_pair, paths) in pairs(initial_paths), p in paths
        add_column!(pool, data, p, state_pair)
    end

    add_message!(
        printlist,
        @sprintf("              |  Objective | #    paths | Time (LP) | Time (SP) | Time (SP) | Time (LP) | #    paths \n"),
        verbose,
    )
    add_message!(
        printlist,
        @sprintf("              |            |            |           |    (base) |    (full) |    (cons) |      (new) \n"),
        verbose,
    )

    rmp = build_restricted_master(
        data, pool,
        ;
        Env = Env,
    )

    local CGLP_results
    local CG_params
    local CGIP_results
    local converged = false

    SR3_list = Tuple{Float64, NTuple{3, Int}}[]
    CGLP_all_results = Dict[]
    CGIP_all_results = Dict[]
    all_params = Dict[]
    CG_all_params = Dict[]
    CG_all_ng_neighborhoods = BitMatrix[]

    while true
        continue_flag = false
        iteration_params = Dict{String, Any}()

        # Setup
        iteration_params["errored"] = false
        iteration_params["method"] = "none"
        iteration_params["ngroute_neighborhoods_expanded"] = 0
        iteration_params["ngroute_neighborhood_size"] = (
            (data.n_customers + data.n_charging)
            * mean(ng_neighborhoods[
                data.N_customers,
                vcat(data.N_customers, data.N_charging),
            ])
        )
        iteration_params["cycles_lookup_length"] = 0
        iteration_params["implemented_two_path_cuts_count"] = 0
        iteration_params["implemented_SR3_cuts_count"] = 0
        iteration_params["converged"] = false
        iteration_params["time_limit_reached"] = false

        # Run column generation
        (timed_out, CGLP_results, CG_params) = run_column_generation!(
            rmp,
            data, graph, settings, options,
            printlist,
            ;
            ng_neighborhoods = ng_neighborhoods,
            time_limit = time_limit - (time() - start_time),
        )
        push!(CGLP_all_results, CGLP_results)
        push!(CG_all_params, CG_params)
        push!(CG_all_ng_neighborhoods, copy(ng_neighborhoods))

        if (
            CGLP_results["errored"]
            || CG_params["cycled"]
        )
            add_message!(printlist, "Terminating column generation...\n", verbose)
            iteration_params["errored"] = true
            break
        end

        iteration_params["CGLP_objective"] = CGLP_results["objective"]
        iteration_params["CG_time_taken"] = CG_params["time_taken"]
        iteration_params["CGLP_artificial"] = CGLP_results["artificial"]
        iteration_params["CG_sp_time_taken_mean"] = CG_params["sp_time_taken_mean"]
        iteration_params["n_CG_iterations"] = CG_params["counter"]
        iteration_params["CG_time_limit_reached"] = CG_params["time_limit_reached"]
        iteration_params["time_limit_reached"] = CG_params["time_limit_reached"]
        CGLP_results["paths"] = collect_path_solution_support(
            CGLP_results, pool, data,
        )

        CGIP_results = solve_master_integer_program!(
            rmp,
            printlist,
            ;
            verbose = verbose,
        )
        push!(CGIP_all_results, CGIP_results)
        if CGIP_results["errored"] 
            add_message!(printlist, "Terminating column generation...\n", verbose)
            iteration_params["errored"] = true
            break
        end

        # Termination criteria
        iteration_params["CGIP_objective"] = CGIP_results["objective"]
        iteration_params["CGIP_time_taken"] = CGIP_results["time_taken"]
        iteration_params["CGIP_artificial"] = CGIP_results["artificial"]
        iteration_params["CG_LP_IP_gap"] = (
            1.0
            - CGLP_results["objective"] / CGIP_results["objective"]
        )
        CGIP_results["paths"] = collect_path_solution_support(
            CGIP_results, pool, data,
        )
        for message in [
            @sprintf("\n"),
            @sprintf(
                "Time taken (CG) (s):  %9.3f s\n",
                iteration_params["CG_time_taken"],
            ),
            @sprintf(
                "(CGLP) Objective:         %.4e\n",
                iteration_params["CGLP_objective"],
            ),
            @sprintf(
                "Time taken (IP) (s):  %9.3f s\n",
                iteration_params["CGIP_time_taken"],
            ),
            @sprintf(
                "(CGIP) Objective:         %.4e\n",
                iteration_params["CGIP_objective"],
            ),
            @sprintf(
                "%% gap:                %9.3f %%\n",
                iteration_params["CG_LP_IP_gap"] * 100.0,
            ),
        ]
            add_message!(printlist, message, verbose)
        end

        # check if converged
        if (
            !CG_params["time_limit_reached"]
            && CGIP_results["objective"] ≈ CGLP_results["objective"]
        )
            converged = true
            iteration_params["converged"] = true
        end

        if (
            CG_params["converged"]
            && !continue_flag
            && !converged
            && use_adaptive_ngroute
        )
            # see if any path in solution was non-elementary
            (found_cycles, entries_changed) = expand_ngroute_neighborhoods!(
                rmp,
                ng_neighborhoods,
                CGLP_results["paths"],
                data,
            )
            if found_cycles
                continue_flag = true
                iteration_params["method"] = "use_adaptive_ngroute"
                iteration_params["ngroute_neighborhoods_expanded"] = entries_changed
            end
            add_message!(
                printlist,
                "Expanded ng-route ng_neighborhoods by $(entries_changed)\n",
                verbose,
            )
            add_message!(printlist, "\n", verbose)
        end

        if (
            CG_params["converged"]
            && !continue_flag
            && !converged
            && use_two_path_cuts
        )
            # if no path in solution was non-elementary,
            # generate violated 2-path inequalities
            implemented_two_path_list = separate_two_path_cuts(
                CGLP_results["paths"],
                rmp, data, settings, options,
                printlist,
            )

            if length(implemented_two_path_list) != 0
                # Add violated inequalities to master problem
                add_two_path_cuts!(rmp, implemented_two_path_list)
                iteration_params["method"] = "use_two_path_cuts"
                iteration_params["implemented_two_path_cuts_count"] = (
                    length(implemented_two_path_list)
                )
                continue_flag = true
                add_message!(
                    printlist,
                    "Imposed 2-path cuts:\t\t$(length(implemented_two_path_list))\n",
                    verbose,
                )
                for (val, W) in implemented_two_path_list
                    add_message!(printlist, "$W: $val\n", verbose)
                end
                add_message!(printlist, "\n", verbose)
            end
        end

        if (
            CG_params["converged"]
            && !continue_flag
            && !converged
            && use_SR3_cuts
        )
            # if no path in solution was non-elementary and no 2-path
            # inequality was violated, generate violated SR3 inequalities
            implemented_SR3_list = separate_SR3_cuts(
                CGLP_results["paths"],
                data, options,
                printlist,
            )

            if length(implemented_SR3_list) != 0
                append!(SR3_list, implemented_SR3_list)
                # Add violated inequalities to master problem
                add_SR3_constraints_to_master!(rmp, implemented_SR3_list)
                iteration_params["method"] = "use_SR3_cuts"
                iteration_params["implemented_SR3_cuts_count"] = (
                    length(implemented_SR3_list)
                )
                continue_flag = true
                add_message!(
                    printlist,
                    "Imposed SR3 cuts:\t\t$(length(implemented_SR3_list))\n",
                    verbose,
                )
                for (val, S) in implemented_SR3_list
                    add_message!(printlist, "$S: $val\n", verbose)
                end
                add_message!(printlist, "\n", verbose)
            end
        end


        current_time_taken = time() - start_time
        add_message!(
            printlist,
            @sprintf("Total time taken (s): %9.3f s\n\n", current_time_taken),
            verbose,
        )
        iteration_params["time_taken"] = current_time_taken
        push!(all_params, iteration_params)

        if !(time_limit > current_time_taken)
            iteration_params["time_limit_reached"] = true
            break
        end
        
        if !continue_flag
            break
        end
    end

    (some_paths, z_dict) = build_state_pair_dicts(pool, rmp.z)
    return (
        CGLP_all_results,
        CGIP_all_results,
        CG_all_params,
        CG_all_ng_neighborhoods,
        all_params,
        printlist,
        some_paths,
        rmp.model,
        z_dict,
        rmp.SR3_constraints,
    )
end


function collect_path_solution_support(
    results::Dict{String, Any},
    pool::ColumnPool,
    data::EVRPData,
)
    results_paths = Tuple{Float64, Path}[]
    for (id, val) in enumerate(results["z"])
        if val > 1e-5
            push!(results_paths, (val, pool.columns[id].path))
        end
    end

    sort!(
        results_paths,
        by = (x::Tuple{Float64, Path}) -> (-compute_path_cost(data, x[2]), -x[1]),
    )
    return results_paths
end

function get_path_solution_metrics(
    sol_paths::Vector{Tuple{Float64, Path}},
    data::EVRPData,
)
    metrics = Dict{String, Any}()

    sol_paths = [(Int(round(i)), p) for (i, p) in sol_paths if length(p.arcs) > 1]
    sol_paths = vcat([repeat([p], i) for (i, p) in sol_paths]...)

    metrics["artificial"] = any([p.artificial for p in sol_paths])

    metrics["n_vehicles_used"] = length(sol_paths)
    metrics["path_lengths"] = [length(p.arcs) for p in sol_paths]
    metrics["mean_path_length"] = mean(metrics["path_lengths"])
    metrics["subpath_lengths"] = [length(s.arcs) for p in sol_paths for s in p.subpaths]
    metrics["mean_subpath_length"] = mean(metrics["subpath_lengths"])
    metrics["ps_lengths"] = [length(p.subpaths) for p in sol_paths]
    metrics["mean_ps_length"] = mean(metrics["ps_lengths"])
    
    metrics["n_recharges"] = sum(metrics["ps_lengths"] .- 1, init=0)

    metrics["path_costs"] = [compute_path_cost(data, p) for p in sol_paths]
    metrics["total_cost"] = sum(metrics["path_costs"])
    metrics["mean_path_cost"] = mean(metrics["path_costs"])

    metrics["path_driving_times"] = [
        sum(data.t[a...] for a in p.arcs)
        for p in sol_paths
    ]
    metrics["path_charging_times"] = [
        sum([a.time_diff for a in p.charging_arcs], init=0)
        for p in sol_paths
    ]
    metrics["path_total_times"] = [
        p.subpaths[end].current_time
        for p in sol_paths
    ]
    metrics["path_waiting_times"] = [
        l - dt - ct
        for (l, dt, ct) in zip(
            metrics["path_total_times"],
            metrics["path_driving_times"],
            metrics["path_charging_times"],
        )
    ]
    metrics["mean_path_driving_time"] = mean(metrics["path_driving_times"]) / data.T
    metrics["mean_path_charging_time"] = mean(metrics["path_charging_times"]) / data.T
    metrics["mean_path_total_time"] = mean(metrics["path_total_times"]) / data.T
    metrics["mean_path_waiting_time"] = mean(metrics["path_waiting_times"]) / data.T

    metrics["path_nodes"] = [
        vcat(p.arcs[1][1], [a[2] for a in p.arcs])
        for p in sol_paths
    ]
    metrics["path_nodes_print"] = [
        [data.node_labels[i] for i in nodes]
        for nodes in metrics["path_nodes"]
    ]

    return metrics
end

function write_path_solution_metrics(
    metrics::Dict{String, Any},
    fp::String,
)
    open(fp, "w+") do io::IO
        @printf(io, "Total cost:          %12d\n", metrics["total_cost"])
        @printf(io, "No. of recharges:    %12d\n", metrics["n_recharges"])
        @printf(io, "No. of vehicles:     %12d\n", metrics["n_vehicles_used"])
        print(io, "\n")
        for i in 1:length(metrics["path_costs"])
            @printf(io, "Route %2d: Cost %12d\n", i, metrics["path_costs"][i])
            for n in metrics["path_nodes_print"][i]
                @printf(io, "  %4s", n)
                if !(startswith(n, "C"))
                    print(io, "\n")
                end
            end
            print(io, "\n")
        end
    end
    return
end
