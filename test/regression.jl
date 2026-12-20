# Regression check for refactors: runs small multidepot instances through all
# pricing methods, with linear and with nonlinear charging (the default
# montoya_charging_function; "subpath_bidirectional" with linear charging
# only), and checks invariants that must hold for any correct implementation,
# plus (optionally) exact agreement with a frozen baseline. Runs are keyed
# "instance/method" (linear charging) and "instance/method/nonlinear".
#
# Always checked (failure = bug):
#   1. First-round CGLP objective (initial ng-relaxation, no cuts) equals the
#      baseline and is the same for all methods with the same charging. It is
#      the optimum of a fixed LP, so it does not depend on column order or the
#      pricing method.
#   2. Linear charging, if CG converged (exact pricing) and the instance has
#      a best known solution (BKS) in data/evrptw_multidepot/Solutions: final
#      CGLP ≤ BKS. BKS routes are elementary, so they are feasible for the
#      ng-relaxation and SR3 cuts. The BKS are for linear charging, so this
#      does not apply to nonlinear runs. (The instances were regenerated with
#      customers kept away from depots and stations, and have no stored
#      solutions yet, so this check is skipped for now.)
#   3. Final CGLP ≤ final CGIP.
#   4. The CGIP solution is a valid solution (check_solution_feasibility).
#   5. Every generated column is feasible (check_path_feasibility).
# Reported only (checked with --strict): final CGLP/CGIP equal to the baseline.
# These can legitimately change when a refactor changes the column pool or cut
# selection. The CGIP-vs-BKS gap is always reported only: CGIP is a heuristic,
# and for nonlinear runs it compares with the linear-charging BKS.
# Runtimes (wall time of the column generation call, after one untimed warm-up
# run per method and charging model) are stored in the baseline and compared
# with it by method, for information only: they are never checked.
#
# Usage (from the repo root):
#   julia --project=. test/regression.jl                    # check invariants
#   julia --project=. test/regression.jl --strict           # also require baseline match
#   julia --project=. test/regression.jl --write-baseline   # overwrite baseline
#
# Exits with status 1 if any check fails.

using TOML
using Printf
using Gurobi
using ElectricRouting

const ROOT = normpath(joinpath(@__DIR__, ".."))

const BASELINE_FP = joinpath(@__DIR__, "regression_baseline.toml")
const DATA_DIR = joinpath(ROOT, "data", "evrptw_multidepot")
const INSTANCES = [
    "016_08_small_01", "016_08_small_02", "016_08_small_03",
    "016_08_big_01", "016_08_big_02", "016_08_big_03",
]
const METHODS = ["subpath_monodirectional", "subpath_bidirectional", "path_monodirectional", "path_bidirectional"]
const CHARGING = [false, true] # use_nonlinear_charging
# Methods that support only linear charging
const LINEAR_ONLY_METHODS = ["subpath_bidirectional"]

"The methods to run with linear (`nonlinear = false`) or nonlinear charging."
function get_methods_for_charging(nonlinear::Bool)
    return (
        nonlinear
        ? setdiff(METHODS, LINEAR_ONLY_METHODS)
        : METHODS
    )
end
const RTOL = 1e-6

# Settings of experiments/multidepot/03a, except best-first exploration and one
# customer in each station's ng-neighborhood (03a used breadth-first exploration
# and none)
const CG_KWARGS = (
    use_time_windows = true,
    use_load = true,
    use_pruned_graph = true,
    pricing_exploration_method = "bestfirst",
    ngroute_neighborhood_size = 5,
    ngroute_neighborhood_charging_size = 1,
    use_adaptive_ngroute = true,
    use_SR3_cuts = true,
    time_limit = 600.0,
    verbose = false,
)

"Best known solution: the smaller total cost among the stored solution files, or `nothing` if there are none."
function read_bks(instance::String)
    costs = Float64[]
    for suffix in ["", "_benchmark"]
        fp = joinpath(DATA_DIR, "Solutions", instance * suffix * ".txt")
        isfile(fp) || continue
        line = first(l for l in readlines(fp) if startswith(l, "Total cost"))
        push!(costs, parse(Float64, split(line)[end]))
    end
    return isempty(costs) ? nothing : minimum(costs)
end

run_key(instance, method, nonlinear) = nonlinear ? "$(instance)/$(method)/nonlinear" : "$(instance)/$(method)"

function run_one(instance::String, method::String, nonlinear::Bool, env)
    data = read_evrptw_instance(instance, 1; multidepot = true, data_dir = DATA_DIR)
    graph = generate_graph_from_data(data)
    runtime = @elapsed res = solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts(
        data, graph; Env = env, method = method, use_nonlinear_charging = nonlinear, CG_KWARGS...,
    )
    (CGLP_all_results, CGIP_all_results, CG_all_params, _, _, _, some_paths, _, _, _) = res
    charging_function = nonlinear ? montoya_charging_function(data.B) : LinearCharging()
    column_failures = check_paths_feasibility(
        some_paths, data;
        use_load = CG_KWARGS.use_load,
        use_time_windows = CG_KWARGS.use_time_windows,
        charging_function = charging_function,
    )
    (_, solution_errors, solution_warnings) = check_solution_feasibility(
        CGIP_all_results[end]["paths"], data;
        use_load = CG_KWARGS.use_load,
        use_time_windows = CG_KWARGS.use_time_windows,
        charging_function = charging_function,
    )
    return Dict(
        "LP_first" => CGLP_all_results[1]["objective"],
        "LP_final" => CGLP_all_results[end]["objective"],
        "IP_final" => CGIP_all_results[end]["objective"],
        "CG_converged" => CG_all_params[end]["converged"],
        "n_columns" => sum(length(v) for v in values(some_paths)),
        "time" => runtime,
        "n_infeasible_columns" => length(column_failures),
        "solution_errors" => solution_errors,
        "solution_warnings" => solution_warnings,
    )
end

function main(args)
    write_baseline = "--write-baseline" in args
    strict = "--strict" in args
    env = Gurobi.Env()

    # Warm-up, so that compilation is not timed
    for nonlinear in CHARGING, method in get_methods_for_charging(nonlinear)
        run_one(first(INSTANCES), method, nonlinear, env)
    end

    results = Dict{String, Any}()
    for nonlinear in CHARGING, instance in INSTANCES, method in get_methods_for_charging(nonlinear)
        key = run_key(instance, method, nonlinear)
        r = run_one(instance, method, nonlinear, env)
        results[key] = r
        bks = read_bks(instance)
        bks_str = isnothing(bks) ? @sprintf("%10s  IP gap to BKS %7s", "--", "--") :
            @sprintf("%10.1f  IP gap to BKS %6.2f%%", bks, 100 * (r["IP_final"] - bks) / bks)
        @printf("%-42s LP1 %10.1f  LP %10.1f  IP %10.1f  BKS %s  cols %5d  (%.1f s)\n",
            key, r["LP_first"], r["LP_final"], r["IP_final"], bks_str, r["n_columns"], r["time"])
        foreach(w -> println("    warning: ", w), r["solution_warnings"])
    end

    if write_baseline
        baseline = Dict(
            key => Dict(f => r[f] for f in ["LP_first", "LP_final", "IP_final", "CG_converged", "time"])
            for (key, r) in results
        )
        open(BASELINE_FP, "w") do io
            TOML.print(io, baseline; sorted = true)
        end
        println("Wrote baseline to $BASELINE_FP")
        return 0
    end

    baseline = TOML.parsefile(BASELINE_FP)
    failed = String[]
    notes = String[]
    for (key, r) in sort(collect(results); by = first)
        parts = String.(split(key, "/"))
        (instance, method) = (parts[1], parts[2])
        nonlinear = length(parts) == 3
        b = baseline[key]
        bks = read_bks(instance)
        # 1. first-round LP: baseline and cross-method agreement
        if !isapprox(r["LP_first"], b["LP_first"]; rtol = RTOL)
            push!(failed, "$key: LP_first = $(r["LP_first"]), baseline $(b["LP_first"])")
        end
        subpath = results[run_key(instance, "subpath_monodirectional", nonlinear)]
        if method != "subpath_monodirectional" && !isapprox(r["LP_first"], subpath["LP_first"]; rtol = RTOL)
            push!(failed, "$key: LP_first = $(r["LP_first"]) differs from subpath_monodirectional: $(subpath["LP_first"])")
        end
        # 2. valid lower bound (linear charging)
        if !nonlinear && !isnothing(bks) && r["CG_converged"] && r["LP_final"] > bks * (1 + RTOL)
            push!(failed, "$key: converged LP_final = $(r["LP_final"]) exceeds BKS $bks")
        end
        # 3. LP ≤ IP
        if r["LP_final"] > r["IP_final"] * (1 + RTOL)
            push!(failed, "$key: LP_final = $(r["LP_final"]) exceeds IP_final = $(r["IP_final"])")
        end
        # 4. valid integer solution
        foreach(e -> push!(failed, "$key: solution: $e"), r["solution_errors"])
        # 5. feasible columns
        if r["n_infeasible_columns"] > 0
            push!(failed, "$key: $(r["n_infeasible_columns"]) infeasible columns")
        end
        # baseline agreement of final values (strict only)
        for field in ["LP_final", "IP_final", "CG_converged"]
            same = field == "CG_converged" ? r[field] == b[field] : isapprox(r[field], b[field]; rtol = RTOL)
            if !same
                push!(strict ? failed : notes, "$key: $field = $(r[field]), baseline $(b[field])")
            end
        end
    end

    if !isempty(notes)
        println("\nDifferences from baseline (not failures without --strict):")
        foreach(m -> println("  ", m), notes)
    end
    print_runtimes(results, baseline)
    if isempty(failed)
        println("\nRegression check PASSED ($(length(results)) runs$(strict ? ", strict" : "")).")
        return 0
    else
        println("\nRegression check FAILED:")
        foreach(m -> println("  ", m), failed)
        return 1
    end
end

"""
Print the total runtime of each method and charging model over the instances,
next to the baseline's total (shown as "--" if a baseline run has no time).
"""
function print_runtimes(results, baseline)
    println("\nRuntimes (s), column generation only (not checked):")
    @printf("  %-28s %9s %9s %7s\n", "", "now", "baseline", "ratio")
    for nonlinear in CHARGING, method in get_methods_for_charging(nonlinear)
        run_keys = [run_key(instance, method, nonlinear) for instance in INSTANCES]
        now = sum(results[k]["time"] for k in run_keys)
        label = nonlinear ? "$method/nonlinear" : method
        if all(k -> haskey(baseline, k) && haskey(baseline[k], "time"), run_keys)
            before = sum(baseline[k]["time"] for k in run_keys)
            @printf("  %-28s %9.2f %9.2f %6.2fx\n", label, now, before, now / before)
        else
            @printf("  %-28s %9.2f %9s %7s\n", label, now, "--", "--")
        end
    end
end

exit(main(ARGS))
