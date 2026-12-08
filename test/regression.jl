# Regression check for refactors: runs small multidepot instances through both
# pricing methods and checks invariants that must hold for any correct
# implementation, plus (optionally) exact agreement with a frozen baseline.
#
# Always checked (failure = bug):
#   1. First-round CGLP objective (initial ng-relaxation, no cuts) equals the
#      baseline and is the same for both methods. It is the optimum of a fixed
#      LP, so it does not depend on column order or the pricing method.
#   2. If CG converged (exact pricing): final CGLP ≤ best known solution (BKS)
#      in data/evrptw_multidepot/Solutions. BKS routes are elementary, so they
#      are feasible for the ng-relaxation and SR3 cuts.
#   3. Final CGLP ≤ final CGIP.
#   4. The CGIP solution is a valid solution (check_solution_feasibility).
#   5. Every generated column is feasible (check_path_feasibility).
# Reported only (checked with --strict): final CGLP/CGIP equal to the baseline.
# These can legitimately change when a refactor changes the column pool or cut
# selection. The CGIP-vs-BKS gap is always reported only: CGIP is a heuristic.
#
# Usage (from the repo root):
#   julia --project=. test/regression.jl                    # check invariants
#   julia --project=. test/regression.jl --strict           # also require baseline match
#   julia --project=. test/regression.jl --write-baseline   # overwrite baseline
#
# Exits with status 1 if any check fails.

using TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
for f in [
    "utils", 
    "nonlinear_charging", 
    "read_evrptw_data", 
    "path_formulation",
    "subpath_stitching", 
    "desaulniers_benchmark", 
    "feasibility",
]
    include(joinpath(ROOT, "src", f * ".jl"))
end

const BASELINE_FP = joinpath(@__DIR__, "regression_baseline.toml")
const DATA_DIR = joinpath(ROOT, "data", "evrptw_multidepot")
const INSTANCES = [
    "016_08_small_01", "016_08_small_02", "016_08_small_03",
    "016_08_big_01", "016_08_big_02", "016_08_big_03",
]
const METHODS = ["ours", "benchmark"]
const RTOL = 1e-6

# Settings of experiments/multidepot/03a, which produced data/evrptw_multidepot/Solutions
const N_VEHICLES = 10
const CG_KWARGS = (
    use_time_windows = true,
    use_load = true,
    use_nonlinear_charging = false,
    use_pruned_graph = true,
    exploration_method = "breadthfirst",
    use_ngroute = true,
    ngroute_neighborhood_size = 5,
    ngroute_neighborhood_charging_size = 0,
    use_adaptive_ngroute = true,
    use_SR3_cuts = true,
    use_lmSR3_cuts = false,
    time_limit = 600.0,
    verbose = false,
)

"Best known solution: the smaller total cost among the stored solution files."
function read_bks(instance::String)
    costs = Float64[]
    for suffix in ["", "_benchmark"]
        fp = joinpath(DATA_DIR, "Solutions", instance * suffix * ".txt")
        isfile(fp) || continue
        line = first(l for l in readlines(fp) if startswith(l, "Total cost"))
        push!(costs, parse(Float64, split(line)[end]))
    end
    return minimum(costs)
end

function run_one(instance::String, method::String, env)
    data = read_evrptw_instance(instance, N_VEHICLES, 1; multidepot = true, data_dir = DATA_DIR)
    graph = generate_graph_from_data(data)
    res = path_formulation_column_generation_with_adaptive_ngroute_SR3_cuts(
        data, graph; Env = env, method = method, CG_KWARGS...,
    )
    (CGLP_all_results, CGIP_all_results, CG_all_params, _, _, _, some_paths, _, _, _) = res
    column_failures = check_paths_feasibility(
        some_paths, data;
        use_load = CG_KWARGS.use_load,
        use_time_windows = CG_KWARGS.use_time_windows,
    )
    (_, solution_errors, solution_warnings) = check_solution_feasibility(
        CGIP_all_results[end]["paths"], data;
        use_load = CG_KWARGS.use_load,
        use_time_windows = CG_KWARGS.use_time_windows,
    )
    return Dict(
        "LP_first" => CGLP_all_results[1]["objective"],
        "LP_final" => CGLP_all_results[end]["objective"],
        "IP_final" => CGIP_all_results[end]["objective"],
        "CG_converged" => CG_all_params[end]["converged"],
        "n_columns" => sum(length(v) for v in values(some_paths)),
        "n_infeasible_columns" => length(column_failures),
        "solution_errors" => solution_errors,
        "solution_warnings" => solution_warnings,
    )
end

function main(args)
    write_baseline = "--write-baseline" in args
    strict = "--strict" in args
    env = Gurobi.Env()

    results = Dict{String, Any}()
    for instance in INSTANCES, method in METHODS
        key = "$(instance)/$(method)"
        t = @elapsed r = run_one(instance, method, env)
        results[key] = r
        bks = read_bks(instance)
        @printf("%-28s LP1 %10.1f  LP %10.1f  IP %10.1f  BKS %10.1f  IP gap to BKS %6.2f%%  cols %5d  (%.1f s)\n",
            key, r["LP_first"], r["LP_final"], r["IP_final"], bks,
            100 * (r["IP_final"] - bks) / bks, r["n_columns"], t)
        foreach(w -> println("    warning: ", w), r["solution_warnings"])
    end

    if write_baseline
        baseline = Dict(
            key => Dict(f => r[f] for f in ["LP_first", "LP_final", "IP_final", "CG_converged"])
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
        (instance, method) = String.(split(key, "/"))
        b = baseline[key]
        bks = read_bks(instance)
        # 1. first-round LP: baseline and cross-method agreement
        if !isapprox(r["LP_first"], b["LP_first"]; rtol = RTOL)
            push!(failed, "$key: LP_first = $(r["LP_first"]), baseline $(b["LP_first"])")
        end
        other = results["$(instance)/$(method == "ours" ? "benchmark" : "ours")"]
        if method == "ours" && !isapprox(r["LP_first"], other["LP_first"]; rtol = RTOL)
            push!(failed, "$instance: LP_first differs between methods: $(r["LP_first"]) vs $(other["LP_first"])")
        end
        # 2. valid lower bound
        if r["CG_converged"] && r["LP_final"] > bks * (1 + RTOL)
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
    if isempty(failed)
        println("\nRegression check PASSED ($(length(results)) runs$(strict ? ", strict" : "")).")
        return 0
    else
        println("\nRegression check FAILED:")
        foreach(m -> println("  ", m), failed)
        return 1
    end
end

exit(main(ARGS))
