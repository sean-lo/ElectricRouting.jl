# Time column generation (total and pricing) on multidepot instances.
#
#   julia --project=. benchmarks/timing.jl [--reps N] [--first-run K] [--time-limit S] [--nonlinear] METHODS INSTANCE...
#
# METHODS is a comma-separated list, e.g.
# "subpath_monodirectional,path_monodirectional". Each instance and method is
# run N times (default 2) after a warm-up on 016_08_small_03, and prints one
# line per run (`--nonlinear` uses the default nonlinear charging
# function instead of linear charging):
#
#   016_08_big_01/subpath_monodirectional   run 1  total    3.26 s  pricing    2.55 s  LP 115130.0  IP 115130.0  cols 2754
#
# The package comes from the active project, so `--project=<dir>` times the code
# in <dir>; benchmarks/compare.sh uses this to time a previous commit.
using ElectricRouting, Gurobi

const DATA_DIR = joinpath(@__DIR__, "..", "data", "evrptw_multidepot")

function parse_args(args)
    reps, first_run, time_limit, nonlinear = 2, 1, 600.0, false
    positional = String[]
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--reps"
            reps = parse(Int, args[i += 1])
        elseif a == "--first-run"
            first_run = parse(Int, args[i += 1])
        elseif a == "--time-limit"
            time_limit = parse(Float64, args[i += 1])
        elseif a == "--nonlinear"
            nonlinear = true
        else
            push!(positional, a)
        end
        i += 1
    end
    length(positional) >= 2 || error(
        "usage: timing.jl [--reps N] [--first-run K] [--time-limit S] [--nonlinear] METHODS INSTANCE...",
    )
    methods = String.(split(positional[1], ","))
    return (; reps, first_run, time_limit, nonlinear, methods, instances = positional[2:end])
end

function run_instance(env, inst, method, time_limit, nonlinear)
    data = read_evrptw_instance(inst, 1; multidepot = true, data_dir = DATA_DIR)
    graph = generate_graph_from_data(data)
    t = @elapsed res = solve_master_linear_relaxation_with_adaptive_ngroute_SR3_cuts(
        data, graph;
        Env = env, method = method,
        use_time_windows = true, use_load = true, use_nonlinear_charging = nonlinear,
        use_pruned_graph = true, pricing_exploration_method = "bestfirst",
        ngroute_neighborhood_size = 5, ngroute_neighborhood_charging_size = 1,
        use_adaptive_ngroute = true, use_SR3_cuts = true,
        time_limit = time_limit, verbose = false,
    )
    sp = sum(sum(p["sp_total_time_taken"]) for p in res[3])
    cols = sum(length(v) for v in values(res[7]))
    return (t, sp, res[1][end]["objective"], res[2][end]["objective"], cols)
end

function main(args)
    opts = parse_args(args)
    env = Gurobi.Env()
    for m in opts.methods
        run_instance(env, "016_08_small_03", m, opts.time_limit, opts.nonlinear)   # warm-up
    end
    for inst in opts.instances, m in opts.methods, r in opts.first_run:(opts.first_run + opts.reps - 1)
        (t, sp, lp, ip, cols) = run_instance(env, inst, m, opts.time_limit, opts.nonlinear)
        println(
            rpad("$inst/$m", 40), " run $r  total ", lpad(round(t, digits = 2), 7),
            " s  pricing ", lpad(round(sp, digits = 2), 7),
            " s  LP ", lp, "  IP ", ip, "  cols ", cols,
        )
        flush(stdout)
    end
end

main(ARGS)
