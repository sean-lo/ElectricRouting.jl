"""
    LinearCharging()

Linear charging at rate 1: charge is measured in linear-charging-time units
(`B = B_ * inverse_refueling_rate`), so charging for a duration `τ` adds `τ`
units of charge. The default charging model; the alternative is a
`PiecewiseLinearIncreasingConcaveFunction`.
"""
struct LinearCharging end

compute_charging_duration(::LinearCharging, charge_lower::Real, charge_upper::Real) =
    max(zero(charge_upper - charge_lower), charge_upper - charge_lower)

compute_end_charge(::LinearCharging, charging_duration::Real, initial_charge::Real) =
    initial_charge + charging_duration

invert(::LinearCharging) = LinearCharging()

abstract type PiecewiseLinearIncreasingFunction end 

struct PiecewiseLinearIncreasingConcaveFunction <: PiecewiseLinearIncreasingFunction
    N::Int
    x_intervals::Vector{Float64}
    x_breakpoints::Vector{Float64}
    y_intervals::Vector{Float64}
    y_breakpoints::Vector{Float64}
    slopes::Vector{Float64}
    inv_slopes::Vector{Float64}
    max_val::Float64
    inv_max_val::Float64
    function PiecewiseLinearIncreasingConcaveFunction(
        N::Int,
        x_intervals::Vector{<:Real}, 
        x_breakpoints::Vector{<:Real},
        y_intervals::Vector{<:Real},
        y_breakpoints::Vector{<:Real},
        slopes::Vector{<:Real},
        inv_slopes::Vector{<:Real},
        max_val::Real,
        inv_max_val::Real,
    )
        @assert (
            length(x_intervals) == length(x_breakpoints) - 1
            == length(y_intervals) == length(y_breakpoints) - 1
            == length(slopes) == length(inv_slopes)
            == N
        )
        @assert all(x_intervals .> 0)
        @assert all(y_intervals .> 0)
        @assert issorted(x_breakpoints)
        @assert issorted(y_breakpoints)
        @assert all(slopes .> 0)
        @assert issorted(slopes; rev=true)
        @assert all(inv_slopes .== 1 ./ slopes)
        @assert max_val == Inf
        @assert inv_max_val == sum(y_intervals) == y_breakpoints[end]
        # Concrete field types keep evaluation type-stable and allocation-free
        return new(
            N,
            convert(Vector{Float64}, x_intervals),
            convert(Vector{Float64}, x_breakpoints),
            convert(Vector{Float64}, y_intervals),
            convert(Vector{Float64}, y_breakpoints),
            convert(Vector{Float64}, slopes),
            convert(Vector{Float64}, inv_slopes),
            Float64(max_val),
            Float64(inv_max_val),
        )
    end
end

function PiecewiseLinearIncreasingConcaveFunction(
    x_intervals::Vector{<:Real}, 
    slopes::Vector{<:Real},
)
    @assert length(x_intervals) == length(slopes)
    @assert issorted(slopes; rev=true)
    @assert all(slopes .> 0)
    @assert all(x_intervals .> 0)
    y_breakpoints = vcat(0, cumsum(x_intervals .* slopes))
    y_intervals = y_breakpoints[2:end] .- y_breakpoints[1:end-1]
    return PiecewiseLinearIncreasingConcaveFunction(
        length(x_intervals),
        x_intervals, 
        vcat(0, cumsum(x_intervals)),
        y_intervals,
        y_breakpoints,
        slopes, 
        1 ./ slopes,
        Inf,
        sum(y_intervals),
    )
end

"""
    montoya_charging_function(B)

Concave piecewise-linear charging function with the shape of the 22 kW
("moderate") charger of Montoya et al. (2017, Fig. 8), scaled so that a full
charge from 0 to `B` takes time `B`, as with `LinearCharging` (Nafstad et al.
(2025) scale their "normal" charger the same way).

Montoya et al.'s breakpoints, as fractions of the full-charge time and of
the battery capacity, are about (0.61, 0.85), (0.76, 0.95) and (1, 1). They
are rounded here to rates 1.4, 0.6 and 0.2 on the time intervals 0.6B, 0.2B
and 0.2B, i.e. breakpoints (0.6B, 0.84B), (0.8B, 0.96B) and (B, B).
"""
montoya_charging_function(B::Real) = PiecewiseLinearIncreasingConcaveFunction(
    [0.6 * B, 0.2 * B, 0.2 * B],
    [1.4, 0.6, 0.2],
)

"A charging model: `LinearCharging()` or a concave piecewise-linear charging function."
const ChargingFunction = Union{LinearCharging, PiecewiseLinearIncreasingConcaveFunction}

struct PiecewiseLinearIncreasingConvexFunction <: PiecewiseLinearIncreasingFunction
    N::Int
    x_intervals::Vector{Float64}
    x_breakpoints::Vector{Float64}
    y_intervals::Vector{Float64}
    y_breakpoints::Vector{Float64}
    slopes::Vector{Float64}
    inv_slopes::Vector{Float64}
    max_val::Float64
    inv_max_val::Float64
    function PiecewiseLinearIncreasingConvexFunction(
        N::Int,
        x_intervals::Vector{<:Real}, 
        x_breakpoints::Vector{<:Real},
        y_intervals::Vector{<:Real},
        y_breakpoints::Vector{<:Real},
        slopes::Vector{<:Real},
        inv_slopes::Vector{<:Real},
        max_val::Real,
        inv_max_val::Real,
    )
        @assert (
            length(x_intervals) == length(x_breakpoints) - 1
            == length(y_intervals) == length(y_breakpoints) - 1
            == length(slopes) == length(inv_slopes)
            == N
        )
        @assert all(x_intervals .> 0)
        @assert all(y_intervals .> 0)
        @assert issorted(x_breakpoints)
        @assert issorted(y_breakpoints)
        @assert all(slopes .> 0)
        @assert issorted(slopes)
        @assert all(inv_slopes .== 1 ./ slopes)
        @assert max_val == sum(x_intervals) == x_breakpoints[end]
        @assert inv_max_val == Inf
        # Concrete field types keep evaluation type-stable and allocation-free
        return new(
            N,
            convert(Vector{Float64}, x_intervals),
            convert(Vector{Float64}, x_breakpoints),
            convert(Vector{Float64}, y_intervals),
            convert(Vector{Float64}, y_breakpoints),
            convert(Vector{Float64}, slopes),
            convert(Vector{Float64}, inv_slopes),
            Float64(max_val),
            Float64(inv_max_val),
        )
    end
end

function PiecewiseLinearIncreasingConvexFunction(
    x_intervals::Vector{<:Real}, 
    slopes::Vector{<:Real},
)
    @assert length(x_intervals) == length(slopes)
    @assert issorted(slopes)
    @assert all(slopes .> 0)
    @assert all(x_intervals .> 0)
    y_breakpoints = vcat(0, cumsum(x_intervals .* slopes))
    y_intervals = y_breakpoints[2:end] .- y_breakpoints[1:end-1]
    return PiecewiseLinearIncreasingConvexFunction(
        length(x_intervals),
        x_intervals, 
        vcat(0, cumsum(x_intervals)),
        y_intervals,
        y_breakpoints,
        slopes, 
        1 ./ slopes,
        sum(x_intervals),
        Inf,
    )
end

function (g::PiecewiseLinearIncreasingFunction)(x::T) where {T <: Real}
    for i in 1:g.N
        if x > g.x_breakpoints[i+1]
            continue
        end
        return g.y_breakpoints[i+1] - g.slopes[i] * (g.x_breakpoints[i+1] - x)
    end
    if x > g.max_val
        error("Input $x exceeds maximum value $(g.max_val) of piecewise linear function.")
    end
    return g.y_breakpoints[end]
end

function invert(g::PiecewiseLinearIncreasingConcaveFunction)
    return PiecewiseLinearIncreasingConvexFunction(
        g.N,
        g.y_intervals,
        g.y_breakpoints, 
        g.x_intervals, 
        g.x_breakpoints,
        g.inv_slopes,
        g.slopes,
        sum(g.y_intervals),
        Inf,
    )
end

function invert(g::PiecewiseLinearIncreasingConvexFunction)
    return PiecewiseLinearIncreasingConcaveFunction(
        g.N,
        g.y_intervals,
        g.y_breakpoints, 
        g.x_intervals, 
        g.x_breakpoints,
        g.inv_slopes,
        g.slopes,
        Inf,
        sum(g.x_intervals),
    )
end

function compute_charging_duration(
    g::PiecewiseLinearIncreasingConcaveFunction,
    charge_lower::Real,
    charge_upper::Real,
)
    if charge_upper <= charge_lower
        return zero(charge_lower)
    end
    if charge_upper > g.inv_max_val + TIME_CHARGE_TOL
        error(
            "Input $charge_upper exceeds maximum value $(g.inv_max_val) "
            * "of piecewise linear function."
        )
    end
    # Absorb rounding error above the maximum value
    charge_upper = min(charge_upper, g.inv_max_val)
    val = zero(charge_lower)
    iL = 0
    for i in 1:g.N
        if charge_lower > g.y_breakpoints[i+1]
            continue
        end
        val -= (charge_lower - g.y_breakpoints[i]) * g.inv_slopes[i]
        iL = i
        break
    end
    for i in iL:g.N
        if charge_upper > g.y_breakpoints[i+1]
            continue
        end
        val -= (g.y_breakpoints[i+1] - charge_upper) * g.inv_slopes[i]
        return val + g.x_breakpoints[i+1] - g.x_breakpoints[iL]
    end
end

# function compute_charging_duration(
#     g::PiecewiseLinearIncreasingConcaveFunction,
#     ginv::PiecewiseLinearIncreasingConvexFunction,
#     charge_lower::Real,
#     charge_upper::Real,
# )
#     @assert charge_lower ≤ ginv.max_val "Input $charge_lower exceeds maximum value $(ginv.max_val) of piecewise linear function."
#     @assert charge_upper ≤ g.inv_max_val "Input $charge_upper exceeds maximum value $(g.inv_max_val) of piecewise linear function."
#     return ginv(charge_upper) - ginv(charge_lower)
# end

function compute_end_charge(
    g::PiecewiseLinearIncreasingConcaveFunction,
    charging_duration::Real,
    initial_charge::Real,
)
    charging_duration_L = zero(charging_duration)
    iL = 0
    iR = 0
    for i in 1:g.N
        if g.y_breakpoints[i+1] < initial_charge
            continue
        end
        # Here, g.y_breakpoints[i] < initial_charge <= g.y_breakpoints[i+1]
        charging_duration_L = (g.y_breakpoints[i+1] - initial_charge) * g.inv_slopes[i] 
        if charging_duration_L ≥ charging_duration
            return initial_charge + charging_duration * g.slopes[i]
        end
        iL = i
        break
    end
    charging_duration -= charging_duration_L
    x_breakpoint_R = g.x_breakpoints[iL+1] + charging_duration
    # println(x_breakpoint_L + charging_duration)
    for i in iL+1:g.N
        if x_breakpoint_R ≥ g.x_breakpoints[i+1]
            charging_duration -= g.x_intervals[i]
            continue
        end
        # Here, g.x_breakpoints[i] <= (x_breakpoint_L + charging_duration) <= g.x_breakpoints[i+1]
        return g.y_breakpoints[i] + (charging_duration * g.slopes[i])
    end
    return g.y_breakpoints[end]
end

"""
    PiecewiseLinearFunction(xs, ys)

Continuous piecewise-linear function through the points `(xs[k], ys[k])`,
defined on `[xs[1], xs[end]]`, with `xs` sorted. Unlike a
`PiecewiseLinearIncreasingFunction`, it can have any shape: flat pieces,
neither convex nor concave. Evaluating it outside its domain returns the
value at the nearest end.

It represents the resource functions of the labeling algorithm of Nafstad,
Desaulniers & Stålhane (2025), such as the earliest departure time as a
function of the state of charge. `shift_along_arc`,
`clamp_time_window_forward` and `compute_charging_envelope_forward` are the
steps of their forward recursion (5)-(9).
"""
struct PiecewiseLinearFunction
    xs::Vector{Float64}
    ys::Vector{Float64}
    function PiecewiseLinearFunction(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
        @assert length(xs) == length(ys) ≥ 1
        @assert issorted(xs)
        return new(convert(Vector{Float64}, xs), convert(Vector{Float64}, ys))
    end
end

function (f::PiecewiseLinearFunction)(x::Real)
    x = clamp(x, f.xs[1], f.xs[end])
    i = searchsortedlast(f.xs, x)
    if i >= length(f.xs)
        return f.ys[end]
    end
    return f.ys[i] + (f.ys[i+1] - f.ys[i]) * (x - f.xs[i]) / (f.xs[i+1] - f.xs[i])
end

"""
    PiecewiseLinearFunction(g, hi)

The function `g` restricted to `[0, hi]`: a `PiecewiseLinearIncreasingFunction`,
or `LinearCharging` (the identity). For example,
`PiecewiseLinearFunction(invert(g), B)` is the time needed to charge from empty
to each state of charge in `[0, B]`.
"""
function PiecewiseLinearFunction(g::PiecewiseLinearIncreasingFunction, hi::Real)
    if hi > g.max_val + TIME_CHARGE_TOL
        error(
            "Interval [0, $hi] exceeds the domain [0, $(g.max_val)] "
            * "of the piecewise linear function."
        )
    end
    xs = build_PWL_breakpoints(0.0, Float64(hi), g.x_breakpoints)
    return PiecewiseLinearFunction(xs, [g(min(x, g.max_val)) for x in xs])
end

PiecewiseLinearFunction(::LinearCharging, hi::Real) = PiecewiseLinearFunction(
    [0.0, hi],
    [0.0, hi],
)

"Sorted breakpoints in [lo, hi] from `lo`, `hi` and the given collections, without near-duplicates."
function build_PWL_breakpoints(
    lo::Float64,
    hi::Float64,
    collections::AbstractVector{<:Real}...,
)
    pts = Float64[lo, hi]
    for c in collections, x in c
        if lo < x < hi
            push!(pts, x)
        end
    end
    sort!(pts)
    grid = Float64[pts[1]]
    for x in pts[2:end]
        if x - grid[end] > 1e-9
            push!(grid, x)
        end
    end
    return grid
end

"Points of `xs` plus the points where the linear interpolation of `ys` crosses `level`."
function add_PWL_level_crossings(xs::Vector{Float64}, ys::Vector{Float64}, level::Float64)
    new_xs = Float64[xs[1]]
    new_ys = Float64[ys[1]]
    for i in 1:length(xs)-1
        a, b = ys[i], ys[i+1]
        if (a - level) * (b - level) < 0
            push!(new_xs, xs[i] + (level - a) / (b - a) * (xs[i+1] - xs[i]))
            push!(new_ys, level)
        end
        push!(new_xs, xs[i+1])
        push!(new_ys, b)
    end
    return (new_xs, new_ys)
end

"""
    shift_along_arc(f, q, t)

Travel along an arc that uses energy `q` and time `t`, for `f` defined on
`[0, y_max]`: y ↦ f(y + q) + t on `[0, y_max - q]`. Returns `nothing` if
`y_max < q` (no state of charge suffices).
"""
function shift_along_arc(f::PiecewiseLinearFunction, q::Real, t::Real)
    y_max = f.xs[end] - q
    if y_max < - TIME_CHARGE_TOL
        return nothing
    end
    y_max = max(y_max, 0.0)
    xs = build_PWL_breakpoints(0.0, y_max, f.xs .- q)
    return PiecewiseLinearFunction(xs, [f(x + q) + t for x in xs])
end

"""
    clamp_time_window_forward(f, α, β)

Arrival in the time window `[α, β]`, for a nondecreasing `f`: max(α, f),
restricted to where f ≤ β. Returns `nothing` if f > β everywhere.
"""
function clamp_time_window_forward(f::PiecewiseLinearFunction, α::Real, β::Real)
    if f.ys[1] > β + TIME_CHARGE_TOL
        return nothing
    end
    (xs, ys) = add_PWL_level_crossings(f.xs, f.ys, Float64(α))
    (xs, ys) = add_PWL_level_crossings(xs, ys, Float64(β))
    # f is nondecreasing: keep the prefix where it is at most β
    n = something(findfirst(>(β + TIME_CHARGE_TOL), ys), length(ys) + 1) - 1
    return PiecewiseLinearFunction(xs[1:n], max.(Float64(α), ys[1:n]))
end

"""
    compute_charging_envelope_forward(f, G, B)

Charging (or not) at a station, for `f` defined on `[0, y_max]` and `G` the
time needed to charge from empty: y ↦ G(y) + min over y0 ≤ min(y, y_max) of
(f(y0) - G(y0)), on `[0, B]`. With y0 = y (no charging) it is at most f.
"""
function compute_charging_envelope_forward(
    f::PiecewiseLinearFunction,
    G::PiecewiseLinearFunction,
    B::Real,
)
    xs = build_PWL_breakpoints(0.0, f.xs[end], f.xs, G.xs)
    φ = [f(x) - G(x) for x in xs]
    # running minimum of φ, exact between breakpoints
    m_xs = Float64[xs[1]]
    m_ys = Float64[φ[1]]
    M = φ[1]
    for i in 1:length(xs)-1
        a, b = φ[i], φ[i+1]
        if b < M
            if a > M
                push!(m_xs, xs[i] + (M - a) / (b - a) * (xs[i+1] - xs[i]))
                push!(m_ys, M)
            end
            M = b
        end
        push!(m_xs, xs[i+1])
        push!(m_ys, M)
    end
    m = PiecewiseLinearFunction(m_xs, m_ys)    # constant beyond y_max, since evaluation clamps
    grid = build_PWL_breakpoints(0.0, Float64(B), m.xs, G.xs)
    return PiecewiseLinearFunction(grid, [G(y) + m(y) for y in grid])
end

"""
    reflect_charging_time(G, B)

The charging-time function of the reversed instance: G̃(y) = G(B) - G(B - y)
on [0, B], for `G` the time needed to charge from empty to each state of
charge in [0, B].

A feasible route can be scheduled to end with an empty battery (charge less at
its last station), and then the reversed route has state of charge B - y
wherever the route has y (Desaulniers et al. 2016, Section 4.1.2). Charging
from a to b takes G(b) - G(a) in the route and G̃(B - a) - G̃(B - b), the same,
in the reversed route. So a route is feasible under G exactly when the
reversed route is feasible under G̃ in the reversed instance (`reverse_data`),
and backward labeling is forward labeling there. G̃ is concave when G is
convex; `compute_charging_envelope_forward` needs neither.
"""
function reflect_charging_time(G::PiecewiseLinearFunction, B::Real)
    @assert (
        G.xs[1] == 0
        && G.xs[end] ≥ B - TIME_CHARGE_TOL
    )
    xs = build_PWL_breakpoints(0.0, Float64(B), B .- G.xs)
    G_B = G(B)
    return PiecewiseLinearFunction(xs, [G_B - G(B - y) for y in xs])
end

"""
    check_PWL_dominates(f1, f2)

Whether f1(y) ≤ f2(y) wherever `f2` is defined, for functions of the state of
charge defined on intervals [0, y_max]: the domain of `f2` lies in that of
`f1`, and the inequality holds at the breakpoints of both in it, between which
both are linear. Condition (25) of Nafstad et al. (2025), with the tolerance
TIME_CHARGE_TOL.
"""
function check_PWL_dominates(f1::PiecewiseLinearFunction, f2::PiecewiseLinearFunction)
    y_max = f2.xs[end]
    if f1.xs[end] < y_max - TIME_CHARGE_TOL
        return false
    end
    for (x, y) in zip(f2.xs, f2.ys)
        if f1(x) > y + TIME_CHARGE_TOL
            return false
        end
    end
    for x in f1.xs
        if x > y_max
            break
        end
        if f1(x) > f2(x) + TIME_CHARGE_TOL
            return false
        end
    end
    return true
end

"""
    compute_min_join_time(f, f_rev, q, t, B)

Joining, along an arc (i, j) with energy `q` and travel time `t`, a forward
label at i (earliest departure `f(y)` from i with state of charge y) and a
label of the reversed instance at j (earliest reversed departure `f_rev(ỹ)`
from j, in reversed time and charge; see `reflect_charging_time`). Returns the
minimum over the arrival charge y at j of

    f(y + q) + t + f_rev(B - y),

the earliest arrival at j minus the latest arrival that the rest of the route
allows with charge y. The joined route is feasible iff it is at most 0 (up to
TIME_CHARGE_TOL); `Inf` if no arrival charge is in both domains. The function
is linear between the breakpoints of both labels, so it is minimized at one
of them.
"""
function compute_min_join_time(
    f::PiecewiseLinearFunction,
    f_rev::PiecewiseLinearFunction,
    q::Real,
    t::Real,
    B::Real,
)
    compute_join_gap(y::Real) = f(y + q) + t + f_rev(B - y)

    lo = max(0.0, B - f_rev.xs[end])
    hi = f.xs[end] - q
    if lo > hi + TIME_CHARGE_TOL
        return Inf
    end
    hi = max(hi, lo)
    best = min(compute_join_gap(lo), compute_join_gap(hi))
    for x in f.xs
        y = x - q
        if lo < y < hi
            best = min(best, compute_join_gap(y))
        end
    end
    for x in f_rev.xs
        y = B - x
        if lo < y < hi
            best = min(best, compute_join_gap(y))
        end
    end
    return best
end
