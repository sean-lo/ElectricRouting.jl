using DataStructures

"""
    compute_min_reduced_costs(all_path_labels)

Minimum reduced cost of the routes from each start depot, given the
nondominated path labels `all_path_labels[start_depot][end_depot]` at the
end of labeling (each sorted by reduced cost, cut duals included). The
empty route at a start depot is among the labels, with reduced cost 0, so
the minimum is at most 0 at depots where it is kept.
"""
function compute_min_reduced_costs(
    all_path_labels::Dict{Int, Dict{Int, Vector{L}}},
) where {L <: Label}
    return Dict{Int, Float64}(
        start_depot => minimum(
            (first(bucket).cost for bucket in values(labels) if !isempty(bucket));
            init = Inf,
        )
        for (start_depot, labels) in pairs(all_path_labels)
    )
end

function compute_ngroute_neighborhoods(
    data::EVRPData,
    ngroute_neighborhood_size::Int,
    ngroute_neighborhood_charging_size::Int,
    ;
)
    """
    neighborhoods[i,j] == 1 iff node i is in the ng-neighborhood of node j 
    """
    if !(1 ≤ ngroute_neighborhood_size ≤ data.n_customers)
        error()
    end
    if !(0 ≤ ngroute_neighborhood_charging_size ≤ data.n_customers)
        error()
    end
    neighborhoods = falses(data.n_nodes, data.n_nodes)
    for i in data.N_customers
        customers_by_distance = sortperm(data.c[i, data.N_customers])
        neighborhoods[customers_by_distance[1:ngroute_neighborhood_size], i] .= true
        # do not include any charging stations / depots in the neighborhoods of customers,
        # since there is no limit on repeat visits to charging stations / depots
    end
    for i in data.N_depots
        # Include itself
        neighborhoods[i,i] = true
    end
    for i in data.N_charging
        neighborhoods[i,i] = true
        customers_by_distance = sortperm(data.c[i, data.N_customers])
        neighborhoods[
            customers_by_distance[1:ngroute_neighborhood_charging_size],
            i,
        ] .= true
    end
    return neighborhoods
end

"""
    get_customer_ngroute_neighborhood_size(data, options::CGOptions)

`options.ngroute_neighborhood_size`, or ⌈√(number of customers)⌉ if it is
`nothing`.
"""
get_customer_ngroute_neighborhood_size(data::EVRPData, options::CGOptions) = something(
    options.ngroute_neighborhood_size, Int(ceil(sqrt(data.n_customers))),
)

"""
    compute_ngroute_neighborhoods(data, options::CGOptions)

The initial ng-neighborhoods given by `options`: see
`get_customer_ngroute_neighborhood_size` and
`options.ngroute_neighborhood_charging_size`.
"""
function compute_ngroute_neighborhoods(data::EVRPData, options::CGOptions)
    return compute_ngroute_neighborhoods(
        data,
        get_customer_ngroute_neighborhood_size(data, options),
        options.ngroute_neighborhood_charging_size,
    )
end

"""
    check_node_sequence_is_ngroute_feasible(nodes, ng_neighborhoods)

Whether labeling with `ng_neighborhoods` allows the route through `nodes`:
when the route reaches a node, the node is not in the ng-route memory. The
memory starts as the first node; on reaching node `j`, it keeps only the
nodes in the ng-neighborhood of `j`, then adds `j`. A node repeated
consecutively, as in an empty route `[d, d]`, is reached only once.
"""
function check_node_sequence_is_ngroute_feasible(
    nodes::Vector{Int},
    ng_neighborhoods::BitMatrix,
)
    memory = falses(size(ng_neighborhoods, 1))
    memory[nodes[1]] = true
    for (i, j) in zip(nodes[1:end-1], nodes[2:end])
        if i == j
            continue
        end
        if memory[j]
            return false
        end
        memory .&= view(ng_neighborhoods, :, j)
        memory[j] = true
    end
    return true
end

function update_ngroute_fset!(
    l::Label,
    next_node::Int,
    neighborhoods::BitMatrix,
)
    l.ng_fset .&= neighborhoods[:, next_node]
    l.ng_fset[next_node] = true
    return
end

function update_ngroute_bset!(
    l::Label,
    next_node::Int,
)
    if l.ng_residue[next_node]
        l.ng_bset[next_node] = true
    end
    return
end

function update_ngroute_residue!(
    l::Label,
    next_node::Int,
    neighborhoods::BitMatrix,
)
    l.ng_residue .&= neighborhoods[:, next_node]
    return
end

"""
    sum_over_set_bits(vals, op, a::BitVector, b::BitVector)

Sum of `vals[i]` over the indices `i` whose bit is set in `op(a, b)`, a
bitwise operation applied chunk by chunk (e.g. `&`), in increasing order of
`i` and without allocating. `op` must map two zero bits to zero.
"""
@inline function sum_over_set_bits(
    vals::Vector{Float64},
    op::F,
    a::BitVector,
    b::BitVector,
) where {F}
    total = 0.0
    a_chunks = a.chunks
    b_chunks = b.chunks
    @inbounds for k in eachindex(a_chunks)
        w = op(a_chunks[k], b_chunks[k])
        while w != 0
            total += vals[64 * (k - 1) + trailing_zeros(w) + 1]
            w &= w - 1
        end
    end
    return total
end

function update_SR3_cost!(
    l::Label, # BPathLabel or SubpathLabel
    next_node::Int,
    λvals::Vector{Float64},
    λcust::BitMatrix,
)
    # λvals over the cuts with an odd count so far that contain next_node
    total = 0.0
    @inbounds for c in eachindex(λvals)
        if (
            l.cut_flabels[c]
            && λcust[c, next_node]
        )
            total += λvals[c]
        end
    end
    l.cost -= total
    return
end

function update_SR3_cut_flabels!(
    l::Label,
    next_node::Int,
    λcust::BitMatrix,
)
    @inbounds for c in eachindex(l.cut_flabels)
        if λcust[c, next_node]
            l.cut_flabels[c] = !l.cut_flabels[c]
        end
    end
    return
end

"""
    CutFamily

Subset-row cut duals as seen by pricing: `NoCuts()` when no cuts are active,
`SR3Cuts(vals, cust)` for subset-row inequalities on customer triples, where
`vals[c]` is the dual of cut `c` and `cust[c, i]` marks node `i` in cut `c`.
Labeling functions dispatch on it, so each labeling loop is compiled for the
cut family in use.
"""
abstract type CutFamily end
struct NoCuts <: CutFamily end
struct SR3Cuts <: CutFamily
    vals::Vector{Float64}
    cust::BitMatrix
end

count_cuts(::NoCuts) = 0
count_cuts(cuts::SR3Cuts) = length(cuts.vals)

function prepare_cuts(
    λ::Dict{NTuple{3, Int}, Float64},
    n_nodes::Int,
)
    if isempty(λ)
        return NoCuts()
    end
    vals = collect(values(λ))
    cust = falses(length(λ), n_nodes)
    for (i, S) in enumerate(keys(λ))
        cust[i, collect(S)] .= true
    end
    return SR3Cuts(vals, cust)
end

"""
    update_cut_labels!(l::Label, next_node, cuts)

Update the cut state and reduced cost of label `l` when it is extended to
`next_node`.
"""
update_cut_labels!(l::Label, next_node::Int, ::NoCuts) = nothing

function update_cut_labels!(
    l::Label,
    next_node::Int,
    cuts::SR3Cuts,
)
    ## IMPORTANT: update cost before flabels
    ## since flabels affect cost
    update_SR3_cost!(l, next_node, cuts.vals, cuts.cust)
    update_SR3_cut_flabels!(l, next_node, cuts.cust)
    return
end

"""
    compute_concat_cut_cost(l1::Label, l2::Label, cuts)

Change in reduced cost from the cut duals when two partial paths with
disjoint visits, with cut states `l1` and `l2`, are joined: each SR3 cut
with an odd count of visits in both halves gets one more multiple of its
dual than the halves paid. It is added to `l1.cost + l2.cost`, and is never
negative (SR3 duals are nonpositive).
"""
compute_concat_cut_cost(::Label, ::Label, ::NoCuts) = 0.0

compute_concat_cut_cost(l1::Label, l2::Label, cuts::SR3Cuts) = -sum_over_set_bits(
    cuts.vals, &, l1.cut_flabels, l2.cut_flabels,
)

"""
    check_cost_dominates(l1::Label, l2::Label, cuts)

Reduced-cost part of the dominance test: whether `l1`'s reduced cost, plus the
largest cut duals it may still have to pay that `l2` does not, is at most
`l2`'s.
"""
check_cost_dominates(l1::Label, l2::Label, ::NoCuts) = l1.cost ≤ l2.cost

function check_cost_dominates(
    l1::Label,
    l2::Label,
    cuts::SR3Cuts,
)
    # cuts.vals over the cuts where l1 has an odd count and l2 an even one
    return l1.cost - l2.cost ≤ sum_over_set_bits(
        cuts.vals,
        (x::UInt64, y::UInt64) -> x & ~y,
        l1.cut_flabels,
        l2.cut_flabels,
    )
end

"""
    push_copy(v, x)

A copy of `v` with `x` appended, allocated once at its final length (unlike
`push!(copy(v), x)`, which reallocates to grow the copy).
"""
function push_copy(v::Vector{T}, x::Any) where {T}
    w = Vector{T}(undef, length(v) + 1)
    copyto!(w, v)
    w[end] = x
    return w
end

"""
    append_copy(v, w, start)

A copy of `v` followed by `w[start:end]`, allocated once at its final length.
"""
function append_copy(v::Vector{T}, w::Vector, start::Int) where {T}
    n = length(v)
    m = length(w) - start + 1
    u = Vector{T}(undef, n + m)
    copyto!(u, 1, v, 1, n)
    copyto!(u, n + 1, w, start, m)
    return u
end

function check_bitvector_dominates(
    v1::BitVector,
    v2::BitVector,
) 
    """
    Returns true if v2[i] is true (i.e. = 1) whenever v1[i] is true,
    and false otherwise.
    """
    for i in eachindex(v1)
        if (
            v1[i]
            && !v2[i]
        )
            return false
        end
    end
    return true
end

"""
    check_bitvectors_intersect(a::BitVector, b::BitVector)

Whether `a` and `b` have a set bit in common, tested chunk by chunk without
allocating.
"""
@inline function check_bitvectors_intersect(a::BitVector, b::BitVector)
    a_chunks = a.chunks
    b_chunks = b.chunks
    @inbounds for k in eachindex(a_chunks)
        if a_chunks[k] & b_chunks[k] != 0
            return true
        end
    end
    return false
end

"""
    check_bitvectors_intersect_except(a::BitVector, b::BitVector, i::Int)

Whether `a` and `b` have a set bit in common other than bit `i`, tested
chunk by chunk without allocating.
"""
@inline function check_bitvectors_intersect_except(a::BitVector, b::BitVector, i::Int)
    a_chunks = a.chunks
    b_chunks = b.chunks
    # chunk holding bit i, and the mask clearing it
    k_i = (i - 1) ÷ 64 + 1
    mask_i = ~(UInt64(1) << ((i - 1) % 64))
    @inbounds for k in eachindex(a_chunks)
        common = a_chunks[k] & b_chunks[k]
        if k == k_i
            common &= mask_i
        end
        if common != 0
            return true
        end
    end
    return false
end

"""
    add_label_to_collection!(collection, label, dominates)

Add `label` to `collection`, the nondominated labels at one node sorted by
`get_label_priority_key` (so by reduced cost first), unless a label in it
dominates `label`; remove the labels that `label` dominates, marking them `dominated`.
Return whether `label` was added. `dominates(l1, l2)` is the dominance test of
the labeling algorithm.

Labels cheaper than `label` are only tested for dominating it; the others,
including those of equal cost, are only tested for being dominated by it.
"""
function add_label_to_collection!(
    collection::Vector{L},
    label::L,
    dominates::F,
) where {L <: Label, F}
    n_kept = 0  # labels kept so far, moved to the front of collection
    for label2 in collection
        if label.cost > label2.cost
            # label2 is cheaper: it may dominate label, not the reverse
            if dominates(label2, label)
                return false
            end
            keep = true
        else
            # label2 costs at least as much: label may dominate it
            keep = !dominates(label, label2)
            if !keep
                label2.dominated = true
            end
        end
        if keep
            n_kept += 1
            collection[n_kept] = label2
        end
    end
    resize!(collection, n_kept)
    insert!(
        collection,
        searchsortedfirst(collection, label; by = get_label_priority_key),
        label,
    )
    return true
end

"""
    initialize_unexplored_states(exploration_method, K, L)

The queue of labels of type `L` still to be extended. `BestFirst()` pops the
label with the smallest key `get_label_priority_key(label)`, of type `K`;
`BreadthFirst()` pops labels in the order they were pushed.
"""
function initialize_unexplored_states(
    ::BestFirst,
    ::Type{K},
    ::Type{L},
) where {K <: Tuple, L <: Label}
    return BinaryHeap{Tuple{K, L}}(Base.By(first))
end

function initialize_unexplored_states(
    ::BreadthFirst,
    ::Type{K},
    ::Type{L},
) where {K <: Tuple, L <: Label}
    return L[]
end

pop_unexplored_label!(unexplored_states::BinaryHeap) = last(pop!(unexplored_states))
pop_unexplored_label!(unexplored_states::Vector{<:Label}) = popfirst!(unexplored_states)

function push_unexplored_label!(unexplored_states::BinaryHeap, label::Label)
    return push!(unexplored_states, (get_label_priority_key(label), label))
end

function push_unexplored_label!(
    unexplored_states::Vector{L},
    label::L,
) where {L <: Label}
    return push!(unexplored_states, label)
end

"""
    LabelExtension

The algorithm-specific part of a labeling algorithm run by `run_label_setting!`.
A concrete subtype holds what extending a label needs (data, graph, costs,
settings, cuts) and has methods for:

- `get_label_successors(ext, node, label)`: what `label`, at `node`, can be
  extended with;
- `get_successor_node(ext, successor)`: the node an extension ends at (by default
  the successor itself, a node);
- `extend_label(ext, label, node, successor)`: `(feasible, new_label)`;
- `check_label_dominates(ext, l1, l2)`: whether `l1` dominates `l2`;
- `check_keep_extending(ext, node, label)`: whether a new label at `node` is
  extended further;
- `get_current_node_of_label(ext, label)`: the node `label` is at (by default its last
  node, as for a forward label).
"""
abstract type LabelExtension end

get_successor_node(::LabelExtension, next_node::Int) = next_node
get_current_node_of_label(::LabelExtension, label::Label) = label.nodes[end]

"""
    run_label_setting!(labels, unexplored_states, ext; start_time, time_limit)

Extend the labels in `unexplored_states` until none are left, keeping in
`labels[node]` the nondominated labels at each node, sorted by
`get_label_priority_key` (so by reduced cost first). Labels dominated after
they were queued are skipped. Return `true` if the time limit, counted from
`start_time`, was reached.
"""
function run_label_setting!(
    labels::Dict{Int, Vector{L}},
    unexplored_states::Union{BinaryHeap, Vector{L}},
    ext::LabelExtension,
    ;
    start_time::Float64 = time(),
    time_limit::Float64 = Inf,
) where {L <: Label}
    dominates = (l1::L, l2::L) -> check_label_dominates(ext, l1, l2)
    while !isempty(unexplored_states)
        if time() - start_time > time_limit
            return true
        end

        # Retrieve most promising unexplored label
        current_label = pop_unexplored_label!(unexplored_states)
        if current_label.dominated
            continue
        end

        current_node = get_current_node_of_label(ext, current_label)
        for successor in get_label_successors(ext, current_node, current_label)
            (feasible, new_label) = extend_label(
                ext,
                current_label,
                current_node, successor,
            )
            if !feasible
                continue
            end

            next_node = get_successor_node(ext, successor)
            added = add_label_to_collection!(labels[next_node], new_label, dominates)
            if (
                added
                && check_keep_extending(ext, next_node, new_label)
            )
                push_unexplored_label!(unexplored_states, new_label)
            end
        end
    end
    return false
end
