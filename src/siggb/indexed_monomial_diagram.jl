Base.hash(diagram::IndexedDiagram, h::UInt) = hash(diagram.id, h)

const CANONICAL_COMPACT_EVERY = 64
const CANONICAL_COMPACT_MIN_NODES = 1_000

IndexedMDD() = IndexedMDD(EMPTY_INDEXED_DIAGRAM, new_indexed_hashstate())

function new_indexed_hashstate()
    return IndexedHashState(
        Dict{Tuple{Vector{IndexedEdge}, Int}, IndexedDiagram}(),
        0, 0, 0,
    )
end

# Keep only nodes reachable from the current root of this state.
function compact_indexed_hashstate!(root::IndexedDiagram, state::IndexedHashState)
    hashtable = empty(state.hashtable)
    stack = IndexedDiagram[]
    if root !== EMPTY_INDEXED_DIAGRAM
        push!(stack, root)
    end

    while !isempty(stack)
        node = pop!(stack)
        key = (node.edges, node.winner_id)
        haskey(hashtable, key) && continue
        hashtable[key] = node

        for (_, child) in node.edges
            child !== EMPTY_INDEXED_DIAGRAM && push!(stack, child)
        end
    end

    state.hashtable = hashtable
    state.last_compact_size = length(hashtable)
    return nothing
end


function make_indexed_diagram(children::Vector{IndexedEdge},
                              state::IndexedHashState,
                              winner_id::Int=0)
    n = 0
    previous = EMPTY_INDEXED_DIAGRAM
    for edge in children
        if edge[2] !== previous
            n += 1
            children[n] = edge
            previous = edge[2]
        end
    end
    resize!(children, n)

    key = (children, winner_id)
    existing = get(state.hashtable, key, EMPTY_INDEXED_DIAGRAM)
    existing !== EMPTY_INDEXED_DIAGRAM && return existing

    diagram = IndexedDiagram(state.counter, children, winner_id)
    state.hashtable[key] = diagram
    state.counter += 1
    return diagram
end


# Build an indexed diagram representing the monomial m, with the given leaf.
function linear_indexed_diagram(m::Monomial, i::Int, state::IndexedHashState, terminal::IndexedDiagram)
    i == 1 && return terminal
    child = linear_indexed_diagram(m, i - 1, state, terminal)
    return make_indexed_diagram(IndexedEdge[(m.exps[i-1], child)], state)
end


function insertion_best_aux(diagram::IndexedDiagram, m::Monomial, i::Int, state::IndexedHashState,
                            terminal::IndexedDiagram, better, memo::Dict{Int, IndexedDiagram})
    if diagram === EMPTY_INDEXED_DIAGRAM
        return linear_indexed_diagram(m, i, state, terminal)
    end
    if i == 1
        return better(terminal.winner_id, diagram.winner_id) ? terminal : diagram
    end

    cached = get(memo, diagram.id, EMPTY_INDEXED_DIAGRAM)
    cached !== EMPTY_INDEXED_DIAGRAM && return cached

    i -= 1
    exponent = m.exps[i]
    children = IndexedEdge[]
    sizehint!(children, length(diagram.edges) + 1)
    has_threshold = false
    previous = EMPTY_INDEXED_DIAGRAM
    skip = false

    for edge in diagram.edges
        label, old_child = edge
        if label < exponent
            push!(children, edge)
            previous = old_child
            continue
        end

        if label == exponent
            has_threshold = true
        elseif !has_threshold
            child = insertion_best_aux(previous, m, i, state, terminal, better, memo)
            push!(children, (exponent, child))
            has_threshold = true
            skip = child.id == previous.id
        end

        if skip
            push!(children, edge)
        else
            child = insertion_best_aux(old_child, m, i, state, terminal, better, memo)
            push!(children, (label, child))
            skip = child.id == old_child.id
        end
    end

    if !has_threshold
        child = insertion_best_aux(previous, m, i, state, terminal, better, memo)
        push!(children, (exponent, child))
    end

    result = make_indexed_diagram(children, state)
    memo[diagram.id] = result
    return result
end


# Each state has one current root.
function insertion_best(diagram::IndexedDiagram, m::Monomial, state::IndexedHashState,
                        winner_id::Int, better, stats::Union{Nothing, CanonicalMDDStats}=nothing;
                        memo::Dict{Int, IndexedDiagram}=Dict{Int, IndexedDiagram}(),
                        measure_construction::Bool=true)
    time_construction = stats !== nothing && measure_construction
    started = time_construction ? time_ns() : UInt64(0)
    terminal = make_indexed_diagram(IndexedEdge[], state, winner_id)
    root = try
        insertion_best_aux(diagram, m, length(m.exps) + 1, state, terminal, better, memo)
    finally
        empty!(memo)
    end

    state.insertions += 1
    if state.insertions % CANONICAL_COMPACT_EVERY == 0
        n = length(state.hashtable)
        if n > CANONICAL_COMPACT_MIN_NODES && n >= 2 * state.last_compact_size
            compact_started = stats === nothing ? UInt64(0) : time_ns()
            compact_indexed_hashstate!(root, state)
            stats !== nothing && (stats.compaction_ns += time_ns() - compact_started)
        end
    end
    time_construction && (stats.construction_ns += time_ns() - started)
    return root
end


# Follow the same path as in a standard MDD, but return the ID of the leaf.
function is_in_indexed_mdd(m::Monomial{N}, diagram::IndexedDiagram) where N
    sub_diagram = diagram

    @inbounds for j in N:-1:1
        exp = m.exps[j]
        i = find_nearest_index(sub_diagram.edges, exp)
        if i == -1
            return 0
        else
            sub_diagram = sub_diagram.edges[i][2]
        end
    end
    return sub_diagram.winner_id
end
