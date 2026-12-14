Base.hash(diagram::IndexedDiagram, h::UInt) = hash(diagram.id, h)

function new_indexed_hashstate()
    return IndexedHashState(Dict{Tuple{Vector{IndexedEdge}, Int}, IndexedDiagram}(), Dict{Tuple{IndexedDiagram, Int}, IndexedDiagram}(), 0,)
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


function insertion_best_aux(diagram::IndexedDiagram, m::Monomial, i::Int, state::IndexedHashState, terminal::IndexedDiagram, better)
    if diagram === EMPTY_INDEXED_DIAGRAM
        return linear_indexed_diagram(m, i, state, terminal)
    end
    if i == 1
        return better(terminal.winner_id, diagram.winner_id) ? terminal : diagram
    end

    key = (diagram, i)
    cached = get(state.insertion_memo, key, EMPTY_INDEXED_DIAGRAM)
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
            child = insertion_best_aux(previous, m, i, state, terminal, better)
            push!(children, (exponent, child))
            has_threshold = true
            skip = child.id == previous.id
        end

        if skip
            push!(children, edge)
        else
            child = insertion_best_aux(old_child, m, i, state, terminal, better)
            push!(children, (label, child))
            skip = child.id == old_child.id
        end
    end

    if !has_threshold
        child = insertion_best_aux(previous, m, i, state, terminal, better)
        push!(children, (exponent, child))
    end

    result = make_indexed_diagram(children, state)
    state.insertion_memo[key] = result
    return result
end


# Insert a monomial into the indexed diagram.
function insertion_best(diagram::IndexedDiagram, m::Monomial, state::IndexedHashState, winner_id::Int, better)
    empty!(state.insertion_memo)
    terminal = make_indexed_diagram(IndexedEdge[], state, winner_id)
    return insertion_best_aux(diagram, m, length(m.exps) + 1, state, terminal, better)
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