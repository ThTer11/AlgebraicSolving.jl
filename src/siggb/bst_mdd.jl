const BST_COMPACT_EVERY = 64
const BST_COMPACT_MIN_NODES = 5_000

# One AVL tree per signature index. Better candidates are on the right.
# Each pivot stores only the Boolean MDD of its strict right subtree.
BSTMDD() = BSTMDD(nothing, new_hashstate(), 0)
BSTWorkspace() = BSTWorkspace(Dict{Tuple{Diagram, Int}, Diagram}(),
                              Dict{Tuple{Diagram, Int}, Diagram}(),
                              Dict{Tuple{Int, Int}, Diagram}())

@inline pivot_monomial(basis, slots, id) = monomial(basis.sigs[slots[id]])

function canonical_mdd_lookup(tree::BSTMDD, m, basis, slots)
    node = tree.root
    divisor_guaranteed = false
    while node !== nothing
        if node.right !== nothing && is_in_diagram(m, node.right_diagram)
            divisor_guaranteed = true
            node = node.right
        elseif divisor_guaranteed && node.left === nothing
            return node.id
        elseif divides(pivot_monomial(basis, slots, node.id), m)
            return node.id
        else
            node = node.left
        end
    end
    return 0
end

# Merge sorted exponent thresholds. A child represents an increasing ideal
# as the exponent grows. Only merge diagrams interned in the same table.
function bst_union(a::Diagram, b::Diagram, state, memo)
    a == EMPTY_DIAGRAM && return b
    b == EMPTY_DIAGRAM && return a
    a == b && return a
    key = minmax(a.id, b.id)
    cached = get(memo, key, EMPTY_DIAGRAM)
    cached != EMPTY_DIAGRAM && return cached

    edges = Edge[]
    i = j = 1
    left = right = child = EMPTY_DIAGRAM
    same_a = same_b = true
    while i <= length(a.edges) || j <= length(b.edges)
        x = i <= length(a.edges) ? Int(a.edges[i][1]) : typemax(Int)
        y = j <= length(b.edges) ? Int(b.edges[j][1]) : typemax(Int)
        # If the previous union was left and only left grows, it still
        # contains right. When both advance we must compare them again.
        left_covers = x < y && child == left
        right_covers = y < x && child == right
        if x <= y
            left = a.edges[i][2]
            i += 1
        end
        if y <= x
            right = b.edges[j][2]
            j += 1
        end
        if left_covers
            child = left
        elseif right_covers
            child = right
        else
            child = bst_union(left, right, state, memo)
        end
        same_a &= child == left
        same_b &= child == right
        push!(edges, (Exp(min(x, y)), child))
    end
    result = same_a ? a : same_b ? b : make_diagram(edges, state)
    memo[key] = result
    return result
end

# A rotation inserts a different monomial from the one travelling up the AVL.
# Never reuse cached insertions across these two monomials.
function insert_pivot!(diagram, m, state, memo)
    result = insertion_aux(diagram, m, length(m.exps) + 1, memo, state)
    empty!(memo)
    return result
end

# A subtree consists of the pivots on its left spine and their right groups.
function subtree_diagram(node, tree, basis, canonical)
    diagram = EMPTY_DIAGRAM
    workspace = canonical.workspace
    while node !== nothing
        diagram = bst_union(diagram, node.right_diagram, tree.state, workspace.union_memo)
        m = pivot_monomial(basis, canonical.slot_of_id, node.id)
        diagram = insert_pivot!(diagram, m, tree.state, workspace.pivot_memo)
        node = node.left
    end
    return diagram
end

bst_height(::Nothing) = 0
bst_height(node::BSTNode) = node.height

function refresh_height!(node::BSTNode)
    node.height = 1 + max(bst_height(node.left), bst_height(node.right))
    return node
end

function rotate_bst_left!(node, tree, basis, canonical)
    child = node.right
    # Only the middle subtree remains on the descending pivot's right.
    node.right = child.left
    node.right_diagram = subtree_diagram(node.right, tree, basis, canonical)
    child.left = refresh_height!(node)
    return refresh_height!(child)
end

function rotate_bst_right!(node, tree, basis, canonical)
    child = node.left
    # The promoted pivot gains the old pivot and its entire right group.
    state = tree.state
    memo = canonical.workspace.union_memo
    diagram = bst_union(child.right_diagram, node.right_diagram, state, memo)
    m = pivot_monomial(basis, canonical.slot_of_id, node.id)
    child.right_diagram = insert_pivot!(diagram, m, state, canonical.workspace.pivot_memo)
    node.left = child.right
    child.right = refresh_height!(node)
    return refresh_height!(child)
end

function balance_bst!(node, tree, basis, canonical)
    balance = bst_height(node.left) - bst_height(node.right)
    if balance > 1
        if bst_height(node.left.left) < bst_height(node.left.right)
            node.left = rotate_bst_left!(node.left, tree, basis, canonical)
        end
        return rotate_bst_right!(node, tree, basis, canonical)
    elseif balance < -1
        if bst_height(node.right.right) < bst_height(node.right.left)
            node.right = rotate_bst_right!(node.right, tree, basis, canonical)
        end
        return rotate_bst_left!(node, tree, basis, canonical)
    end
    return refresh_height!(node)
end

# The flag means that this subtree already covered m before insertion.
# Every enclosing right group then covers it too, even after AVL rotations.
function insert_bst_node!(node, id, m, better, tree, basis, canonical)
    if node === nothing
        return BSTNode(id, 1, EMPTY_DIAGRAM, nothing, nothing), false
    end
    if better(id, node.id)
        node.right, covered = insert_bst_node!(node.right, id, m, better, tree, basis, canonical)
        if !covered
            previous = node.right_diagram
            node.right_diagram = insertion_aux(previous, m, length(m.exps) + 1,
                                               canonical.workspace.insertion_memo, tree.state)
            covered = node.right_diagram == previous
        end
    else
        node.left, covered = insert_bst_node!(node.left, id, m, better, tree, basis, canonical)
    end
    return balance_bst!(node, tree, basis, canonical), covered
end

# All right groups in this tree share a single interning table.
function canonical_roots(tree::BSTMDD)
    roots = Diagram[]
    tree.root === nothing && return roots
    stack = BSTNode[tree.root]
    while !isempty(stack)
        node = pop!(stack)
        node.right_diagram != EMPTY_DIAGRAM && push!(roots, node.right_diagram)
        node.left === nothing || push!(stack, node.left)
        node.right === nothing || push!(stack, node.right)
    end
    return roots
end

function compact_bst!(tree::BSTMDD)
    table = empty(tree.state.hashtable)
    stack = canonical_roots(tree)
    while !isempty(stack)
        diagram = pop!(stack)
        haskey(table, diagram.edges) && continue
        table[diagram.edges] = diagram
        for (_, child) in diagram.edges
            child != EMPTY_DIAGRAM && push!(stack, child)
        end
    end
    tree.state.hashtable = table
    tree.last_compact_size = length(table)
    return nothing
end

function insert_canonical_mdd!(tree::BSTMDD, basis, canonical, slot;
                               measure_construction=true)
    stats = canonical.stats
    timed = stats !== nothing && measure_construction
    started = timed ? time_ns() : UInt64(0)
    id = canonical.basis_ids[slot]
    m = monomial(basis.sigs[slot])
    better = sigratio_comparator(basis, canonical, slot)
    try
        tree.root, _ = insert_bst_node!(tree.root, id, m, better, tree, basis, canonical)
    finally
        empty!(canonical.workspace.insertion_memo)
        empty!(canonical.workspace.pivot_memo)
        empty!(canonical.workspace.union_memo)
    end

    state = tree.state
    state.numberofinsertion += 1
    if state.numberofinsertion % BST_COMPACT_EVERY == 0
        n = length(state.hashtable)
        if n > BST_COMPACT_MIN_NODES && n >= 2 * tree.last_compact_size
            compact_started = stats === nothing ? UInt64(0) : time_ns()
            compact_bst!(tree)
            stats !== nothing && (stats.compaction_ns += time_ns() - compact_started)
        end
    end
    timed && (stats.construction_ns += time_ns() - started)
    return nothing
end
