# Count retained canonical storage, including the interning tables and ID maps.
function canonical_mdd_bytes(canonical::CanonicalMDDState)
    return Base.summarysize((canonical.roots, canonical.hashstates,
                             canonical.basis_ids, canonical.slot_of_id))
end


function canonical_mdd_nodes(canonical::CanonicalMDDState)
    seen = Set{Int}()
    stack = IndexedDiagram[]
    total = 0
    for root in canonical.roots
        root === EMPTY_INDEXED_DIAGRAM && continue
        empty!(seen)
        push!(stack, root)
        while !isempty(stack)
            node = pop!(stack)
            node.id in seen && continue
            push!(seen, node.id)
            for (_, child) in node.edges
                child === EMPTY_INDEXED_DIAGRAM || push!(stack, child)
            end
        end
        total += length(seen)
    end
    return total
end


function insert_canonical_mdd!(canonical::CanonicalMDDState, index::Int,
                               m::Monomial, winner_id::Int, better)
    state = canonical.hashstates[index]
    root = insertion_best(canonical.roots[index], m, state, winner_id, better, canonical.stats)
    canonical.roots[index] = root
    return root
end

function canonical_mdd_lookup(canonical::CanonicalMDDState, index::Int, m::Monomial)
    1 <= index <= length(canonical.roots) || return 0
    id = is_in_indexed_mdd(m, canonical.roots[index])
    return iszero(id) ? 0 : canonical.slot_of_id[id]
end

function query_canonical_mdd(basis::Basis, canonical::CanonicalMDDState, index::Int, m::Monomial)
    # Charge a deferred rebuild to construction, never to the query timer.
    if 1 <= index <= length(canonical.hashstates) && canonical.hashstates[index] === nothing
        rebuild_canonical_mdd!(basis, canonical, index)
    end
    stats = canonical.stats
    stats === nothing && return canonical_mdd_lookup(canonical, index, m)
    started = time_ns()
    slot = canonical_mdd_lookup(canonical, index, m)
    stats.query_ns += time_ns() - started
    stats.queries += 1
    return slot
end

function log_canonical_mdd_summary(canonical::CanonicalMDDState)
    stats = canonical.stats
    stats === nothing && return nothing
    @info begin
        retained = canonical_mdd_bytes(canonical)
        io = IOBuffer()
        println(io, "Canonical rewriter MDD")
        @printf(io, "  Construction (s): %.2f\n", stats.construction_ns / 1e9)
        @printf(io, "  Compaction (s): %.2f\n", stats.compaction_ns / 1e9)
        println(io, "  Nodes: ", canonical_mdd_nodes(canonical))
        println(io, "  Queries: ", stats.queries)
        @printf(io, "  Queries (s): %.2f\n", stats.query_ns / 1e9)
        @printf(io, "  Retained memory (Mo): %.2f\n", retained / 1_000_000)
        String(take!(io))
    end
    return nothing
end
