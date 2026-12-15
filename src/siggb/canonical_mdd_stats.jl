# Count retained canonical storage, including the interning tables and ID maps.
function canonical_mdd_bytes(canonical::CanonicalMDDState)
    return Base.summarysize((canonical.roots, canonical.hashstates, canonical.insertion_memo,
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
