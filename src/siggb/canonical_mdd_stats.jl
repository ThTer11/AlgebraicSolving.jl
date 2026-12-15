# Count retained canonical storage, including the interning tables and ID maps.
function canonical_mdd_bytes(canonical::CanonicalMDDState)
    return Base.summarysize((canonical.indices, canonical.workspace,
                             canonical.basis_ids, canonical.slot_of_id))
end

canonical_roots(diagram::IndexedMDD) = IndexedDiagram[diagram.root]

function canonical_mdd_nodes(canonical::CanonicalMDDState)
    seen = Set{Int}()
    total = 0
    for structure in canonical.indices
        structure === nothing && continue
        empty!(seen)
        stack = canonical_roots(structure)
        while !isempty(stack)
            node = pop!(stack)
            node.id == -1 && continue
            node.id in seen && continue
            push!(seen, node.id)
            for (_, child) in node.edges
                push!(stack, child)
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
