module CanonicalRewriterTests

using AlgebraicSolving, Random, Test
const AS = AlgebraicSolving

mon(x, y) = AS.monomial(AS.SVector{2, AS.Exp}(x, y))
function fixture(mode)
    return AS.new_basis(512, 16, 0, Val(2); use_canonical_mdd=mode,
                        collect_canonical_stats=true)
end

function add!(b, index, m, ratio)
    slot = b.basis_load += 1
    b.sigs[slot] = (index, m)
    b.sigmasks[slot] = (index, 0)
    b.sigratios[slot] = ratio
    b.is_red[slot] = false
    b.lm_masks[slot] = 0
    b.monomials[slot] = AS.MonIdx[]
    b.coefficients[slot] = AS.Coeff[]
    b.mod_rep_known[slot] = Bool[]
    b.mod_reps[slot] = AS.Polynomial[]
    AS.register_canonical_candidate!(b, b.canonical_mdd, slot)
end

function check_tree(node, basis)
    node === nothing && return Int[]
    left = check_tree(node.left, basis)
    right = check_tree(node.right, basis)
    a, b = AS.bst_height(node.left), AS.bst_height(node.right)
    @test abs(a - b) <= 1
    @test node.height == 1 + max(a, b)
    c = basis.canonical_mdd
    better = AS.sigratio_comparator(basis, c, c.slot_of_id[node.id])
    @test all(id -> better(node.id, id), left)
    @test all(id -> !better(node.id, id), right)
    for x in 0:4, y in 0:4
        m = mon(x, y)
        expected = any(id -> AS.divch(AS.monomial(basis.sigs[c.slot_of_id[id]]), m), right)
        @test AS.is_in_diagram(m, node.right_diagram) == expected
    end
    return [left; node.id; right]
end

@testset "BST union and absorption" begin
    state = AS.new_hashstate()
    memo = AS.BSTWorkspace().union_memo
    diagram(ms...) = AS.create_diagram(collect(ms), state)

    # Each side takes the lead in turn as the y exponent grows.
    a = diagram(mon(3,0), mon(1,2), mon(0,4))
    b = diagram(mon(4,0), mon(2,1), mon(0,3))
    merged = AS.bst_union(a, b, state, memo)
    @test merged == diagram(mon(3,0), mon(2,1), mon(1,2), mon(0,3))
    @test AS.bst_union(b, a, state, memo) == merged
    @test AS.bst_union(a, merged, state, memo) == merged
    @test AS.bst_union(merged, b, state, memo) == merged

    # Both operands advance at y=2: the old inclusion no longer holds.
    c = diagram(mon(2,0), mon(1,2))
    d = diagram(mon(3,0), mon(0,2))
    @test AS.bst_union(c, d, state, memo) == diagram(mon(2,0), mon(0,2))
end

@testset "BST pruning keeps the new pivot and balances the tree" begin
    b = fixture(:bst)
    c = b.canonical_mdd
    # The rightmost group already contains x. The root also covers y².
    for rank in (4, 2, 6, 1, 3, 5, 7)
        m = rank == 7 ? mon(1,0) : mon(0,2)
        add!(b, 1, m, mon(8-rank, 0))
    end
    tree = c.indices[1]
    previous = tree.root.right_diagram
    add!(b, 1, mon(1,1), mon(0,0))
    @test tree.root.right_diagram == previous
    @test AS.query_canonical_mdd(b, c, 1, mon(1,1)) == 8
    # Trigger rotations even though each new multiple is already covered.
    for slot in 9:17
        add!(b, 1, mon(1,1), mon(0,0))
        @test AS.query_canonical_mdd(b, c, 1, mon(1,1)) == slot
    end
    @test length(check_tree(tree.root, b)) == 17
    @test AS.query_canonical_mdd(b, c, 1, mon(1,0)) == 7
end

@testset "Canonical BST rotations and right groups" begin
    for order in ((1,2,3), (3,2,1), (1,3,2), (3,1,2))
        b = fixture(:bst)
        for k in order
            add!(b, 1, mon(k, 4-k), mon(k, 0))
        end
        tree = b.canonical_mdd.indices[1]
        @test b.sigratios[tree.root.id] == mon(2, 0)
        check_tree(tree.root, b)
    end
    b = fixture(:bst)
    rng = MersenneTwister(42)
    for j in 1:180
        add!(b, mod1(j, 2), mon(rand(rng, 0:4), rand(rng, 0:4)), mon(rand(rng, 0:20), 0))
    end
    c = b.canonical_mdd
    @test isempty(c.workspace.insertion_memo)
    @test isempty(c.workspace.pivot_memo)
    @test isempty(c.workspace.union_memo)
    count = AS.canonical_mdd_nodes(c)
    for tree in c.indices
        AS.compact_bst!(tree)
        @test length(check_tree(tree.root, b)) == 90
    end
    @test sum(t -> length(t.state.hashtable), c.indices) == count
    @test AS.canonical_mdd_nodes(c) == count
end

@testset "Canonical rewriter: $mode" for mode in (:indexed, :bst)
    b = fixture(mode)
    c = b.canonical_mdd
    query(i, m) = AS.query_canonical_mdd(b, c, i, m)
    add!(b, 1, mon(1,1), mon(1,0))
    @test query(1, mon(1,1)) == 1
    @test query(1, mon(0,0)) == 0
    add!(b, 1, mon(0,2), mon(2,0))
    @test query(1, mon(1,2)) == 1
    add!(b, 1, mon(1,2), mon(1,0))
    add!(b, 2, mon(1,2), mon(0,0))
    @test query(1, mon(1,2)) == 3
    @test query(2, mon(1,2)) == 4
    b.is_red[3] = true
    AS.garbage_collect!(b, AS.init_pairset(Val(2)), AS.NoTracer(), [3])
    @test c.slot_of_id[3] == 0 && c.slot_of_id[4] == 3
    add!(b, 1, mon(4,4), mon(0,0))
    @test c.indices[1] === nothing
    @test query(1, mon(1,2)) == 1
    @test query(1, mon(4,4)) == 4
    @test query(2, mon(1,2)) == 3
    @test c.stats.queries == 8

    rng = MersenneTwister(17)
    for j in 1:200
        add!(b, rand(rng, 1:3), mon(rand(rng, 0:6), rand(rng, 0:6)), mon(rand(rng,-3:3), 0))
        if j % 19 == 0
            slot = rand(rng, 1:b.basis_load)
            b.is_red[slot] = true
            AS.invalidate_canonical_mdd!(c, b.sigs[slot][1])
        end
        for i in 1:3
            m = mon(rand(rng, 0:8), rand(rng, 0:8))
            expected = AS.find_canonical_rewriter_rat_scan(b, (AS.SigIndex(i), m), zero(AS.DivMask))
            @test query(i, m) == expected
        end
    end
end

@testset "Canonical rewriter options" begin
    R, (x, y) = polynomial_ring(GF(7), ["x","y"], internal_ordering=:degrevlex)
    f = [x^2-y, x*y-1]
    h = homogenize(f)
    scan = sig_groebner_basis(f)
    dpot = sig_groebner_basis(h; mod_ord=:DPOT)
    for mode in (true, :indexed, :bst)
        @test sig_groebner_basis(f; use_canonical_mdd=mode) == scan
        @test sig_groebner_basis(h; use_canonical_mdd=mode, mod_ord=:DPOT) == dpot
    end
    @test_throws ArgumentError sig_groebner_basis(f; use_canonical_mdd=:invalid)
end
end
