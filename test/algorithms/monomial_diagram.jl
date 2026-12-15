using Nemo
using Random
using StaticArrays

@testset "Algorithms -> Monomial Diagram" begin
    @testset "Insertion keeps the leftmost threshold" begin
        AS = AlgebraicSolving
        mon(x, y) = AS.monomial(SVector{2, AS.Exp}(x, y))
        state = AS.new_hashstate()
        original = AS.create_diagram([mon(2, 1), mon(1, 2)], state)
        reduced = AS.insertion(original, mon(1, 1), state)
        @test only(reduced.edges)[1] == 1
        @test reduced == AS.insertion(AS.EMPTY_DIAGRAM, mon(1, 1), state)
        @test AS.insertion(reduced, mon(3, 4), state) == reduced
        @test !AS.is_in_diagram(mon(1, 1), original)
        @test AS.is_in_diagram(mon(1, 1), reduced)
    end

    @testset "Insertion memo uses the incoming level" begin
        AS = AlgebraicSolving
        state = AS.new_hashstate()
        m = AS.monomial(SVector{2, AS.Exp}(1, 1))
        original = AS.insertion(AS.EMPTY_DIAGRAM, AS.monomial(SVector{2, AS.Exp}(2, 1)), state)
        memo = Dict{Tuple{AS.Diagram, Int}, AS.Diagram}()
        level = length(m.exps) + 1
        result = AS.insertion_aux(original, m, level, memo, state)
        @test memo[(original, level)] == result
        @test memo[(only(original.edges)[2], level - 1)] == only(result.edges)[2]
    end

    R, (x1,x2,x3,x4,x5,x6) = polynomial_ring(GF(101), ["x1", "x2", "x3", "x4", "x5", "x6"], internal_ordering=:degrevlex)
    list_of_polynomials1 = [x1+2*x2+2*x3+2*x4+2*x5+2*x6-1, 
    x1^2+2*x2^2+2*x3^2+2*x4^2+2*x5^2+2*x6^2-x1,
    2*x1*x2+2*x2*x3+2*x3*x4+2*x4*x5+2*x5*x6-x2,
    x2^2+2*x1*x3+2*x2*x4+2*x3*x5+2*x4*x6-x3,
    2*x2*x3+2*x1*x4+2*x2*x5+2*x3*x6-x4,
    x3^2+2*x2*x4+2*x1*x5+2*x2*x6-x5]
    I = AlgebraicSolving.Ideal(list_of_polynomials1)
    G = AlgebraicSolving.groebner_basis(I)
    list_of_monomials1 = [AlgebraicSolving.convert_to_monomial(Nemo.leading_monomial(g), R, Val(6)) for g in G]
    hashstate = AlgebraicSolving.new_hashstate()
    diagram1 = AlgebraicSolving.create_diagram(list_of_monomials1, hashstate)
    @test AlgebraicSolving.size_of_diagram(diagram1) == 155 
    @test AlgebraicSolving.number_of_distinct_nodes(diagram1) == 21

    hashstate = AlgebraicSolving.new_hashstate()
    lst = AlgebraicSolving.generate_random_vectors(10, 5, 10)
    
    d1 = AlgebraicSolving.create_diagram(lst, hashstate)
    for k in 1:30
        lst2 = shuffle(lst)
        d2 = AlgebraicSolving.create_diagram(lst2, hashstate)
        @test d1 == d2
    end

    for k in 1:30
        mon = AlgebraicSolving.generate_random_vectors(10, 5, 1)[1]
        @test AlgebraicSolving.naive_is_in_ideal(mon, lst) == AlgebraicSolving.is_in_diagram(mon, d1)
    end

    leaves = AlgebraicSolving.get_leaves(d1)
    @test is_empty([leaf for leaf in leaves if !AlgebraicSolving.naive_is_in_ideal(AlgebraicSolving.monomial(AlgebraicSolving.SVector{10}(reverse(leaf))), lst)])
end
