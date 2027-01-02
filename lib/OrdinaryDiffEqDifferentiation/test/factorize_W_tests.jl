using OrdinaryDiffEqDifferentiation, SciMLOperators, StaticArrays, Test
using OrdinaryDiffEqDifferentiation: factorize_W, issuccess_W

spd(n) = [i == j ? n + 1.0 : 1.0 / (i + j) for i in 1:n, j in 1:n]

# `StaticWOperator` stores an inverse for up to 7 states and an LU factorization above that
@testset "factorize_W: static, n = $n" for n in (2, 8)
    A = SMatrix{n, n}(spd(n))
    b = SVector(ntuple(float, n))
    W = @inferred factorize_W(StaticWOperator(A), 2 * A)
    @test W isa StaticWOperator
    @test issuccess_W(W)
    @test 2 * A * (W \ b) ≈ b
end

@testset "factorize_W: matrix" begin
    A = spd(3)
    b = [1.0, 2.0, 3.0]
    W = @inferred factorize_W(A, 2 * A)
    @test issuccess_W(W)
    @test 2 * A * (W \ b) ≈ b
    # A failed factorization does not throw
    @test !issuccess_W(factorize_W(A, [1.0 2.0; 2.0 4.0]))
end

@testset "factorize_W: scalar" begin
    @test @inferred(factorize_W(1.0, 2.0)) === 2.0
    @test issuccess_W(2.0)
    @test !issuccess_W(factorize_W(1.0, 0.0))
end
