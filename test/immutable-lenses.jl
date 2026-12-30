# Updating immutable polynomials through Accessors/Setfield macros (goes through Base.setindex)
using Accessors, Setfield

@testset "Accessors and Setfield with ImmutablePolynomial" begin
    # note: Base.setindex on an ImmutableDensePolynomial indexes the coefficient tuple directly (1-based)
    p = ImmutablePolynomial([1, 2, 3])
    @test_throws ArgumentError p[1] = 4

    q = p
    @reset q[1] = 4
    @test q == ImmutablePolynomial([4, 2, 3])
    @test p == ImmutablePolynomial([1, 2, 3])

    q = p
    Setfield.@set! q[1] = 5
    @test q == ImmutablePolynomial([5, 2, 3])
end
