# assert file to test polynomial implementation
using Test
using LinearAlgebra
using Polynomials
using SpecialFunctions

import SparseArrays: sparse, nnz
using OffsetArrays

@testset "Standard basis" begin include("StandardBasis.jl") end
@testset "ChebyshevT" begin include("ChebyshevT.jl") end
@testset "Rational functions" begin include("rational-functions.jl") end
@testset "Poly, Pade (compatibility)" begin include("Poly.jl") end
@testset "Immutable polynomials with Accessors/Setfield" begin include("immutable-lenses.jl") end

if VERSION >= v"1.9.0-"
    @testset "Aqua" begin include("aqua.jl") end
    @testset "MutableArithmetics" begin include("mutable-arithmetics.jl") end
    @testset "Extensions" begin include("test-extensions.jl") end
end
