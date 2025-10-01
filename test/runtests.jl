using Test, MultivariateQuadrature
using LinearAlgebra, FastGaussQuadrature

@testset "1D Quadrature" begin
    @testset "Gauss-Legendre" begin
        f(x) = x[1]^2
        @test quad(f, gausslegendre, 5) ≈ 2/3
        @test mvquad(f, (gausslegendre,), (5,)) ≈ 2/3
    end
end

@testset "2D Quadrature" begin
    @testset "Single-rule" begin
        f(x) = x[1]^2*x[2]^2
        # Same rule in both dimensions, same order 
        @test mvquad(f, (gausslegendre, gausslegendre), (5, 5)) ≈ 4/9
        # Same rule in both dimensions, different order 
        @test mvquad(f, (gausslegendre, gausslegendre), (3, 5)) ≈ 4/9
    end
    @testset "Multi-Rule" begin
        # Gauss-Legendre + Gauss-Hermite
        f(x) = (x[1] - x[2])^2 # * exp(-x[2]^2) -> implicit in Gauss-Hermite rule
        @test mvquad(f, (gausslegendre, gausshermite), (4, 6)) ≈ 2.954089750699147
        # Gauss-Legendre + Sum 
        f(x) = (x[1]^2/3)^x[2]
        directsummation(N) = return 0:N-1, ones(N)
        @test mvquad(f, (gausslegendre, directsummation), (10, 15)) ≈ sqrt(3)*log(2+sqrt(3))
    end
end
;