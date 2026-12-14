@testset "fixtures" begin
    @testset "star K₁,₆" begin
        A = star(6)
        @test partition_polynomial(A) == [1, 0, 6, 0, 0, 0, 0, 0]
        @test logpartition(A; λ = 1).logZ ≈ log(7) rtol = 1e-14
        for λ in (1 // 2, 1, 2)
            R = vertex_deletion(marginals(A; λ))
            @test R[1] ≈ log(1 + 6λ^2) rtol = 1e-12
            @test all(R[2:end] .≈ log(1 + 6λ^2) - log(1 + 5λ^2))
        end
    end
    @testset "C₆ plus an isolated vertex" begin
        A = cycle_plus_isolated(6)
        @test partition_polynomial(A) == [1, 0, 6, 0, 9, 0, 4, 0]
        @test logpartition(A; λ = 1).logZ ≈ log(20) rtol = 1e-14
        @test ref_Z(A, 1) == 20
    end
    @testset "path on three vertices" begin
        @test partition_polynomial(PATH3) == [1, 0, 2, 0]
        @test logpartition(PATH3; λ = 1).logZ ≈ log(3) rtol = 1e-14
        m = marginals(PATH3; λ = 1)
        @test m.exact && m.method === :exact && m.regime === :exact
        @test m.P ≈ [2 1 0; 1 1 1; 0 1 2] / 3 atol = 1e-15
        @test occupancy(m) ≈ 4 / 3
        @test vertex_deletion(m) ≈ [log(1.5), log(3), log(1.5)]
        @test free_energy_density(m) ≈ log(3) / 3
    end
    @testset "directed acyclic graphs: log Zλ = 0" begin
        rng = Xoshiro(7)
        for n in (1, 5, 12, 40)
            A = [i < j && rand(rng) < 0.5 ? rand(rng) : 0.0 for i in 1:n, j in 1:n]
            p = randperm(rng, n)
            A = A[p, p]                       # hide the order
            for λ in (0.1, 1.0, 1e3)
                @test logpartition(A; λ).logZ == 0.0
                @test logpartition(A; λ, method = :exact).logZ == 0.0
            end
            m = marginals(A; λ = 2.0, method = :exact)
            @test m.P ≈ Matrix(I, n, n)
            @test occupancy(m) ≈ 0 atol = 1e-12
        end
    end
end
