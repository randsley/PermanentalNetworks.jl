@testset "regimes and uncertainty" begin
    rng = Xoshiro(42)
    radius(A) = min(maximum(sum(A; dims = 2)), maximum(sum(A; dims = 1)))

    @testset "regime()" begin
        C = [0 1 0; 0 0 1; 1 0 0]
        @test regime(C; λ = 0.5) == (:dominant, 2.0)
        @test regime(C; λ = 0) == (:dominant, Inf)
        @test first(regime(C; λ = 0.9)) === :general
        A = rand_digraph_float(rng, 15; p = 0.3)
        λ = 0.5 / radius(A)
        @test regime(A; λ)[2] ≈ 1 / (λ * radius(A))
    end

    @testset "small: exact" begin
        A = rand_digraph_float(rng, 8; p = 0.5)
        r = logpartition(A; λ = 1.0)
        @test r.method === :exact && r.regime === :exact
        @test r.loglower == r.logZ == r.logupper
        @test r.logstderr == 0 && r.nsamples == 0 && r.seed === nothing
    end

    # "Large" is emulated with maxwork = 1, so the exact value stays computable.
    @testset "large and dominant: walk" begin
        n = 14
        A = rand_digraph_float(rng, n; p = 0.4)
        λ = 0.5 / radius(A)                    # μ = 2
        exact = logpartition(A; λ, method = :exact).logZ
        r = logpartition(A; λ, maxwork = 1, seed = 1, nsamples = 10^4)
        @test r.method === :walk && r.regime === :dominant && r.mu >= 1.25
        @test r.seed == 1 && r.nsamples > 0 && r.logstderr > 0
        @test r.loglower <= exact <= r.logupper
        hits = count(1:200) do s
            e = logpartition(A; λ, maxwork = 1, seed = s, nsamples = 10^4)
            abs(e.logZ - exact) <= 4e.logstderr
        end
        @test hits >= 198                      # ≥ 99 %
        again = logpartition(A; λ, maxwork = 1, seed = 1, nsamples = 10^4)
        @test again.logZ === r.logZ            # same seed, same result
    end

    @testset "large and general: sis or bethe, inside the bracket" begin
        n = 12
        A = rand_digraph_float(rng, n; p = 0.5)
        λ = 3 / radius(A)
        @test first(regime(A; λ)) === :general
        exact = logpartition(A; λ, method = :exact).logZ
        s = logpartition(A; λ, maxwork = 1, seed = 3, nsamples = 2000)
        @test s.method === :sis && s.regime === :general
        @test s.loglower <= exact <= s.logupper
        @test s.loglower <= s.logZ <= s.logupper
        b = logpartition(A; λ, maxwork = 1, allow_random = false)
        @test b.method === :bethe && isnan(b.logstderr) && b.nsamples == 0
        @test b.loglower <= exact <= b.logupper
        for m in (:bethe, :sis, :walk)
            m === :walk && continue
            e = logpartition(A; λ, method = m, seed = 1, nsamples = 2000)
            @test e.loglower <= exact <= e.logupper
        end
        @test_throws ArgumentError logpartition(A; λ, method = :walk, seed = 1)   # not dominant
    end

    @testset "approximate marginals" begin
        A = rand_digraph_float(rng, 10; p = 0.5)
        m = marginals(A; λ = 1.0, method = :bethe, allow_random = false)
        @test !m.exact && m.method === :bethe
        @test all(abs.(sum(m.P; dims = 1) .- 1) .<= 1e-6)
        @test all(abs.(sum(m.P; dims = 2) .- 1) .<= 1e-6)
        e = marginals(A; λ = 1.0, method = :exact)
        @test maximum(abs.(m.P - e.P)) < 0.2
        @test marginals(A; λ = 1.0, maxwork = 1, allow_random = false).method === :fractional
        @test m.Pstderr === nothing && isnan(m.ess)
    end
end

@testset "λ handling" begin
    g = lambda_grid(PATH3; n = 5)
    @test length(g) == 5 && issorted(g)
    @test g[1] == 0.01 / 2 && g[end] == 100 / 2
    @test lambda_grid(PATH3; n = 3, lo = 1, hi = 100) ≈ [1, 10, 100]
    @test_throws ArgumentError lambda_grid(zeros(3, 3))
    @test_throws ArgumentError lambda_grid(PATH3; n = 1)

    c = calibrate_lambda(PATH3; occupancy_fraction = 1 / 3, tol = 1e-10)
    @test c.λ ≈ 1 / sqrt(2) rtol = 1e-8
    @test c.occupancy_fraction ≈ 1 / 3 atol = 1e-10
    # The path covers at most 2 of 3 vertices.
    @test_throws ArgumentError calibrate_lambda(PATH3; occupancy_fraction = 0.7)
    @test_throws ArgumentError calibrate_lambda([0 1; 0 0]; occupancy_fraction = 0.5)
    @test_throws ArgumentError calibrate_lambda(PATH3; occupancy_fraction = 1.5)
end

@testset "validation" begin
    @test_throws ArgumentError validate_adjacency(ones(2, 3))
    @test_throws ArgumentError validate_adjacency(zeros(0, 0))
    @test_throws ArgumentError validate_adjacency([0 -1; 1 0])
    @test_throws ArgumentError validate_adjacency([0 NaN; 1 0])
    @test_throws ArgumentError validate_adjacency([0 Inf; 1 0])
    @test_throws ArgumentError validate_adjacency([1 1; 1 0])
    @test_throws ArgumentError validate_adjacency(sparse([0 -1.0; 1 0]))
    @test_throws ArgumentError validate_adjacency([0 1im; 1 0])
    @test validate_adjacency([1 1; 1 0]; selfloops = true) == [1 1; 1 0]
    @test_throws ArgumentError logpartition(PATH3; λ = -1)
    @test_throws ArgumentError logpartition(PATH3; λ = NaN)
    @test_throws ArgumentError logpartition(PATH3; λ = 1, method = :gurvits)
    @test_throws ArgumentError marginals(PATH3; λ = 1, method = :gurvits)
    @test_throws ArgumentError partition_polynomial(float.(PATH3))
    @test_throws ArgumentError small_lambda_terms([1 0; 0 0])

    # Self-loops: Z = Σ_S λ^|S| per(A[S]) with the diagonal in A[S].
    A = [1 1; 1 0]
    @test logpartition(A; λ = 1, selfloops = true).logZ ≈ log(ref_Z(A, 1))
    @test partition_polynomial(A; selfloops = true) == [1, 1, 1]
end
