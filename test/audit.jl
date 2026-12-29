# One test for each defect found by the API audit of 29 December 2026.
@testset "API audit" begin

C3 = [0 1 0; 0 0 1; 1 0 0]

@testset "unknown keywords are refused" begin
    @test_throws MethodError marginals(C3; λ = 1, nsample = 5)
    @test_throws MethodError marginals(C3; λ = 1, method = :sis, nsample = 5)
    @test_throws MethodError calibrate_lambda(C3; tols = 1)
    @test_throws MethodError unmatched_probability(ExchangePool(C3); λ = 1, nsample = 5)
    ev = ContactEvents([1, 2], [2, 1], [0.0, 1.0])
    @test_throws MethodError window_sensitivity(ev, [(0, 2)]; λ = 1, semantics = :standing, nsample = 5)
    L = LayeredNetwork([[0 1; 1 0], [0 1; 1 0]], Dict((1, 2) => [1 0; 0 0], (2, 1) => [1 0; 0 0]))
    @test_throws MethodError coupling(L; λ = 1, nruns = 4)
    c = coupling(L; λ = 1, marginal_method = :sis, marginal_options = (; nruns = 4, nsamples = 50), seed = 1)
    @test c.marginals.partition.nsamples == 200
end

@testset "integers do not wrap around" begin
    A = [0 2^32; 2^32 0]
    @test small_lambda_terms(A).c2 == big(2)^64
    @test small_lambda_terms(10^7 * C3).c3 == big(10)^21
    @test small_lambda_terms(C3).c3 isa Int
    W = [0 10^10; 10^10 0]                         # Z = 1 + 10⁴⁰
    for X in (W, sparse(W))
        @test logpartition(X; λ = 10^10).logZ ≈ 40log(10)
        @test logpartition(X; λ = 10^10, method = :exact).logZ ≈ 40log(10)
        @test marginals(X; λ = 10^10).P[1, 1] ≈ 1e-40
        @test marginals(X; λ = 10^10, method = :bethe).logZ ≈ 40log(10)
    end
    @test matching_partition(W; λ = 10^10).logZ ≈ 20log(10)
    @test lambda_grid(fill(typemax(Int), 3, 3) .* C3; n = 2)[1] ≈ 0.01 / typemax(Int)
end

@testset "small exact marginals: relative accuracy at large λ" begin
    for n in (5, 7), λ in (10, 10^4, 10^9), s in 1:15
        A = Int.(rand_digraph(Xoshiro(s), n) .> 0)
        q = marginals(A; λ = big(λ), method = :exact)        # exact arithmetic
        m = marginals(A; λ = Float64(λ), method = :exact)
        @test all(isapprox.(m.P, q.P; rtol = 1e-8))
        for method in (:exact, :auto)
            @test logpartition(A; λ = Float64(λ), method).logZ ≈ q.logZ atol = 1e-11
        end
        @test vertex_deletion(m) ≈ vertex_deletion(q) rtol = 1e-8
        @test all(isfinite, vertex_deletion(m)) && all(isfinite, edge_deletion(m))
        # Removing an edge, computed directly.
        for j in 1:n, i in 1:n
            iszero(A[i, j]) && continue
            B = copy(A); B[i, j] = 0
            d = logpartition(A; λ = big(λ), method = :exact).logZ - logpartition(B; λ = big(λ), method = :exact).logZ
            @test edge_deletion(m)[i, j] ≈ d atol = 1e-8
        end
    end
end

@testset "self-loops: occupancy and entropy" begin
    # A 2-cycle against a 4-cycle whose other vertices have heavy loops.
    A = zeros(5, 5)
    A[1, 2] = A[2, 1] = 1
    A[1, 3] = A[3, 4] = A[4, 5] = A[5, 1] = 100
    foreach(i -> A[i, i] = 10, 3:5)
    offloop(λ) = (m = marginals(A; λ, selfloops = true); 5 - tr(m.P))
    @test offloop(1e6) < offloop(1.0)                      # what calibration used to follow
    occ = [occupancy(marginals(A; λ, selfloops = true)) for λ in exp10.(-3:0.5:6)]
    @test issorted(occ)
    for λ in (0.02, 1.0)
        f(x) = logpartition(A; λ = λ * exp(x), selfloops = true).logZ
        @test occupancy(marginals(A; λ, selfloops = true)) ≈ (f(1e-5) - f(-1e-5)) / 2e-5 atol = 1e-6
    end
    @test calibrate_lambda(A; occupancy_fraction = 0.6, selfloops = true).occupancy_fraction ≈ 0.6 atol = 1e-3
    @test configuration_entropy(marginals([1;;]; λ = 1, selfloops = true)) ≈ log(2)   # idle or on its loop
    # Against enumeration: fixed points split into idle (1) and loop (λA_ii).
    B = [0.5 1 2; 1 0 1; 3 1 2.0]
    λ = 0.7
    w = Float64[]
    for σ in all_perms(3), loops in Iterators.product(((false, true) for _ in 1:3)...)
        any(i -> loops[i] && σ[i] != i, 1:3) && continue
        push!(w, prod(σ[i] == i && !loops[i] ? 1.0 : λ * B[i, σ[i]] for i in 1:3))
    end
    q = filter(>(0), w) ./ sum(w)
    @test configuration_entropy(marginals(B; λ, selfloops = true)) ≈ -sum(q .* log.(q))
end

@testset "regime" begin
    @test regime(C3; λ = 10) == (:dominant, 10.0)
    for λ in (0.5, 0.9)
        @test marginals(C3; λ, method = :sis, seed = 1).regime === regime(C3; λ)[1]
    end
end

@testset "events: provenance and layers" begin
    ev = ContactEvents([1, 2], [2, 1], [0.0, 1.0]; layer = [1, 3], provenance = (source = "test",))
    row = only(window_sensitivity(ev, [(0, 5)]; λ = 1, semantics = :standing, layer = :all))
    @test row.provenance == (source = "test",)
    for layer in (2, :typo)
        @test_throws "not a layer of the events; they have layers 1, 3" snapshot(ev, (0, 5); semantics = :standing, layer)
    end
end

@testset "no unchecked constructors" begin
    @test_throws MethodError ExchangePool([0 -1; 1 0], 1:2, (;))
    @test_throws MethodError ContactEvents([1], [1], [0.0], [0.0], nothing, [1], 1, (;))
    @test length(methods(LayeredNetwork)) == 2             # layers, and layers with cross
end

@testset "a fitted null is checked against A" begin
    A = [0 1 1 0 0; 1 0 0 1 0; 0 0 0 1 0; 0 0 1 0 1; 1 0 0 0 0]
    nl = reciprocal_null(A; nsamples = 3, seed = 1)
    @test_throws "must be 0/1" null_comparison(sum, 3A; null = nl)
    @test_throws "no effect" null_comparison(sum, A; null = nl, nsamples = 9)
    @test_throws "no effect" null_comparison(sum, A; null = nl, seed = 9)
    # The same degrees with another number of reciprocated pairs: 1↔2, 3↔4 against a 4-cycle.
    R, D = zeros(Int, 4, 4), zeros(Int, 4, 4)
    R[1, 2] = R[2, 1] = R[3, 4] = R[4, 3] = 1
    D[1, 2] = D[2, 3] = D[3, 4] = D[4, 1] = 1
    @test_throws "reciprocated pairs" null_comparison(sum, D; null = reciprocal_null(R; nsamples = 2, seed = 1))
end

@testset "exchange" begin
    K = ones(Int, 12, 12) - I
    @test_throws "maxncycles = 1000" capped_ensemble(K; λ = 1, maxcycle = 12, maxncycles = 1000)
    @test unmatched_probability(C3; λ = 1) == unmatched_probability(ExchangePool(C3); λ = 1)
    r = capped_ensemble(C3; λ = 1, maxcycle = 3)
    @test unmatched_probability(r) == r.unmatched
end

end
