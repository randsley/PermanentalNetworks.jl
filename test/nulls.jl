@testset "Reciprocity-preserving null" begin

# A random 0/1 digraph with extra reciprocity.
function rand_recip(rng, n; p = 0.12, q = 0.5)
    B = [i != j && rand(rng) < p for i in 1:n, j in 1:n]
    B .|= transpose(B) .& (rand(rng, n, n) .< q)
    for i in 1:n
        B[i, i] = false
    end
    return Matrix{Int}(B)
end

@testset "input checks" begin
    @test_throws "must be 0/1" reciprocal_null([0 2; 1 0])
    @test_throws "infinite fugacity" reciprocal_null([0 1 1; 1 0 0; 0 1 0])
    @test_throws "not offered" null_normalised(sum, [0 1; 1 0]; null = :erdos_renyi)
end

@testset "fit matches the targets" begin
    rng = Xoshiro(51)
    for trial in 1:5
        A = rand_recip(rng, 30)
        nl = reciprocal_null(A; nsamples = 1, seed = 1)
        eout, ein, er = PermanentalNetworks._expected(nl.x, nl.y, nl.K)
        @test eout ≈ vec(sum(A; dims = 2)) atol = 1e-6
        @test ein ≈ vec(sum(A; dims = 1)) atol = 1e-6
        @test er ≈ sum(A .* transpose(A)) / 2 atol = 1e-6
        @test nl.residual <= 1e-8
    end
    # No reciprocated pair: K = 0, so no sample has one.
    A = [0 1 0 0; 0 0 1 0; 0 0 0 1; 1 0 0 0]
    nl = reciprocal_null(A; nsamples = 200, seed = 2)
    @test nl.K == 0 && all(S -> !any(S .& transpose(S)), nl.samples)
    # Every edge reciprocated: K = Inf, every sample symmetric.
    S = Matrix{Int}(rand_recip(rng, 20) .| transpose(rand_recip(rng, 20)))
    S .= S .| transpose(S)
    nl = reciprocal_null(S; nsamples = 200, seed = 3)
    @test isinf(nl.K) && all(T -> T == transpose(T), nl.samples)
    eout, _, _ = PermanentalNetworks._expected(nl.x, nl.y, nl.K)
    @test eout ≈ vec(sum(S; dims = 2)) atol = 1e-6
end

@testset "samples reproduce degrees and reciprocity within sampling error" begin
    rng = Xoshiro(52)
    A = rand_recip(rng, 20; p = 0.2)
    ns = 4000
    nl = reciprocal_null(A; nsamples = ns, seed = 11)
    @test all(T -> !any(T[i, i] for i in 1:20), nl.samples)
    function within(stat, target)
        v = [stat(T) for T in nl.samples]
        μ = sum(v) / ns
        se = sqrt(sum(abs2, v .- μ) / (ns - 1) / ns)
        return se == 0 ? μ == target : abs(μ - target) <= 5se
    end
    kout, kin = vec(sum(A; dims = 2)), vec(sum(A; dims = 1))
    @test all(i -> within(T -> sum(T[i, :]), kout[i]), 1:20)
    @test all(i -> within(T -> sum(T[:, i]), kin[i]), 1:20)
    @test within(T -> sum(T .& transpose(T)) ÷ 2, sum(A .* transpose(A)) ÷ 2)
end

@testset "determinism" begin
    A = rand_recip(Xoshiro(53), 15)
    a = reciprocal_null(A; nsamples = 20, seed = 5)
    b = reciprocal_null(A; nsamples = 20, seed = 5)
    c = reciprocal_null(A; nsamples = 20, seed = 6)
    @test a.samples == b.samples && a.samples != c.samples && a.seed == 5
end

@testset "null_normalised" begin
    A = rand_recip(Xoshiro(54), 12)
    f(B) = logpartition(B; λ = 0.3, method = :exact).logZ
    r = null_normalised(f, A; nsamples = 200, seed = 9)
    @test r.observed ≈ f(A)
    @test r.null_mean ≈ sum(r.values) / 200
    @test r.excess ≈ r.observed - r.null_mean
    @test r.excess_stderr ≈ r.null_std / sqrt(200)
    nl = reciprocal_null(A; nsamples = 200, seed = 9)
    r2 = null_normalised(f, A; null = nl)
    @test r2.values == r.values
    @test_throws "not fitted to A" null_normalised(f, A[1:11, 1:11]; null = nl)
    @test_throws "finite real number" null_normalised(B -> "x", A; nsamples = 2, seed = 1)
end

end
