@testset "matching partition function" begin
    rng = Xoshiro(14)
    @testset "exact = enumeration of matchings (n ≤ 14)" begin
        for n in (1, 2, 5, 9, 14), λ in (1 // 2, 1, 3)
            W = rand_graph(rng, n; p = 0.35)
            Z = ref_matching_Z(W, λ)
            r = matching_partition(W; λ, marginals = n <= 9)
            @test r.method === :exact && r.logstderr == 0
            @test r.logZ ≈ Float64(log(big(Z))) rtol = 1e-12
            Wf = float.(W)
            @test matching_partition(Wf; λ = float(λ), marginals = false).logZ ≈
                  Float64(log(big(Z))) rtol = 1e-10
            if n <= 9
                # marginals: deletion identity Z(W − u − v) λ w / Z, and rows sum to 1
                for u in 1:n, v in (u + 1):n
                    iszero(W[u, v]) && continue
                    keep = setdiff(1:n, (u, v))
                    Zuv = isempty(keep) ? 1 : ref_matching_Z(W[keep, keep], λ)
                    @test r.P[u, v] ≈ Float64(λ * W[u, v] * Zuv / Z) rtol = 1e-12
                end
                @test all(abs.(sum(r.P; dims = 2) .- 1) .<= 1e-12)
                @test r.P ≈ r.P'
            end
        end
    end

    @testset "forests: per(I + λW) = Z^mat_{λ²}(W∘W)" begin
        n = 9
        W = zeros(Int, n, n)
        for v in 2:n                       # a random tree
            u = rand(rng, 1:(v - 1)); w = rand(rng, 1:3)
            W[u, v] = W[v, u] = w
        end
        λ = 1 // 2
        @test logpartition(W; λ).logZ ≈ matching_partition(W .^ 2; λ = λ^2).logZ rtol = 1e-12
        # a triangle is not a forest: the 3-cycles differ
        T = [0 1 1; 1 0 1; 1 1 0]
        @test exp(logpartition(T; λ = 1).logZ) ≈ 6       # 1 + 3 two-cycles + 2 three-cycles
        @test exp(matching_partition(T; λ = 1).logZ) ≈ 4  # ∅ and 3 single edges
    end

    @testset "components multiply" begin
        A = rand_graph(rng, 6; p = 0.6); B = rand_graph(rng, 5; p = 0.6)
        W = [A zeros(Int, 6, 5); zeros(Int, 5, 6) B]
        p = randperm(rng, 11)
        @test matching_partition(W[p, p]; λ = 1).logZ ≈
              matching_partition(A; λ = 1).logZ + matching_partition(B; λ = 1).logZ
        @test matching_partition(zeros(Int, 4, 4); λ = 2).logZ == 0
    end

    @testset "Glauber dynamics: within the reported error" begin
        n = 10
        W = rand_graph(rng, n; p = 0.4, gen = rng -> rand(rng) + 0.5)
        λ = 1.3
        ex = matching_partition(W; λ, method = :exact)
        zhits, phits, ptot = 0, 0, 0
        for s in 1:20
            g = matching_partition(W; λ, method = :glauber, seed = s, nsweeps = 100)
            @test g.method === :glauber && g.seed == s && g.nstages >= 1
            zhits += abs(g.logZ - ex.logZ) <= 4g.logstderr
            for j in 1:n, i in 1:j
                (i == j || !iszero(W[i, j])) || continue
                ptot += 1
                phits += abs(g.P[i, j] - ex.P[i, j]) <= 3g.Pstderr[i, j] + 1e-12
            end
        end
        @test zhits >= 19                       # ≥ 95 % of seeded runs
        @test phits / ptot >= 0.95
        a = matching_partition(W; λ, method = :glauber, seed = 7, nsweeps = 20)
        b = matching_partition(W; λ, method = :glauber, seed = 7, nsweeps = 20)
        @test a.logZ === b.logZ && a.P == b.P    # same seed, same result
    end

    @testset "validation" begin
        @test_throws ArgumentError validate_symmetric([0 1; 2 0])
        @test_throws ArgumentError validate_symmetric([1 0; 0 0])
        @test_throws ArgumentError validate_symmetric([0 -1; -1 0])
        @test_throws ArgumentError matching_partition([0 1; 1 0]; λ = 1, method = :sis)
        @test_throws ArgumentError matching_partition([0 1; 1 0]; λ = 1, nchains = 1)
    end
end

@testset "SIS marginals (n ≤ 20)" begin
    rng = Xoshiro(20)
    for n in (16, 20)
        A = rand_digraph_float(rng, n; p = 0.3)
        λ = 1.0
        ex = marginals(A; λ, method = :exact)
        zhits, phits, ptot, runs = 0, 0, 0, 10
        for s in 1:runs
            m = marginals(A; λ, method = :sis, seed = s, nsamples = 2000, nruns = 8)
            @test m.method === :sis && !m.exact && m.ess > 0
            @test m.partition.loglower <= ex.logZ <= m.partition.logupper
            @test m.partition.status === :ok      # inside the certified bracket
            zhits += abs(m.logZ - ex.logZ) <= 4m.partition.logstderr + 1e-12
            for j in 1:n, i in 1:n
                (i == j || A[i, j] > 0) || continue
                ptot += 1
                phits += abs(m.P[i, j] - ex.P[i, j]) <= 3m.Pstderr[i, j] + 1e-9
            end
        end
        @test zhits >= 0.95runs
        @test phits / ptot >= 0.95
    end
    A = rand_digraph_float(rng, 14; p = 0.3)
    a = marginals(A; λ = 1.0, method = :sis, seed = 3, nsamples = 500)
    b = marginals(A; λ = 1.0, method = :sis, seed = 3, nsamples = 500)
    @test a.P == b.P && a.logZ === b.logZ
    @test marginals(A; λ = 1.0, maxwork = 1, seed = 1, nsamples = 500).method === :sis
    @test marginals(A; λ = 1.0, maxwork = 1, allow_random = false).method === :fractional
    @test_throws ArgumentError marginals(A; λ = 1.0, method = :sis, nruns = 1)
    @testset ":auto prices the minors, not the permanent" begin
        work = PermanentalNetworks._minors_work
        # A two-way path of 45 vertices: its permanent is cheap (narrow band), while all
        # its minors would take 45² · 2⁴⁴ updates.
        B = [Float64(abs(i - j) == 1) for i in 1:45, j in 1:45]
        @test PermanentalNetworks.MatrixPermanents.plan(B + I).cost * 45 < 1e10
        @test work(B + I) == 45^2 * 2.0^44
        m = marginals(B; λ = 1.0, seed = 1, nsamples = 500)
        @test m.method === :sis && !m.exact
        # Large but in small strongly connected parts: 20 triangles joined one way.
        T = [Float64((i - 1) ÷ 3 == (j - 1) ÷ 3 ? i != j : j == i + 1) for i in 1:60, j in 1:60]
        @test work(T + I) == 20 * 9 * 4
        e = marginals(T; λ = 1.0)
        @test e.method === :exact && all(e.P[i, i] ≈ 1 / 3 for i in 1:60)
    end
end

@testset "Bethe marginals: converged or refused" begin
    # Found among random banded matrices: MatrixPermanents.jl 0.2.3 does not converge on `slow` in its default
    # 10⁴ sweeps, nor on `stuck` in 10⁵. Later versions do, so limits that no version meets test the refusal.
    slow = [1.0 0.3 0.04 0 0 0; 84.15 1 1.55 8.22 0 0; 1.73 9.61 1 3.6 2.38 0; 0 0.01 0.66 1 8.92 55.56;
            0 0 11.87 0.21 1 2.23; 0 0 0 0.23 6.3 1]
    stuck = [1.0 8.47 0.1 0 0; 0.63 1 0.06 1.14 0; 0.04 1.7 1 0.01 57.06; 0 2.11 1.18 1 1.01; 0 0 0.01 0.05 1]
    beliefs = PermanentalNetworks._bethe_marginals
    m = marginals(slow - I; λ = 1.0, method = :bethe)
    @test m.method === :bethe && !m.exact
    # Diagonal from another solver (accelerated message passing, experiments/assignment/bethe.jl).
    @test diag(m.P) ≈ [0.007416655, 0.000309628, 5.5580e-5, 3.9053e-5, 2.2011e-5, 2.3777e-5] atol = 1e-6
    # The second attempt is made, and its failure is refused.
    @test beliefs(slow; sweeps = (5, 100_000)) ≈ m.P atol = 1e-6
    refused(e) = e isa ArgumentError && occursin("did not converge", e.msg) && occursin(":sis", e.msg)
    attempt(f) = try f() catch e; e end
    @test refused(attempt(() -> beliefs(stuck; sweeps = (5, 10))))
    # Whatever the version makes of `stuck`: the converged beliefs, or an error.
    b = PermanentalNetworks.MatrixPermanents.bethe_permanent(stuck; maxiter = 100_000)
    x = attempt(() -> marginals(stuck - I; λ = 1.0, method = :bethe))
    @test b.converged ? x.method === :bethe && isapprox(x.P, b.beliefs; atol = 1e-6) : refused(x)
    @test marginals(stuck - I; λ = 1.0, maxwork = 1, allow_random = false).method === :fractional
    @test marginals(stuck - I; λ = 1.0, method = :sis, seed = 1, nsamples = 100).method === :sis
end
