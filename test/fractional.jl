# method = :fractional: β (1 - β)^γ = x_i M_ij y_j with unit row and column sums, γ = 0.9.

@testset "Fractional marginals" begin
    PN = PermanentalNetworks
    fractional(W; kw...) = PN._fractional_marginals(Matrix{Float64}(log.(W)), PN._scc(W); kw...)
    sums(P) = max(maximum(abs, sum(P; dims = 1) .- 1), maximum(abs, sum(P; dims = 2) .- 1))
    rng = Xoshiro(20261231)
    random(n; p = 0.4) = [i != j && rand(rng) < p ? exp(randn(rng)) : 0.0 for i in 1:n, j in 1:n]

    @testset "one cycle: a closed form" begin
        # I + λ × (a cycle of m vertices): two permutations, with weights 1 and Πw λ^m. The log odds are those of the
        # weights over m (1 - γ).
        for m in (2, 3, 5), λ in (0.8, 1.0, 1.1)
            A = zeros(m, m)
            for i in 1:m
                A[i, mod1(i + 1, m)] = 1 + 0.02i
            end
            odds = (λ^m * prod(1 + 0.02i for i in 1:m))^(1 / (m * (1 - 0.9)))
            P = marginals(A; λ, method = :fractional).P
            @test all(i -> isapprox(P[i, i], 1 / (1 + odds); atol = 1e-6), 1:m)
            @test all(i -> isapprox(P[i, mod1(i + 1, m)], odds / (1 + odds); atol = 1e-6), 1:m)
        end
    end

    @testset "optimality, and the certificate" begin
        for n in (4, 10, 30), λ in (0.2, 2.0, 50.0)
            A = random(n)
            m = marginals(A; λ, method = :fractional)
            P = m.P
            @test m.method === :fractional && !m.exact && m.Pstderr === nothing && isnan(m.ess)
            @test sums(P) < 1e-10 && all(>=(0), P)
            M = I + λ * A
            c = PN._scc(M)
            @test all(P[i, j] == 0 for i in 1:n, j in 1:n if M[i, j] == 0 || c[i] != c[j])
            # Around every pair of rows and columns the row and column factors cancel.
            h(i, j) = log(P[i, j]) + 0.9log1p(-P[i, j]) - log(M[i, j])
            inside(i, j) = M[i, j] > 0 && c[i] == c[j] && 1e-6 < P[i, j] < 1 - 1e-6
            for i in 1:n, k in i+1:n, j in 1:n, l in j+1:n
                inside(i, j) && inside(k, l) && inside(i, l) && inside(k, j) || continue
                abs(h(i, j) + h(k, l) - h(i, l) - h(k, j)) < 2e-2 || @test false
            end
            tight = fractional(M; tol = 1e-9)
            for tol in (1e-2, 1e-4, 1e-6)
                @test norm(fractional(M; tol) .- tight) <= tol + 1e-9
            end
        end
    end

    @testset "between Sinkhorn and Bethe" begin
        W = I + 0.8 * random(8; p = 0.8)
        S = PN.MatrixPermanents.sinkhorn(W).S
        b = PN.MatrixPermanents.bethe_permanent(W)
        @test b.converged
        @test fractional(W; γ = 0.0) ≈ S atol = 1e-9
        far(γ) = maximum(abs, fractional(W; γ, maxiter = 200_000) .- b.beliefs)
        @test far(0.999) < 0.01 < far(0.9) < far(0.5)
        @test far(0.999) < 0.2far(0.99)
    end

    @testset "values from the study's own solver" begin
        # experiments/assignment/methods.jl, fractional(...; γ = 0.9, tol = 1e-14).
        A = [0 2.0 0 0.3 0; 0 0 1.5 0 0.7; 0.4 0 0 3.0 0; 1.1 0 0 0 0.2; 0 0.9 0 0.6 0]
        @test diag(marginals(A; λ = 0.5, method = :fractional).P) ≈
              [0.6323043026619369, 0.5818806090092175, 0.6588653618793775, 0.6511342556285067, 0.893249076656406] atol = 1e-6
        @test diag(marginals(A; λ = 20.0, method = :fractional).P) ≈
              [0.020348678320892044, 3.597347123926137e-5, 0.03036024645341124, 0.0011675946614716215, 0.8624351515049735] atol = 1e-6
    end

    @testset "structure" begin
        frac(A; λ = 0.7, kw...) = marginals(A; λ, method = :fractional, kw...).P
        A = random(9)
        P = frac(A)
        q = randperm(rng, 9)
        @test frac(A[q, q]) ≈ P[q, q] atol = 2e-6
        @test frac(permutedims(A)) ≈ P' atol = 2e-6
        d = exp.(randn(rng, 9))
        @test frac(d .* A ./ d') ≈ P atol = 2e-6                         # cycles keep their weight
        B = random(6)
        two = [A zeros(9, 6); zeros(6, 9) B]
        two[1, 12] = 5.0                                                 # on no cycle
        @test frac(two) ≈ [P zeros(9, 6); zeros(6, 9) frac(B)] atol = 2e-6
        @test frac(sparse(A)) ≈ P atol = 1e-12
        Z = [0 2 1; 1 0 3; 2 1 0]
        @test frac(Z; λ = 1) == frac(float.(Z); λ = 1.0) && frac(Z; λ = 1 // 2) ≈ frac(Z; λ = 0.5)
        @test frac(Z .* big(10)^20; λ = 1) ≈ frac(Z; λ = 1e20) atol = 2e-6             # beyond Int64
        @test frac(zeros(3, 3)) == I && frac(zeros(1, 1)) == ones(1, 1)
        @test frac([0.0 1 0; 0 0 1; 0 0 0]) == I                          # no cycle
        L = [2.0 1; 1 0]
        @test frac(L; selfloops = true) ≈ fractional(I + 0.7L) atol = 1e-12
        for λ in (1e-10, 1e-3, 1e3, 1e10)
            @test sums(frac(A; λ)) < 1e-10
        end
        @test frac(A; λ = 1e-10) ≈ I atol = 1e-6
        # Two groups that exchange next to nothing: rounding must not spoil the certificate.
        for link in (1e-3, 1e-6, 1e-9, 1e-12)
            near = I + [(i <= 4) == (j <= 4) ? (i == j ? 0.0 : 1 + 0.1i) : link for i in 1:9, j in 1:9]
            @test maximum(abs, fractional(near)[1:4, 1:4] .- fractional(near[1:4, 1:4])) < 2e-6 + 10link
        end
    end

    @testset "in the rest of the package" begin
        A = random(8; p = 1.0)
        ex, f = marginals(A; λ = 1.0, method = :exact), marginals(A; λ = 1.0, method = :fractional)
        @test sum(abs, f.P .- ex.P) / 16 < 0.1
        @test f.logZ == ex.logZ && f.partition.method === :exact          # log Z does not come from the method
        a = marginals(A; λ = 1.0, maxwork = 1, allow_random = false)
        @test a.method === :fractional && a.P == f.P
        @test logpartition(A; λ = 1.0, maxwork = 1, allow_random = false).method === :bethe
        @test 0 <= occupancy(f) <= 8 && all(isfinite, vertex_deletion(f)) && isfinite(configuration_entropy(f))
        L = LayeredNetwork([random(4; p = 0.8), random(4; p = 0.8)], Dict((1, 2) => fill(0.3, 4, 4), (2, 1) => fill(0.2, 4, 4)))
        @test coupling(L; λ = 1.0, marginal_method = :fractional).marginals.method === :fractional
    end

    @testset "refused, not guessed" begin
        W = I + random(6; p = 0.9)
        @test_throws "certified only to within" fractional(W; maxiter = 2)
        @test_throws "use method = :sis" fractional(W; maxiter = 2)
        @test_throws ":fractional" marginals(random(3); λ = 1.0, method = :wrong)
    end
end
