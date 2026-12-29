# Cov(a_i, a_j) by enumerating permutations: vertex i, fixed, is idle with weight 1 and on
# its loop with weight λA_ii.
function ref_susceptibility(A, λ)
    n = size(A, 1)
    M = I + λ * A
    Z, s, S = zero(eltype(M)), zeros(eltype(M), n), zeros(eltype(M), n, n)
    for σ in all_perms(n)
        w = prod(M[i, σ[i]] for i in 1:n)
        iszero(w) && continue
        a = [σ[i] == i ? 1 - 1 // M[i, i] : 1 // 1 for i in 1:n]     # P(i active | σ)
        Z += w
        s .+= w .* a
        for i in 1:n, j in 1:n
            S[i, j] += w * (i == j ? a[i] : a[i] * a[j])
        end
    end
    return S ./ Z .- (s ./ Z) * (s ./ Z)'
end

# P(i active), without subtracting from 1.
occupancy_of(A, λ, i) =
    (P = marginals(A; λ, method = :exact).P; sum(P[i, k] for k in axes(P, 2) if k != i))

@testset "susceptibility" begin
    @test susceptibility(PATH3; λ = 1) ≈ [2 1 -1; 1 2 1; -1 1 2] / 9

    @testset "enumeration (trial $trial, loops $loops)" for trial in 1:8, loops in (false, true)
        rng = Xoshiro(100 * trial + loops)
        n = rand(rng, 2:6)
        A = Rational{BigInt}.(rand_digraph(rng, n; p = 0.5))
        loops && (A[1, 1] = 2; A[n, n] = 1 // 3)
        for λ in (1 // 1000, 1 // 2, 3 // 1, 10^6 // 1)
            R = Float64.(ref_susceptibility(A, λ))
            χ = susceptibility(A; λ, selfloops = loops)
            @test issymmetric(χ)
            @test χ ≈ R rtol = 1e-12
            F = susceptibility(Float64.(A); λ = Float64(λ), selfloops = loops)
            # Relative to the scale of each pair, however small.
            scale = sqrt.(diag(R) * diag(R)')
            @test all(abs.(F .- R) .<= 1e-9 .* scale)
        end
    end

    rng = Xoshiro(7)
    A = rand_digraph_float(rng, 7; p = 0.5)
    λ = 1.3
    χ = susceptibility(A; λ)

    @testset "sums and derivatives" begin
        c = Float64.(partition_polynomial(rationalize.(BigInt, A; tol = 0)))
        w = [c[k + 1] * λ^k for k in 0:7]
        mean = sum((0:7) .* w) / sum(w)
        @test sum(χ) ≈ sum((0:7) .^ 2 .* w) / sum(w) - mean^2 rtol = 1e-10
        @test minimum(eigvals(Symmetric(χ))) >= -1e-14
        # A fugacity for each vertex, by scaling the rows of A.
        occ(l) = 1 .- diag(marginals(Diagonal(l) * A; λ = 1, method = :exact).P)
        h = 1e-4
        for j in 1:7
            e = [k == j ? h : 0.0 for k in 1:7]
            @test (occ(λ .* exp.(e)) .- occ(λ .* exp.(-e))) ./ 2h ≈ χ[:, j] atol = 1e-7
        end
        @test susceptibility(Diagonal(fill(λ, 7)) * A; λ = 1) ≈ χ
    end

    @testset "rounding error, relative to the probabilities" begin
        for s in 1:10, l in (1e-3, 1.0, 1e6)
            B = rand_digraph_float(Xoshiro(s), 9; p = 0.35)
            B64, Bq, lq = susceptibility(B; λ = l), Rational{BigInt}.(B), Rational{BigInt}(l)
            R = susceptibility(Bq; λ = lq)
            q = diag(marginals(Bq; λ = lq, method = :exact).P)
            t = [min(q[i], occupancy_of(Bq, lq, i)) for i in 1:9]
            @test all(abs(B64[i, j] - R[i, j]) <= 1e-9 * min(t[i], t[j]) for i in 1:9, j in 1:9)
        end
    end

    @testset "components, relabelling, input types" begin
        B = [PATH3 ones(Int, 3, 3); zeros(Int, 3, 3) PATH3]     # one-way edges between them
        X = susceptibility(B; λ = 1)
        @test all(iszero, X[1:3, 4:6])
        @test X[4:6, 4:6] ≈ susceptibility(PATH3; λ = 1)
        p = randperm(rng, 7)
        @test susceptibility(A[p, p]; λ) ≈ χ[p, p]
        @test susceptibility(sparse(A); λ) ≈ χ
        @test all(iszero, susceptibility(A; λ = 0))
        @test susceptibility(fill(2.0, 1, 1); λ = 1, selfloops = true) ≈ fill(2 / 9, 1, 1)
    end

    @testset "refusals" begin
        @test_throws ArgumentError susceptibility([1 1; 1 0]; λ = 1)
        @test_throws ArgumentError susceptibility(PATH3; λ = -1)
        K = [Int(i != j) for i in 1:30, j in 1:30]
        @test_throws "30 vertices), more than maxwork" susceptibility(K; λ = 1)
    end
end
