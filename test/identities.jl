@testset "identities (exact, random digraphs)" begin
    rng = Xoshiro(2026)
    for trial in 1:12
        n = rand(rng, 3:7)
        A = rand_digraph(rng, n; p = 0.5)
        λ = rand(rng, (1 // 3, 1 // 2, 1, 2))

        @testset "Zλ = Σ_S λ^|S| per(A[S]) (n = $n, λ = $λ)" begin
            Z = ref_Z(A, λ)
            @test logpartition(A; λ).logZ ≈ Float64(log(big(Z))) rtol = 1e-12
            @test logpartition(A; λ, method = :exact).logZ ≈ Float64(log(big(Z))) rtol = 1e-12
            c = partition_polynomial(A)
            @test sum(c[k + 1] * λ^k for k in 0:n) == Z
        end

        m = marginals(A; λ, method = :exact)
        @testset "P doubly stochastic" begin
            @test all(abs.(sum(m.P; dims = 1) .- 1) .<= 1e-12)
            @test all(abs.(sum(m.P; dims = 2) .- 1) .<= 1e-12)
            @test all(m.P .>= 0)
        end

        @testset "deletion identities" begin
            logZ = m.logZ
            R = vertex_deletion(m)
            for i in 1:n
                keep = setdiff(1:n, i)
                @test R[i] ≈ logZ - logpartition(A[keep, keep]; λ).logZ atol = 1e-10
            end
            E = edge_deletion(m)
            for i in 1:n, j in 1:n
                if A[i, j] > 0
                    B = copy(A); B[i, j] = 0
                    @test E[i, j] ≈ logZ - logpartition(B; λ).logZ atol = 1e-10
                else
                    @test E[i, j] == 0
                end
            end
        end

        @testset "scaling: Zλ(cA) = Z_{cλ}(A)" begin
            c = 3 // 2
            @test logpartition(c .* A; λ = λ / c).logZ == logpartition(A; λ).logZ
        end

        @testset "permanental polynomial" begin
            c = partition_polynomial(A)
            for x in 0:3
                @test ref_perm(x * I - A) == sum((-1)^k * c[k + 1] * x^(n - k) for k in 0:n)
            end
            @test (-λ)^n * ref_perm(-inv(λ) * I - A) == ref_Z(A, λ)
            t = small_lambda_terms(A)
            @test t.c2 == c[3]
            @test t.c3 == c[4]
            @test t.c2 == sum(A[i, j] * A[j, i] for i in 1:n for j in (i + 1):n)
        end

        @testset "entropy by enumerating configurations" begin
            M = I + λ * A
            Z = ref_perm(M)
            H = 0.0
            for σ in all_perms(n)
                w = prod(M[i, σ[i]] for i in 1:n)
                iszero(w) && continue
                p = Float64(w / Z)
                H -= p * log(p)
            end
            @test configuration_entropy(m) ≈ H atol = 1e-10
        end
    end

    @testset "occupancy = d log Zλ / d log λ" begin
        rng = Xoshiro(11)
        for _ in 1:5
            A = rand_digraph_float(rng, 7; p = 0.5)
            λ, h = 0.7, 1e-4
            fd = (logpartition(A; λ = λ * exp(h)).logZ - logpartition(A; λ = λ * exp(-h)).logZ) / 2h
            @test occupancy(marginals(A; λ)) ≈ fd atol = 1e-6
        end
    end

    @testset "block-triangular A: log Z adds over the blocks" begin
        rng = Xoshiro(5)
        for _ in 1:5
            B1 = rand_digraph_float(rng, 5; p = 0.6)
            B2 = rand_digraph_float(rng, 4; p = 0.6)
            C = rand(rng, 5, 4)               # edges from block 1 to block 2 only
            A = [B1 C; zeros(4, 5) B2]
            p = randperm(rng, 9)
            λ = 1.3
            @test logpartition(A[p, p]; λ).logZ ≈
                  logpartition(B1; λ).logZ + logpartition(B2; λ).logZ rtol = 1e-12
        end
    end

    @testset "floating-point exact marginals agree with rationals" begin
        rng = Xoshiro(3)
        A = rand_digraph(rng, 7; p = 0.6)
        @test marginals(float.(A); λ = 0.5).P ≈ marginals(A; λ = 1 // 2).P rtol = 1e-12
        # entries far apart in scale do not overflow
        @test all(isfinite, marginals(1e150 .* float.(A); λ = 1.0, method = :exact).P)
        # large λ: entries 1 and λ in one row must not cancel in the minors
        for λ in (1e3, 1e8, 1e100)
            @test marginals(float.(A); λ).P ≈ marginals(A; λ = Rational{BigInt}(λ)).P atol = 1e-12
        end
        @test occupancy(marginals(PATH3; λ = 1e17)) ≈ 2
    end

    @testset "sparse input" begin
        rng = Xoshiro(9)
        S = sparse(rand_digraph_float(rng, 10; p = 0.3))
        @test logpartition(S; λ = 1.0).logZ ≈ logpartition(Matrix(S); λ = 1.0).logZ
        @test marginals(S; λ = 1.0).P ≈ marginals(Matrix(S); λ = 1.0).P
    end
end
