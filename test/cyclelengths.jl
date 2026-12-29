# Expected number of cycles of each length and membership, by enumerating permutations.
function ref_cycle_lengths(A, λ)
    n = size(A, 1)
    M = I + λ * A
    Z, m = zero(eltype(M)), zeros(eltype(M), n, n)
    for σ in all_perms(n)
        w = prod(M[i, σ[i]] for i in 1:n)
        iszero(w) && continue
        Z += w
        for i in 1:n
            if σ[i] == i
                m[i, 1] += w * (M[i, i] - 1) / M[i, i]
            else
                k, v = 1, σ[i]
                while v != i
                    k, v = k + 1, σ[v]
                end
                m[i, k] += w
            end
        end
    end
    m = m ./ Z
    return Float64(log(big(Z))), [sum(m[:, l]) / l for l in 1:n], m
end

@testset "cycle lengths" begin
    @testset "enumeration (trial $trial, loops $loops)" for trial in 1:8, loops in (false, true)
        rng = Xoshiro(200 * trial + loops)
        n = rand(rng, 2:7)
        A = Rational{BigInt}.(rand_digraph(rng, n; p = 0.5))
        loops && (A[1, 1] = 2; A[n, n] = 1 // 3)
        for λ in (1 // 1000, 1 // 2, 3 // 1, 10^6 // 1)
            logZ, expected, membership = ref_cycle_lengths(A, λ)
            for r in (cycle_lengths(A; λ, selfloops = loops),
                      cycle_lengths(Float64.(A); λ = Float64(λ), selfloops = loops))
                @test r.logZ ≈ logZ rtol = 1e-12 atol = 1e-14
                # Every entry relative to its own size.
                @test all(isapprox.(r.expected, Float64.(expected); rtol = 1e-12))
                @test all(isapprox.(r.membership, Float64.(membership); rtol = 1e-12))
            end
        end
    end

    @testset "agreement with the other observables (n = $n)" for n in (8, 12)
        A = rand_digraph_float(Xoshiro(n), n; p = 0.4)
        r = cycle_lengths(A; λ = 1.3)
        m = marginals(A; λ = 1.3, method = :exact)
        @test r.logZ ≈ m.logZ
        @test sum(l * r.expected[l] for l in 1:n) ≈ occupancy(m)
        @test vec(sum(r.membership; dims = 2)) ≈ 1 .- diag(m.P)
        p = randperm(Xoshiro(1), n)
        @test cycle_lengths(A[p, p]; λ = 1.3).membership ≈ r.membership[p, :]
        @test cycle_lengths(sparse(A); λ = 1.3).expected ≈ r.expected
    end

    # A directed ring has one cycle, of full length, with weight λ^n: idle or all active.
    @testset "directed ring, λ = $λ" for λ in (0.5, 2.0, 1e60, big(10)^400)
        n = 9
        R = [Int(j == mod1(i + 1, n)) for i in 1:n, j in 1:n]
        r = cycle_lengths(R; λ)
        p = Float64(big(λ)^n / (1 + big(λ)^n))
        @test r.expected ≈ [zeros(n - 1); p]
        @test r.logZ ≈ Float64(log1p(big(λ)^n))
    end

    @testset "components, λ = 0, refusals" begin
        B = [PATH3 ones(Int, 3, 3); zeros(Int, 3, 3) PATH3]
        @test cycle_lengths(B; λ = 1).expected ≈ [0, 4 / 3, 0, 0, 0, 0]
        r = cycle_lengths(PATH3; λ = 0)
        @test r.logZ == 0 && all(iszero, r.membership)
        @test_throws ArgumentError cycle_lengths([1 1; 1 0]; λ = 1)
        @test_throws ArgumentError cycle_lengths(PATH3; λ = -1)
        K = [Int(i != j) for i in 1:21, j in 1:21]
        @test_throws "21 vertices), more than maxwork" cycle_lengths(K; λ = 1)
    end
end
