# Σ over the configurations of disjoint cycles, by the number of vertices covered: the net
# sum, in which each positive cycle changes the sign, and the total of absolute values.
function ref_feedback(J)
    n = size(J, 1)
    net, total = zeros(eltype(J), n + 1), zeros(eltype(J), n + 1)
    for mask in 0:(2^n - 1)
        S = [i for i in 1:n if (mask >> (i - 1)) & 1 == 1]
        k = length(S)
        for σ in all_perms(k)
            w = prod((J[S[i], S[σ[i]]] for i in 1:k); init = one(eltype(J)))
            cycles = length(perm_cycle_lengths(σ)) + count(i -> σ[i] == i, 1:k)
            net[k + 1] += (-1)^cycles * w
            total[k + 1] += abs(w)
        end
    end
    return net, total
end

rand_signed(rng, n; p = 0.5) = [rand(rng) < p ? rand(rng, -3:3) : 0 for _ in 1:n, _ in 1:n]

@testset "signed feedback" begin
    @testset "enumeration (trial $trial)" for trial in 1:10
        rng = Xoshiro(300 + trial)
        n = rand(rng, 2:6)
        J = rand_signed(rng, n)
        net, total = ref_feedback(big.(J))
        r = feedback_by_order(J)
        @test r.net == net[2:end] && r.total == total[2:end]
        @test all(isequal.(r.ratio, [t == 0 ? NaN : Float64(c // t) for (c, t) in zip(net[2:end], total[2:end])]))
        q = feedback_by_order(J .// 7)
        @test q.net == net[2:end] .// big(7) .^ (1:n)
        for λ in (1 // 1000, 1 // 2, 3 // 1, 10^6 // 1)
            d, z = (sum(c[k + 1] * big(λ)^k for k in 0:n) for c in (net, total))
            for b in (feedback_balance(J; λ), feedback_balance(Float64.(J); λ = Rational(λ)))
                @test b.ratio ≈ Float64(d / z) rtol = 1e-11
                @test b.detsign == sign(d)
                @test b.lower ≈ b.ratio ≈ b.upper
                @test abs(b.ratio) <= 1
            end
        end
        p = randperm(rng, n)
        @test feedback_by_order(J[p, p]).net == r.net
    end

    # Published reference: Dambacher, Li & Rossignol (2002), Ecology 83:1372-1385, Supplement
    # 1 version 3 (Ecological Archives E083-022-S1-R2, CC BY 4.0), program line 36: the
    # vector C for "model c type systems for sizes n = 2-25". Line 37 defines it as
    # per(H)/det(h), of the (n-1)×(n-1) Hurwitz matrices of the absolute and of the net
    # feedback (lines 28 and 35). Model c is a food chain whose first species alone is
    # self-limited (inferred: that chain reproduces the published values).
    @testset "published weighted determinants, n = $n" for (n, C) in
            zip(2:9, [1, 3, 11, 107, 1531, 54249, 3073177, 412107573])
        J = [i == j == 1 ? -1 : j == i + 1 ? -1 : j == i - 1 ? 1 : 0 for i in 1:n, j in 1:n]
        r = feedback_by_order(J)
        @test r.net == r.total                      # no positive cycle
        hurwitz(c) = [0 <= 2j - i <= n ? [1; c][2j - i + 1] : big(0) for i in 1:(n - 1), j in 1:(n - 1)]
        @test ref_perm(hurwitz(r.total)) // det(hurwitz(r.net)) == C
    end

    @testset "stability" begin
        for s in 1:200
            J = rand_signed(Xoshiro(s), 4; p = 0.6) - 2I
            maximum(real, eigvals(Float64.(J))) < -1e-9 || continue
            @test all(>(0), feedback_by_order(J).net)
            @test all(λ -> feedback_balance(J; λ).ratio > 0, (0.1, 1, 10))
        end
        # The converse fails: this 3-cycle of negative feedback oscillates with growth.
        J = [-1 0 -3; 3 -1 0; 0 3 -1]
        @test feedback_by_order(J).ratio == ones(3)
        @test maximum(real, eigvals(Float64.(J))) > 0
    end

    @testset "exact cancellation, sampled log Z, types" begin
        b = feedback_balance([1.0 0.3; 0.7 0.1]; λ = 0)
        @test b.ratio == 1 && b.logabsdet == 0
        z = feedback_balance([0 1; 1 0]; λ = 1)     # det(I - J) = 0
        @test z.ratio == z.lower == z.upper == 0 && z.detsign == 0 && z.logabsdet == -Inf
        J = randn(Xoshiro(5), 9, 9)
        e = feedback_balance(J; λ = 0.4)
        s = feedback_balance(J; λ = 0.4, method = :sis, seed = 1)
        @test s.lower <= e.ratio <= s.upper && s.lower < s.upper
        @test s.ratio ≈ e.ratio rtol = 0.1
        @test feedback_balance(sparse(J); λ = 0.4).ratio ≈ e.ratio
    end

    @testset "refusals" begin
        @test_throws "square" feedback_balance(ones(2, 3); λ = 1)
        @test_throws "not finite" feedback_balance([1.0 NaN; 0 1]; λ = 1)
        @test_throws ArgumentError feedback_balance([0 1; 1 0]; λ = -1)
        @test_throws MethodError feedback_balance([0 1; 1 0]; λ = 1, nosuch = 1)
        @test_throws "exact entries" feedback_by_order([0.0 1; 1 0])
        @test_throws "real entries" feedback_by_order([0 im; 1 0])
    end
end
