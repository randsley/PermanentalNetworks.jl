# julia --project=experiments -t auto experiments/assignment/test/runtests.jl
using Random, Test
include("../include.jl")

# Points in space with a Gaussian kernel, some of them far from all others.
function points_kernel(rng, n; spread, isolated = 0)
    x = spread .* randn(rng, n, 3)
    for i in 1:isolated
        x[i, :] .+= 12 * i
    end
    return [max(exp(-sum(abs2, x[i, :] .- x[j, :]) / 2), FLOOR) for i in 1:n, j in 1:n]
end

@testset "assignment marginals" begin
    @testset "Bethe marginals against MatrixPermanents" begin
        rng = Xoshiro(20261230)
        compared = 0
        for (n, repeats) in ((16, 60), (40, 12)), spread in (0.6, 1.2, 2.0), isolated in (0, 1, 3), _ in 1:repeats÷3
            M = points_kernel(rng, n; spread, isolated)
            r, p = bethe_marginals(M; fallback = false), bethe_permanent(M)
            @test r.status in (:fast, :split)
            @test sum_error(r.P) <= BETHE_SUMS && r.gap <= BETHE_GAP
            isolated > 0 && @test r.P[1, 1] > 1 - 1e-12
            p.converged || continue
            compared += 1
            @test maximum(abs, r.P .- p.beliefs) < 1e-6        # the protocol asks for 1e-3
        end
        @test compared >= 200
    end

    @testset "known answers" begin
        @test bethe_marginals(ones(6, 6)).P ≈ fill(1 / 6, 6, 6)
        @test bethe_marginals([3.0;;]).P == [1.0;;]
        # Two rows: Bethe puts everything on the heavier permutation (exact: 1/(1 + 0.49)).
        @test bethe_marginals([1 0.7; 0.7 1]).P ≈ [1 0; 0 1] atol = 1e-8
        # The case that MatrixPermanents 0.2.2 got wrong by 0.023.
        @test bethe_marginals([1 0.7 1e-6; 0.7 1 1e-6; 1e-6 1e-6 1]).P ≈ [1 0 0; 0 1 0; 0 0 1] atol = 1e-8
        # A 256-bit iteration of the same equations.
        M = [1.0 0.97 0.052 0.067; 0.97 1.0 0.07 0.041; 0.014 0.087 1.0 0.95; 0.098 0.061 0.37 1.0]
        @test bethe_marginals(M).P[1, :] ≈ [0.8769130049648883, 0.11876857876198911, 0.0021544343098443275, 0.0021639819632782806] atol = 1e-7
        # Row and column scaling changes nothing.
        r, c = [1e-3, 1.0, 50.0, 7.0], [2.0, 1e4, 1.0, 0.1]
        @test bethe_marginals(r .* M .* c').P ≈ bethe_marginals(M).P atol = 1e-7
    end

    @testset "nearly separate groups" begin
        @test _groups(Bool[1 1 0 0; 0 1 0 0; 0 0 1 0; 0 0 1 1]) == [[1, 2], [3, 4]]
        rng = Xoshiro(8)
        blocks = [points_kernel(rng, k; spread = 0.8) for k in (5, 7)]
        M = fill(1e-13, 12, 12)
        M[1:5, 1:5], M[6:12, 6:12] = blocks
        truth = zeros(12, 12)
        truth[1:5, 1:5], truth[6:12, 6:12] = [bethe_marginals(b).P for b in blocks]
        kw = (; maxiter = 2_000, settle = 40, rounds = 5)
        @test _split(M, truth; kw...).P ≈ truth atol = 1e-6
        # A wrong permutation as the state: solved apart, the groups contradict it.
        wrong = zeros(12, 12)
        for (i, j) in enumerate([2, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12])
            wrong[i, j] = 1
        end
        @test _split(M, wrong; kw...) === nothing
        # Too much belief between the groups.
        between(b) = truth .+ [i <= 5 < j ? b : 0.0 for i in 1:12, j in 1:12]
        @test _split(M, between(9e-10); kw...) !== nothing      # 7 × 9e-10 in a row
        @test _split(M, between(1e-7); kw...) === nothing       # linked: one group
    end

    @testset "zeros go to the package, bad input is refused" begin
        Z = [1.0 1 0; 0 1 1; 1 0 1]
        r = bethe_marginals(Z)
        @test r.status === :package && iszero(r.P[1, 3])
        @test bethe_marginals(Z; fallback = false).status === :failed
        @test_throws DimensionMismatch bethe_marginals(ones(2, 3))
        @test_throws ArgumentError bethe_marginals([1.0 -1; 1 1])
        @test_throws ArgumentError bethe_marginals([1.0 NaN; 1 1])
        # Too few sweeps is a failure, not an answer.
        hard = points_kernel(Xoshiro(3), 40; spread = 1.2)
        @test bethe_marginals(hard; attempts = ((warm = 0, memory = 5),), maxiter = 1, settle = 1, rounds = 1,
                              fallback = false).status === :failed
    end

    # P by enumeration of permutations.
    function enumerated(W)
        n = size(W, 1)
        P, per = zeros(n, n), 0.0
        function go(i, used, w)
            if i > n
                per += w
                for r in 1:n
                    P[r, used[r]] += w
                end
                return
            end
            for j in 1:n
                j in used || go(i + 1, [used; j], w * W[i, j])
            end
        end
        go(1, Int[], 1.0)
        return P ./ per
    end

    @testset "exact marginals" begin
        rng = Xoshiro(1)
        for n in 1:7, z in (0.0, 0.4)
            W = rand(rng, n, n) .* (rand(rng, n, n) .> z) + [i == j ? 0.1 : 0.0 for i in 1:n, j in 1:n]
            @test exact_marginals(W) ≈ enumerated(W) rtol = 1e-12
        end
        for n in (8, 12, 16)
            P = exact_marginals(rand(rng, n, n) .^ 4)
            @test sum_error(P) < 1e-12
        end
        @test exact_marginals([1 0.1; 0.1 1])[1, 2] ≈ 0.01 / 1.01                       # 0.0099
        W = rand(rng, 9, 9)                                                               # another code: signed Glynn minors
        @test exact_marginals(W) ≈ W .* permanent_minors(W) ./ permanent(W) rtol = 1e-10
        @test_throws ArgumentError exact_marginals([1.0 1 0; 1 1 0; 1 1 0])
        @test_throws ArgumentError exact_marginals(ones(21, 21))
    end

    @testset "blocks" begin
        rng = Xoshiro(2)
        for (rows, cols) in (([3, 4], [3, 4]), ([2, 5], [4, 3]), ([2, 3, 2], [2, 3, 2]), ([1, 3, 4], [4, 2, 2]))
            K = length(rows)
            w = rand(rng, K, K) .+ 0.05
            r, c = [reduce(vcat, [fill(k, s[k]) for k in 1:K]) for s in (rows, cols)]
            P = block_marginals(w, rows, cols)
            @test P[r, c] ≈ exact_marginals(w[r, c]) rtol = 1e-10
        end
        P = block_marginals([1 0.5 0.2; 0.4 1 0.3; 0.2 0.1 1], [60, 70, 70], [70, 70, 60])
        @test P * [70, 70, 60] ≈ ones(3) && P' * [60, 70, 70] ≈ ones(3) && all(>(0), P)
        @test_throws ArgumentError block_marginals(ones(2, 2), [2, 2], [2, 3])
    end

    odds(P) = P[1, 2] / P[1, 1]
    @testset "Sinkhorn and halfway" begin
        W = [1 0.1; 0.1 1]
        @test scale(log.(W)).Q[1, 2] ≈ 1 / 11                                             # 0.0909
        for W in ([1 0.1; 0.1 1], [1 0.3; 2 5.0], [1 1; 1 1.0], [1 1e-6; 1e-3 1])         # halfway is exact on 2 × 2
            h = fractional(log.(W); tol = 1e-13)
            @test h.ok
            @test odds(h.P) ≈ W[1, 2] * W[2, 1] / (W[1, 1] * W[2, 2]) rtol = 1e-9 atol = 1e-12
        end
        rng = Xoshiro(3)
        for n in (5, 12, 40), σ in (1.0, 5.0, 20.0)
            L = σ .* randn(rng, n, n)
            s = scale(L)
            @test s.ok && sum_error(s.Q) < 1e-10 && s.Q ≈ exp.(s.u .+ L .+ s.v')
            σ < 20 && @test s.Q ≈ MatrixPermanents.sinkhorn(exp.(L)).S atol = 1e-8
            h = fractional(L)
            @test h.ok && sum_error(h.P) < 1e-9
            # β√(1-β) / W is a product of a row and a column factor.
            X = log.(h.P) .+ 0.5 .* log.(complement(h.P)) .- L
            D = X .- X[1:1, :] .- X[:, 1:1] .+ X[1, 1]
            big = h.P .> 1e-6
            all(big[1, :]) && all(big[:, 1]) && @test maximum(abs, D[big]) < 1e-3
        end
        L = 1.5 .* randn(rng, 8, 8)
        @test fractional(L; γ = 0.0).P ≈ scale(L).Q
        b = bethe_marginals(exp.(L)).P
        @test tv(fractional(L; γ = 0.95, maxiter = 3000).P, b) < tv(fractional(L; γ = 0.5).P, b) < tv(scale(L).Q, b)
    end

    @testset "corrected Sinkhorn against finite differences" begin
        mccullagh(L) = (s = scale(L; tol = 1e-13); n = size(L, 1);
                        -sum(s.u) - sum(s.v) - logabsdet(I + fill(1 / n, n, n) - s.Q's.Q)[1] / 2)
        rng = Xoshiro(4)
        for n in (2, 3, 6, 12), σ in (0.3, 1.0, 2.0)
            L = σ .* randn(rng, n, n)
            c = corrected(scale(L).Q)
            @test c.ok && sum_error(c.P) < 1e-9 && sum_error(c.C) < 1e-8
            for _ in 1:4
                i, j, h = rand(rng, 1:n), rand(rng, 1:n), 1e-4
                U, D = copy(L), copy(L)
                U[i, j] += h
                D[i, j] -= h
                @test c.C[i, j] ≈ (mccullagh(U) - mccullagh(D)) / 2h atol = 1e-6
            end
        end
        c = corrected(scale(log.([1 0.1; 0.1 1])).Q)
        @test c.C[1, 2] < 0 && 0.0080 < c.P[1, 2] < 0.0086                               # exact 0.0099
        # Groups that exchange next to nothing: Float64 alone fails, and the answer is smooth in the link.
        base = 0.8 .* randn(rng, 7, 7)
        base[1:3, 4:7] .= 0
        base[4:7, 1:3] .= 0
        linked(w) = (L = copy(base); L[1:3, 4:7] .+= w; L[4:7, 1:3] .+= w; scale(L).Q)
        near = [corrected(linked(w)) for w in (-10.0, -20.0, -40.0, -150.0)]
        @test all(c -> c.ok && sum_error(c.C) < 1e-7 && sum_error(c.P) < 1e-9, near)
        @test near[1].bits == 53 && near[end].bits > 53
        @test near[3].P ≈ near[4].P atol = 1e-8
        # Without any link each group is treated alone.
        cut = copy(base)
        cut[1:3, 4:7] .= -Inf
        cut[4:7, 1:3] .= -Inf
        c = corrected(scale(cut).Q)
        @test c.ok && c.P[1:3, 1:3] ≈ corrected(scale(cut[1:3, 1:3]).Q).P && iszero(c.P[1:3, 4:7])
        J = fill(1 / 5, 5, 5)
        @test corrected(J).P ≈ J
    end

    @testset "errors and scores" begin
        P = [0.7 0.3; 0.3 0.7]
        e = errors(P, P)
        @test e.T == 0 && abs(e.logloss) < 1e-15 && e.logabs == 0 && e.calibration == 0 && e.zeros == 0
        e = errors([1.0 0; 0 1], P)
        @test e.T ≈ 0.3 && e.zeros == 2 && e.logloss ≈ 0.7log(0.7) + 0.3log(0.3 / 1e-12)
        @test e.calibration ≈ 1.2 / 4                                                     # bins of 0 and of 1
        rng = Xoshiro(5)
        A, B = exact_marginals(rand(rng, 6, 6)), scale(randn(rng, 6, 6)).Q
        @test errors(B, A).logloss >= 0 && maximum(abs, B .- A) <= maximum(sum(abs, B .- A; dims = 2)) / 2 + 1e-12
        @test row_entropy(fill(0.25, 4, 4)) ≈ log(4) && row_entropy([1.0 0; 0 1]) == 0
        @test fourcycle_score(fill(0.5, 2, 2)) ≈ 1                                        # one 4-cycle
        @test fourcycle_score([0.5 0.5 0; 0 0.5 0.5; 0.5 0 0.5]) == 0                     # a 6-cycle has none
        @test 0 < fourcycle_score(fill(1 / 8, 8, 8)) < 0.5
    end

    @testset "families" begin
        for f in FAMILIES, n in TEST_SIZES
            m = draw_logweights(f, n, 7n)
            @test m.L == draw_logweights(f, n, 7n).L && m.L != draw_logweights(f, n, 7n + 1).L
            @test BETA_RANGE[1] <= m.β <= BETA_RANGE[2] && size(m.L) == (n, n) && !any(isnan, m.L) && maximum(m.L) < Inf
            P = exact_marginals(scale(m.L).Q)
            @test (P .> 0) == isfinite.(m.L)                                              # zeros are exactly those of P
            f === :sparse || @test all(isfinite, m.L)
        end
        # The entropy covers its range evenly.
        h = [row_entropy(scale(draw_logweights(:gaussian, 8, s).L).Q) / log(8) for s in 1:400]
        @test all(q -> abs(quantile(h, q) - q) < 0.1, (0.25, 0.5, 0.75))
        @test_throws ArgumentError draw_logweights(:fourcycles, 7, 1)
        seeds = [study_seed(s, g, n, k) for s in keys(SPLIT_OFFSET) for g in 1:14 for n in (8, 12, 16, 40, 80, 150) for k in (1, 2_000)]
        @test allunique(seeds)
    end

    @testset "Bose gas" begin
        # Exact averages against sums over all partitions of N into cycles.
        function partitions(n, top = n)
            n == 0 && return [Int[]]
            [[k; p] for k in min(n, top):-1:1 for p in partitions(n - k, k)]
        end
        for t in BOSE_T
            tr6 = Trap(6, t)
            w = map(partitions(6)) do p
                prod(tr6.q[k] / k for k in p) / prod(factorial(count(==(k), p)) for k in unique(p))
            end
            @test sum(w .* [count(==(1), p) for p in partitions(6)]) / sum(w) / 6 ≈ tr6.fixed
            @test sum(w .* [sum(k / tr6.q[k] for k in p) for p in partitions(6)]) / sum(w) / 6 ≈ tr6.ground
        end
        # The sampler's means and those of the exact marginals agree with the recursion.
        trap = Trap(8, 1.0)
        r = map(1:3000) do k
            s = snapshot(trap, Xoshiro(k))
            L = bose_logweights(trap, s.x)
            P = exact_marginals(exp.(L))
            (s.fixed, s.ground, tr(P) / 8, condensate(trap, s.x, L, P))
        end
        for (i, truth) in enumerate((trap.fixed, trap.ground, trap.fixed, trap.ground))
            y = getindex.(r, i)
            @test abs(mean(y) - truth) < 4std(y) / sqrt(length(y))
        end
        # The inequality of amendment 1: |mean bias| ≤ mean T, for Sinkhorn at N = 12.
        small = Trap(12, 1.0)
        d = map(1:60) do k
            L = bose_logweights(small, snapshot(small, Xoshiro(k)).x)
            Q = scale(L).Q
            P = exact_marginals(Q)
            (tr(Q .- P) / 12, tv(Q, P))
        end
        @test abs(mean(first.(d))) <= mean(last.(d)) && all(x -> abs(x[1]) <= x[2] + 1e-14, d)
    end

    @testset "decisions" begin
        # Synthetic scores: T depends on H, and on G with strength g.
        function table(rng, families, sizes, m; g)
            family = [f for f in families for _ in sizes for _ in 1:m]
            n = [s for _ in families for s in sizes for _ in 1:m]
            N = length(n)
            H, top, z = 2 .* rand(rng, N), rand(rng, N), randn(rng, N)
            SB, G = exp.(-3 .+ randn(rng, N)), exp.(-3 .+ z)
            T = exp.(-4 .+ 0.8 .* H .+ g .* z .+ 0.5 .* randn(rng, N))
            return (; family, n, T, H, top, SB, G)
        end
        rng = Xoshiro(6)
        make(g) = (table(rng, TUNING_FAMILIES, TUNING_SIZES, N_TUNING; g), table(rng, FAMILIES, TEST_SIZES, N_TEST; g))
        tuning, test = make(1.0)
        a = decision1(tuning, test; nboot = 500)
        @test a.verdict === :supported && a.gain > 60 && a.lo <= a.gain <= a.hi
        @test decision2(a.full, tuning, test).verdict === :usable
        s = decision1(shuffled(tuning, rng), shuffled(test, rng); nboot = 500)
        @test s.verdict === :not_established && s.gain < 2
        tuning, test = make(0.0)
        a = decision1(tuning, test; nboot = 500)
        @test a.verdict === :not_established && abs(a.gain) < 5
        @test decision2(a.full, tuning, merge(test, (; T = fill(0.01, length(test.T))))).verdict === :not_testable
        @test 0.8 < smearing(a.full, tuning) < 1.6

        @test normal_quantile(0.975) ≈ 1.959964 atol = 1e-5
        # Decision 3: a bias of 0.05 contradicts a warning of 0.02, not one of 0.08.
        c = 0.5 .+ 0.1 .* randn(rng, 2000)
        y = c .+ 0.05 .+ 0.02 .* randn(rng, 2000)
        @test bias_against_warning(y, c, 0.5, fill(0.02, 2000)).contradicted
        @test !bias_against_warning(y, c, 0.5, fill(0.08, 2000)).contradicted
        @test bias_against_warning(y, c, 0.5, fill(0.08, 2000)).bias ≈ 0.05 atol = 0.003
        @test bias_against_warning(1 .- y, 1 .- c, 0.5, fill(0.02, 2000)).contradicted      # either sign
    end
end
