# julia --project=experiments experiments/exchange/test/runtests.jl
#
# The experiment's code on inputs whose answer is known. Uses no pool of the experiment.

using Test
include("../settings.jl")
include("../pools.jl")
include("../stats.jl")
include("../data.jl")
include("../analysis.jl")

@testset "exchange experiment" begin

@testset "settings: seed ranges are disjoint" begin
    s = [pool_seed(sp, n, k) for n in SIZES
         for (sp, m) in ((:train, NTRAIN), (:test, NTEST), (:pilot, NPILOT)) for k in 1:m]
    r = [relabel_seed(x, j) for x in s for j in 1:maximum(values(NRELABEL))]
    @test allunique([s; r])
end

@testset "pools: counts, outcome and pᵢᵢ" begin
    D = [0 1 0 0; 1 0 1 0; 0 0 0 1; 0 1 0 0]              # 1↔2 and 2→3→4→2
    @test cycle_counts(D, 3) == [0 1 0; 0 1 1; 0 0 1; 0 0 1]
    A = saidman_pool(30; seed = 7).compat
    c = cycle_counts(A, 3)
    @test c[:, 2] == [(A^2)[i, i] for i in 1:30]          # closed walks of length 2 and 3
    @test c[:, 3] == [(A^3)[i, i] for i in 1:30]          # are simple cycles
    # A unique optimum is found under every order and returned in the original one.
    for seed in 1:10
        @test unmatched_relabelled(D, 3; seed) == [true, false, false, false]
        @test unmatched_relabelled(D, 2; seed) == [false, false, true, true]
    end
    # A tie is broken both ways: 1↔2 or 2↔3.
    P = [0 1 0; 1 0 1; 0 1 0]
    outs = Set(unmatched_relabelled(P, 3; seed) for seed in 1:40)
    @test outs == Set([[true, false, false], [false, false, true]])
    # P: mean out-degree 4/3, so κ = 4/3 is λ = 1.
    r = idle_probability(P, 4 / 3; seed = 1)
    @test r.λ ≈ 1 && r.p ≈ [2, 1, 2] / 3 && r.maxstderr == 0
    @test_throws ArgumentError idle_probability(zeros(Int, 3, 3), 1.0; seed = 1)
end

@testset "ridge logistic regression" begin
    # Intercept only: the fitted probability is the mean, whatever the penalty.
    y = [1.0, 1, 1, 0]
    @test ridge_logistic(ones(4, 1), y, 1.0) ≈ [log(3)]
    # One indicator, almost no penalty: the two groups' log odds (3/4 and 1/4).
    X = [ones(8) [zeros(4); ones(4)]]
    @test ridge_logistic(X, [1.0, 1, 1, 0, 1, 0, 0, 0], 1e-10) ≈ [log(3), -2log(3)] atol = 1e-6
    # The gradient vanishes at the solution, with separable data too.
    rng = Xoshiro(1)
    X = [ones(200) randn(rng, 200, 3)]
    ysep = Float64.(X[:, 2] .> 0)
    β = ridge_logistic(X, ysep, 1e-3)
    s = 1 ./ (1 .+ exp.(-X * β))
    @test maximum(abs, X' * (s .- ysep) ./ 200 .+ 1e-3 .* [0; β[2:end]]) < 1e-8
    # Known coefficients are recovered.
    X = [ones(40_000) randn(rng, 40_000, 2)]
    b = [-0.5, 1.0, -2.0]
    y = Float64.(rand(rng, 40_000) .< 1 ./ (1 .+ exp.(-X * b)))
    @test ridge_logistic(X, y, 1e-8) ≈ b atol = 0.08
    # A fractional outcome equals the same rows split into 0s and 1s.
    X1 = [ones(3) [0.0, 1, 2]]
    X2 = repeat(X1; inner = (4, 1))
    @test ridge_logistic(X1, [0.25, 0.5, 0.75], 0.1) ≈
          ridge_logistic(X2, [1.0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0], 0.1)
    @test_throws ArgumentError ridge_logistic(X1, ones(3), 0.1)
    @test logloss(800.0, 0.0) == 800 && logloss(-800.0, 1.0) == 800    # no overflow
end

@testset "preprocessing uses the training rows only" begin
    rng = Xoshiro(2)
    F = Predictors(rand(rng, 0.0:1.0, 50, 2), randn(rng, 50, 3); E = randn(rng, 50, 1), nonlinear = true)
    X = design(F, 1:30)(F, 1:30)
    @test size(X, 2) == 1 + 2 + 3 + 6 + 1                   # 6 squares and products
    @test all(abs.(mean(X[:, 4:end]; dims = 1)) .< 1e-10)
    @test all(isapprox.(std(X[:, 4:end]; dims = 1, corrected = false), 1))
    G = Predictors(copy(F.D), copy(F.C), copy(F.E), true)
    G.C[31:end, :] .*= 100; G.E[31:end, :] .+= 7            # held-out rows changed
    @test design(G, 1:30)(G, 1:30) == X
    @test all(isfinite, design(Predictors(F.D, ones(50, 1)), 1:30)(Predictors(F.D, ones(50, 1)), 1:50))
end

@testset "folds and permutations respect pools" begin
    pool = repeat(1:23; inner = 4)
    f = pool_folds(pool, 10, 1)
    @test all(allequal(f[pool .== p]) for p in 1:23) && sort(unique(f)) == 1:10
    @test f == pool_folds(pool, 10, 1)
    @test_throws ArgumentError pool_folds(pool, 24, 1)
    x = randn(Xoshiro(3), length(pool))
    z = shuffle_within(x, pool, Xoshiro(4))
    @test z != x && all(sort(z[pool .== p]) == sort(x[pool .== p]) for p in 1:23)
end

@testset "bootstrap" begin
    pool = repeat(1:50; inner = 3)
    l = rand(Xoshiro(5), 150) .+ 0.1
    r = paired_bootstrap(l, l, pool, 500, 1)
    @test r.gain == r.lo == r.hi == 0
    r = paired_bootstrap(l, 0.9l, pool, 500, 1)             # exactly 10 % in every pool
    @test r.gain ≈ r.lo ≈ r.hi ≈ 10
    # Unequal pools: pairs weighted, gain 100(1+9−(0+9))/10; pools weighted, (1+3−(0+3))/4.
    b, t, p = [1.0, 3, 3, 3], [0.0, 3, 3, 3], [1, 2, 2, 2]
    @test paired_bootstrap(b, t, p, 10, 1).gain ≈ 10
    @test paired_bootstrap(b, t, p, 10, 1; equalpools = true).gain ≈ 25
    # Coverage: losses with a shared pool effect; the true gain is 5 %.
    rng = Xoshiro(6)
    hits = count(1:400) do s
        u = repeat(randexp(rng, 100); inner = 10)
        lb = u .+ randexp(rng, 1000)                         # mean 2
        lt = lb .- 0.1 .+ repeat(0.5 .* randn(rng, 100); inner = 10)
        q = paired_bootstrap(lb, lt, repeat(1:100; inner = 10), 400, s)
        q.lo <= 5 <= q.hi
    end
    @test 0.91 <= hits / 400 <= 0.98
end

@testset "decision rule" begin
    v(gain, lo, hi) = verdict((; gain, lo, hi); mingain = 1.0)
    @test v(3, 1.5, 4) == :strong
    @test v(1.5, 0.5, 2) == :supported
    @test v(0.8, 0.5, 1.2) == :below_minimum
    @test v(1.5, -0.1, 3) == v(0, 0, 0) == :not_established
    @test v(-1, -2, -0.1) == :worse
end

# Simulated pairs in pools: outcome log odds = b·(2 local predictors) + e·(extra).
function simulate(rng, npools; e, extra)
    pool = repeat(1:npools; inner = 20)
    N = length(pool)
    C = randn(rng, N, 2) .+ repeat(randn(rng, npools, 2); inner = (20, 1))
    D = rand(rng, 0.0:1.0, N, 1)
    x = extra === :new ? randn(rng, N) : C[:, 1] .- C[:, 2] .+ 0.0
    η = 0.8 .* C[:, 1] .- 0.8 .* C[:, 2] .+ 0.5 .* D[:, 1] .+ e .* x
    return (; pool, D, C, x, y = Float64.(rand(rng, N) .< 1 ./ (1 .+ exp.(-η))))
end
function pipeline(tr, te; xtr = tr.x, xte = te.x, nboot = 1000)
    fold = pool_folds(tr.pool, 5, 1)
    alphas = 10.0 .^ (-5:2:-1)
    col(x) = reshape(x, :, 1)
    B = fit_and_score(Predictors(tr.D, tr.C), tr.y, fold, Predictors(te.D, te.C), te.y, alphas)
    T = fit_and_score(Predictors(tr.D, tr.C; E = col(xtr)), tr.y, fold,
                      Predictors(te.D, te.C; E = col(xte)), te.y, alphas)
    return paired_bootstrap(B.loss, T.loss, te.pool, nboot, 1)
end

@testset "whole pipeline on simulated data" begin
    rng = Xoshiro(7)
    # New information: found.
    tr, te = simulate(rng, 100; e = 1.0, extra = :new), simulate(rng, 100; e = 1.0, extra = :new)
    @test verdict(pipeline(tr, te); mingain = 1.0) === :strong
    # Its within-pool permutations carry none: no systematic gain.
    g = [pipeline(tr, te; xtr = shuffle_within(tr.x, tr.pool, Xoshiro(s)),
                  xte = shuffle_within(te.x, te.pool, Xoshiro(1000 + s)), nboot = 2).gain for s in 1:30]
    @test median(g) < 0.1 && count(>(0), g) / 30 <= 0.95
    # A predictor that only repeats local structure, and one that is pure noise: at most
    # rare false positives.
    for extra in (:copy, :new)
        v = [verdict(pipeline(simulate(rng, 60; e = 0.0, extra), simulate(rng, 60; e = 0.0, extra));
                     mingain = 1.0) for _ in 1:20]
        @test count(in((:supported, :strong)), v) <= 1
    end
end

@testset "generate and analyse, on scrambled outcomes" begin
    # Small pools with seeds outside the experiment's, their outcomes replaced by coin
    # flips: this checks that the steps fit together, and shows no result.
    dir = mktempdir()
    caps, nrel = (2, 3), 2
    rows, info = String[], String[]
    for (split, off) in ((:train, 0), (:test, 500)), k in 1:15
        r, i = pool_rows(12, split, 900_000_000 + off + k; caps, nrelabel = nrel, ceiling = true)
        append!(rows, r); push!(info, i)
    end
    file = joinpath(dir, "pairs.csv")
    write(file, join([pair_header(caps, nrel); rows], "\n") * "\n")
    t = read_table(file)
    @test length(t["pair"]) == 30 * 12 && length(info) == 30
    @test all(0 .<= num(t, "p_1") .<= 1) && Set(t["split"]) == Set(["train", "test"])
    A = saidman_pool(12; seed = 900_000_001).compat
    @test num(t, "cyc_3")[1:12] == cycle_counts(A, 3)[:, 3]
    @test num(t, "outdeg")[1:12] == vec(sum(A; dims = 2))
    @test all(num(t, "unmatched_3_1")[num(t, "cyc_2") .+ num(t, "cyc_3") .== 0] .== 1)
    # An interrupted run goes on to the same table, with nothing lost or repeated.
    seeds = 900_000_001:900_000_004
    kw = (; caps, nrelabel = nrel, ceiling = false, ks = 2)
    whole, cut = joinpath(dir, "whole"), joinpath(dir, "cut")
    redirect_stdout(devnull) do
        append_pools(whole, 12, :train, seeds; kw...)
        append_pools(cut, 12, :train, seeds[1:2]; kw...)
        open(io -> print(io, "train,900000003,1,O"), cut * "-n12-pairs.csv", "a")     # cut off
        open(io -> print(io, "train,900000003,1"), cut * "-n12-pools.csv", "a")
        append_pools(cut, 12, :train, seeds; kw...)
    end
    @test read(cut * "-n12-pairs.csv") == read(whole * "-n12-pairs.csv")
    @test read_table(cut * "-n12-pools.csv")["pool"] == string.(seeds)
    # A run goes on with other code only if that reproduces what is saved.
    @test length(reproduces(cut * "-n12", 12, :train; kw...)) == 3
    @test isempty(reproduces(cut * "-n12", 12, :train; kw..., ks = 1))
    @test isempty(reproduces(cut * "-none", 12, :train; kw...))
    w = read_table(whole * "-n12-pairs.csv")
    @test all(isnan, num(w, "p_1")) && num(w, "p_2") == num(t, "p_2")[1:48]           # only κ₂
    rng = Xoshiro(8)
    for c in ("unmatched_2_1", "unmatched_2_2", "unmatched_3_1", "unmatched_3_2", "ceiling_3")
        t[c] = string.(rand(rng, 0:1, length(t[c])))
    end
    s = sample(t, "train", 3)
    @test all(s.cyc .> 0) && s.y == s.ys[:, 1] && size(s.P) == (length(s.y), length(KAPPAS))
    k = choose_kappa(s; nfolds = 5)
    @test k in eachindex(KAPPAS)
    out = analyse(t, 3, k; nfolds = 5, nboot = 50, base = :A)
    @test isfinite(out.gain) && out.lo <= out.hi
    for kw in ((; base = :B), (; base = :B, nonlinear = true), (; base = :B, equalpools = true),
               (; base = :B, relabelled = true), (; base = :B, ceiling = true))
        @test isfinite(analyse(t, 3, k; nfolds = 5, nboot = 50, kw...).gain)
    end
    @test isfinite(analyse(t, 2, k; nfolds = 5, nboot = 50).gain)
    g = permutation_gains(t, 3, k; nperm = 4, nfolds = 5)
    @test length(g) == 4 && all(isfinite, g) && g == permutation_gains(t, 3, k; nperm = 4, nfolds = 5)
end

end
