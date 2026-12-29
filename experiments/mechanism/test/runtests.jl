# julia --project=experiments -t auto experiments/mechanism/test/runtests.jl [units | rehearsal]
#
# The experiment's code on inputs whose answer is known. Uses no network of the experiment.

using Test
include("../include.jl")

const PART = isempty(ARGS) ? "all" : only(ARGS)
PART in ("all", "units", "rehearsal") || error("no such part: $PART")

@testset "mechanism experiment" begin

if PART != "rehearsal"

@testset "seeds" begin
    new = [mech_seed(sp, n, k) for n in SIZES for (sp, m) in ((:train, 10_000), (:test, 10_000), (:pilot, 1_000)) for k in 1:m]
    old = [set_seed(sp, n, k) for n in SIZES for sp in keys(SEED_OFFSET) for k in 1:10_000]
    @test allunique(new) && isdisjoint(new, old)
    s = strength.(mech_seed.(:train, 50, 1:800))
    @test all(x -> S_RANGE[1] <= x <= S_RANGE[2], s) && abs(mean(s) - 2.75) < 0.1
end

# Every simple directed cycle by brute force: vertex sets with their number of cyclic orders.
function all_cycles(A, len)
    n, found = size(A, 1), UInt128[]
    for code in 0:(n^len - 1)
        p = [(code ÷ n^(i - 1)) % n + 1 for i in 1:len]
        allunique(p) && p[1] == minimum(p) || continue
        all(A[p[i], p[mod1(i + 1, len)]] != 0 for i in 1:len) && push!(found, reduce(|, one(UInt128) .<< (p .- 1)))
    end
    return found
end

@testset "cycle and overlap counts against enumeration" begin
    rng = Xoshiro(1)
    for n in (6, 7), q in (0.3, 0.5)
        A = [Int(i != j && rand(rng) < q) for i in 1:n, j in 1:n]
        C, D = short_cycles(A), [len < 2 ? UInt128[] : all_cycles(A, len) for len in 1:6]
        @test all(sort(C[k]) == sort(D[k]) for k in 2:6)
        x = Dict(zip(FEATURES, Int.(features(A)[1:8])))
        merge!(x, Dict(zip(SHARED, Int.(features(A)[13:16]))))
        pairs(a, b) = count(a[i] & b[j] != 0 for i in eachindex(a) for j in eachindex(b) if a !== b || i < j)
        @test [x[:o22], x[:o23], x[:o24], x[:o33]] == [pairs(D[2], D[2]), pairs(D[2], D[3]), pairs(D[2], D[4]), pairs(D[3], D[3])]
        @test [x[:tr4], x[:tr5], x[:tr6]] == [tr(A^k) for k in 4:6]
        # log Zλ = c₂λ² + c₃λ³ + (c₄ − c₂/2 − o₂₂)λ⁴ + …, from the exact coefficients of Zλ.
        z = [Rational{BigInt}(coef) for coef in partition_polynomial(A)]
        @test z[1:3] == [1, 0, x[:c2]] && z[4] == x[:c3]
        @test z[5] - z[3]^2 // 2 == x[:c4] - x[:c2] // 2 - x[:o22]
    end
end

@testset "spectral shape and unevenness" begin
    ring = [Int(j == mod1(i + 1, 6)) for i in 1:6, j in 1:6]
    @test spectral_shape(ring) ≈ [1, 1 / 6, 1 / 6, 1]
    @test unevenness(short_cycles(ring)[6], 6) == 0
    pair = zeros(Int, 4, 4); pair[1, 2] = pair[2, 1] = 1
    @test unevenness(short_cycles(pair)[2], 4) ≈ 1                    # counts 1 1 0 0
    P = [0 1 1; 1 0 0; 0 1 0]
    v = [0.0, 0, 0] .+ 1; for _ in 1:500; v = P * v; v ./= norm(v); end
    w = [0.0, 0, 0] .+ 1; for _ in 1:500; w = P' * w; w ./= norm(w); end
    @test spectral_shape(P)[2:4] ≈ [sum(v .^ 4), sum(w .^ 4), dot(v, w)]
    A = matched_set(50, 1, 999_000_005).draws[1]
    @test bethe_density(A, 0.7).status === :ok
    @test signed_density(ring, 0.5) ≈ log(abs(1 - 0.5^6)) / 6         # a 6-cycle is an odd permutation
    @test signed_density([0 1; 1 0], 1.0) == -Inf
end

@testset "ridge with two penalties" begin
    rng = Xoshiro(2)
    set = repeat(1:40; inner = 5)
    X = centre(randn(rng, 200, 6), set)
    y = centre(X * [1, -1, 2, 0, 0, 0.5] .+ randn(rng, 200), set)
    group = [1, 1, 1, 2, 2, 2]
    b = ridge2(Sums(X, y), group, (0.1, 0.7))
    σ = sqrt.(vec(mean(abs2, X; dims = 1)))
    obj(c) = mean(abs2, y .- X * c) + sum([0.1, 0.1, 0.1, 0.7, 0.7, 0.7] .* (σ .* c) .^ 2)
    @test all(obj(b) <= obj(b .+ 0.01 .* randn(rng, 6)) for _ in 1:50)
    @test squared_error(Sums(X, y), b) ≈ sum(abs2, y .- X * b)
    @test ridge2(Sums(X, y), ones(Int, 6), (0.3,)) ≈ ridge(X, y, 0.3).β ./ ridge(X, y, 0.3).σ      # one penalty: as before
    fold = pool_folds(set, NFOLDS, 1)
    f = fit2(X, y, group, fold)                                          # against refitting fold by fold
    cv = sum(sum(abs2, y[fold .== k] .- X[fold .== k, :] * ridge2(Sums(X[fold .!= k, :], y[fold .!= k]), group, f.alphas))
             for k in 1:NFOLDS) / 200
    @test f.cv ≈ cv
    @test ridge2(Sums(hcat(X, zeros(200)), y), [group; 2], (0.1, 0.7)) ≈ [b; 0]
end

@testset "decision on equivalence" begin
    E(lo, hi) = equivalence((; lo, hi))
    @test E(-0.2, 1.9) === :equivalent && E(1.1, 1.9) === :small_gain && E(1.1, 2.5) === :exact_adds
    @test E(0.5, 2.5) === :inconclusive && E(-3, -1) === :equivalent
end

@testset "a nearly redundant predictor is not suppressed" begin
    # z is the comparator's combination plus a part of 0.1 % of its variance that drives y.
    rng = Xoshiro(3)
    set = repeat(1:400; inner = 5)
    X = centre(randn(rng, 2000, 10), set)
    e = centre(randn(rng, 2000), set)
    z = X * ones(10) .+ 0.1 .* e
    y = X * randn(rng, 10) .+ 0.5 .* e .+ centre(randn(rng, 2000), set)
    tr, te = set .<= 200, set .> 200
    B, Z = Block(X, fill(1, 10)), Block(reshape(z, :, 1), [1])
    r = nested(rows(B, tr), rows(Z, tr), y[tr], set[tr], rows(B, te), rows(Z, te), y[te], set[te]; nboot = 200)
    @test r.gain ≈ 20 atol = 4                                          # 0.25 / 1.25
    noise = Block(centre(randn(rng, 2000, 1), set), [1])
    r0 = nested(rows(B, tr), rows(noise, tr), y[tr], set[tr], rows(B, te), rows(noise, te), y[te], set[te]; nboot = 200)
    @test abs(r0.gain) < 1
end

@testset "boosted trees" begin
    rng = Xoshiro(4)
    set = repeat(1:400; inner = 5)
    X = randn(rng, 2000, 4)
    y = centre(2 .* (X[:, 1] .> 0) .* X[:, 2] .+ 0.3 .* randn(rng, 2000), set)
    tr, te = set .<= 300, set .> 300
    f, m = boosted(X[tr, :], y[tr], set[tr], X[te, :], set[te]; ntrees = 150)
    @test 1 - sum(abs2, y[te] .- f) / sum(abs2, y[te]) > 0.8            # a linear model cannot
    t = grow_tree(UInt8.(repeat([1, 2]; inner = 50)[:, :]), repeat([0.0, 1.0]; inner = 50); depth = 1, minleaf = 20)
    @test t.feature[1] == 1 && t.value[2:3] == [0, 1]
end

end

if PART != "units"
@testset "rehearsal of the run and report" begin
    stem, cut = joinpath(mktempdir(), "whole"), joinpath(mktempdir(), "cut")
    kw = (; sizes = (20, 22), ntrain = (16, 12), ntest = (12, 12), nruns = 200, nsamples = 500, nmarginal = 100)
    quiet(f) = redirect_stdout(f, devnull)
    quiet(() -> mech_run(stem, ["Package" => "one"]; kw...))
    file = "$cut-n20-train.csv"
    quiet(() -> append_mech(file, 20, :train, 4; nruns = 200, nsamples = 500, nmarginal = 100))
    text = read(file, String)
    write(file, text[1:(end - 500)])                                    # interrupted within a row
    quiet(() -> mech_run(cut, ["Package" => "one"]; kw...))
    bare(f) = [Base.split(l, ",")[1:(end - length(M_TIMES))] for l in readlines(f)]
    for part in ("n20-train", "n20-test", "n22-train", "n22-test")
        @test bare("$stem-$part.csv") == bare("$cut-$part.csv")
    end
    @test_throws "other revisions" quiet(() -> mech_run(cut, ["Package" => "two"]; kw...))
    t = read_table("$stem-n20-train.csv")
    d, base = mech_data(t), mech_data(t; base = true)
    @test length(d.set) == 80 && length(base.set) == 16 && all(isfinite, d.occupancy) && all(isnan, base.occupancy)
    A = matched_set(20, 3, mech_seed(:train, 20, 3)).draws[2]           # a saved row, recomputed
    i = findfirst(t["set"] .== string(mech_seed(:train, 20, 3)) .&& t["network"] .== "2")
    λ = num(t, "lambda")[i]
    @test num(t, "z")[i] ≈ logpartition(A; λ).logZ / 20 rtol = 1e-3
    @test num(t, "occupancy")[i] ≈ occupancy(marginals(A; λ)) / 20 rtol = 3e-2
    @test size(ladder(d).X, 2) == 176 && ladder(d, :C1).group == ones(Int, 44)
    @test maximum(abs, centre(ladder(d).X, d.set) .- ladder(d).X) < 1e-6 * maximum(abs, ladder(d).X)
    r = quiet(() -> mech_report(stem; sizes = (20, 22), nboot = 50, nperm = 4, ntrees = 10))
    s = read_table("$stem-summary.csv")
    @test length(s["analysis"]) == 25 && all(isfinite, num(s, "gain"))
    t["bethe_status"][2] = "failed"
    @test_throws "bethe_status is failed" mech_data(t)
end

end

end
