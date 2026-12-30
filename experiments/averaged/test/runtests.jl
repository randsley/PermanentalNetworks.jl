# julia --project=experiments -t auto experiments/averaged/test/runtests.jl
#
# No error of the average, of corrected Sinkhorn or of γ = 0.75 or 0.9 on the new kinds of matrices is shown or
# tested here: the protocol keeps them unseen until the main run.
using PermanentalNetworks, Random, Test
include("../include.jl")
BLAS.set_num_threads(1)

const CHECKS = 40                            # matrices for each check on drawn matrices

# Every permutation of 1:n.
function permutations(n)
    n == 0 && return [Int[]]
    [[p[1:k-1]; n; p[k:end]] for p in permutations(n - 1) for k in 1:n]
end
function enumerated(W)
    n = size(W, 1)
    P = zeros(n, n)
    for p in permutations(n)
        w = prod(W[i, p[i]] for i in 1:n)
        foreach(i -> P[i, p[i]] += w, 1:n)
    end
    return P ./ sum(view(P, 1, :))
end

@testset "averaged marginals" begin
    @testset "bands" begin
        rng = Xoshiro(1)
        band(n, w) = [abs(i - j) <= w ? exp(2randn(rng)) : 0.0 for i in 1:n, j in 1:n]
        for n in 1:7, w in (0, 1, 2, 4)
            W = band(n, w)
            @test band_marginals(W, w) ≈ enumerated(W) rtol = 1e-12
        end
        for n in (8, 12, 16), w in (1, 4, 6)
            W = scale(log.(band(n, w))).Q
            P, R = band_marginals(W, w), exact_marginals(W)
            @test P ≈ R rtol = 1e-12
            @test all(i -> isapprox(P[i], R[i]; rtol = 1e-9), eachindex(P))          # small entries too
        end
        P = band_marginals(band(100, 4))
        @test sum_error(P) < 1e-11 && all(>=(0), P)
        # Half-width 1: per is a Fibonacci number, and an entry off the diagonal is one swap.
        fib = [1, 1]
        while length(fib) < 40
            push!(fib, fib[end] + fib[end-1])
        end
        T = [abs(i - j) <= 1 ? 1.0 : 0.0 for i in 1:30, j in 1:30]
        P = band_marginals(T, 1)
        @test all(i -> isapprox(P[i, i+1], fib[i] * fib[30-i] / fib[31]; rtol = 1e-12), 1:29)
        @test_throws ArgumentError band_marginals(ones(7, 7), 2)
        @test_throws ArgumentError band_marginals([0.0 1 0; 0 0 1; 0 0 0], 1)
        @test_throws DimensionMismatch band_marginals(ones(2, 3), 2)
    end

    @testset "networks" begin
        for n in (10, 20), s in 1:200
            rng = Xoshiro(s)
            A = random_network(n, rng)
            links = count(>(0), A)
            both = count(>(0), A .* A')
            @test 2n <= links <= 6n && all(iszero, A[diagind(A)]) && iseven(both)
        end
        shares(n) = [(A = random_network(n, Xoshiro(s)); count(>(0), A .* A') / count(>(0), A)) for s in 1:400]
        @test all(q -> abs(quantile(shares(20), q) - q) < 0.1, (0.1, 0.5, 0.9))
        # P agrees with the package's own exact marginals, and entries on no permutation are gone.
        for s in 1:CHECKS
            rng = Xoshiro(s)
            A = random_network(10, rng)
            λ = exp(log(0.1) + rand(rng) * log(100))
            m = draw_new(:networks, 10, s)
            @test m.β ≈ λ
            P = exact_marginals(scale(m.L).Q)
            @test P ≈ marginals(A; λ, method = :exact).P atol = 1e-10
            @test (P .> 0) == isfinite.(m.L)
        end
        A = random_network(20, Xoshiro(5))
        @test exact_marginals(scale(drop_unmatched(log.(I + 0.7A))).Q) ≈ marginals(A; λ = 0.7, method = :exact).P atol = 1e-10
    end

    @testset "tracking" begin
        # Against a sum over associations: each target takes one free detection, or is missed.
        function associations(W, m)
            d = size(W, 1) - m
            P, total = zeros(m, d + 1), 0.0
            function go(i, taken, w)
                if i > m
                    total += w
                    foreach(r -> P[r, taken[r]] += w, 1:m)
                    return
                end
                go(i + 1, [taken; d + 1], w * W[i, d+i])
                foreach(j -> j in taken || go(i + 1, [taken; j], w * W[i, j]), 1:d)
            end
            go(1, Int[], 1.0)
            return P ./ total
        end
        for n in (5, 8, 10), s in 1:5
            (; W, targets) = tracking_weights(n, Xoshiro(s))
            m, d = targets, n - targets
            P, R = exact_marginals(scale(log.(W)).Q), associations(W, m)
            @test P[1:m, 1:d] ≈ R[:, 1:d] atol = 1e-10
            @test [P[i, d+i] for i in 1:m] ≈ R[:, d+1] atol = 1e-10
        end
        t = [tracking_weights(20, Xoshiro(s)).targets for s in 1:200]
        @test extrema(t) == (8, 12)
    end

    @testset "drawn matrices" begin
        for (f, n) in CELLS
            a, b = draw_new(f, n, 3), draw_new(f, n, 4)
            @test a.L == draw_new(f, n, 3).L && a.L != b.L && size(a.L) == (n, n)
            for s in 1:(n == 100 ? 3 : 8)
                m = draw_new(f, n, s)
                @test !any(isnan, m.L) && maximum(m.L) < Inf
                Q = scale(m.L)
                @test Q.ok && sum_error(exact_new(f, Q.Q)) < 1e-9
            end
        end
        @test_throws ArgumentError draw_new(:gaussian, 10, 1)
        h = [(m = draw_new(:heavytails, 10, s); row_entropy(scale(m.L).Q) / log(10)) for s in 1:400]
        @test all(q -> abs(quantile(h, q) - q) < 0.12, (0.25, 0.5, 0.75))
        seeds = [averaged_seed(s, f, n, k) for s in keys(NEW_SPLITS) for (f, n) in CELLS for k in (1, 2, N_MAIN)]
        @test allunique(seeds) && minimum(seeds) > study_seed(:bosepilot, 14, 150, 2_000)
        @test_throws ArgumentError averaged_seed(:main, :gaussian, 10, 1)
    end

    @testset "Bethe with zeros" begin
        weights(f, n, k; split = :test) = (L = draw_new(f, n, averaged_seed(split, f, n, k)).L; s = scale(L); exp.(L .+ s.u .+ s.v'))
        compared = 0
        for f in (:networks, :tracking, :bands), k in 1:CHECKS
            W = weights(f, 20, k)
            r, p = bethe_with_zeros(W), bethe_permanent(W)
            @test r.status in (:fast, :split) && sum_error(r.P) <= BETHE_SUMS && r.gap <= BETHE_GAP && all(iszero, r.P[W .== 0])
            p.converged || continue
            compared += 1
            @test maximum(abs, r.P .- p.beliefs) < 1e-6
        end
        @test compared >= 110
        # Bands of the pilot's own seeds, where MatrixPermanents failed on 3 of 20.
        @test all(k -> bethe_with_zeros(weights(:bands, 100, k; split = :pilot)).status in (:fast, :split), 1:N_TRIAL)
        W = weights(:heavytails, 10, 1)
        @test bethe_with_zeros(W).P == bethe_marginals(W).P                              # without zeros nothing changes
    end

    @testset "the methods, on matrices of the earlier study" begin
        for f in FAMILIES
            L = draw_logweights(f, 8, 5).L
            a = all_methods(L)
            @test all(values(a.ok))
            @test a.P.average ≈ (a.P.bethe .+ a.P.corrected) ./ 2 && sum_error(a.P.average) < 1e-5
            P = exact_marginals(a.P.sinkhorn)
            @test tv(a.P.average, P) <= (tv(a.P.bethe, P) + tv(a.P.corrected, P)) / 2 + 1e-12
            @test maximum(abs, a.P.g90 .- fractional(L; γ = 0.9, tol = 1e-11, maxiter = 10_000).P) < 1e-6
        end
        # On 2 × 2 the odds are (U / V)^(1 / (2 (1 - γ))), U and V the weights of the two permutations.
        a = all_methods(log.([1 0.8; 1 1.0]))
        for (y, γ) in ((:sinkhorn, 0), (:halfway, 0.5), (:g75, 0.75), (:g90, 0.9))
            @test a.P[y][1, 2] / a.P[y][1, 1] ≈ 0.8^(1 / (2 * (1 - γ))) rtol = 1e-6
        end
    end

    # Fabricated errors: Bethe large on a share `pb` of the matrices, a method `y` on `p[y]`, small ones near `base[y]`.
    function fabricated(rng; pb, p, base, m = 1_000)
        T(share, level) = (rand(rng) < share ? 0.15 : level) + 0.01rand(rng)
        rows = Any[]
        for (f, n) in CELLS, k in 1:m
            t = Dict(y => T(get(p, y, pb), get(base, y, 0.02)) for y in COMPARED)
            push!(rows, merge((; family = f, n, H = rand(rng), sums = 0.0),
                              (; (Symbol(x, "_", y) => (x === :zeros ? 0 : t[y]) for y in COMPARED for x in PER_METHOD)...),
                              (; (Symbol("ok_", y) => true for y in COMPARED)...), (; (Symbol("sec_", y) => 1e-3 for y in COMPARED)...)))
        end
        return identity.(rows)
    end
    result(rows) = sprint(io -> averaged_report(rows; io, nboot = 400))
    ending(s) = match(r"== Outcome: (.*)", s)[1]

    @testset "decisions" begin
        rng = Xoshiro(9)
        # Both candidates safe; the average lower than its rival, and then not.
        s = result(fabricated(rng; pb = 0.1, p = Dict(:average => 0.02, :g90 => 0.02), base = Dict(:average => 0.015)))
        @test ending(s) == "propose the average as the default" && count("as it should be", s) == 2 && !occursin("CONTROL FAILED", s)
        s = result(fabricated(rng; pb = 0.1, p = Dict(:average => 0.02, :g90 => 0.02), base = Dict(:g90 => 0.015)))
        @test ending(s) == "propose γ = 0.9 as the default"
        # No gain; too few large errors.
        s = result(fabricated(rng; pb = 0.1, p = Dict{Symbol, Float64}(), base = Dict{Symbol, Float64}()))
        @test ending(s) == "no new default; average: no change; γ = 0.9: no change"
        s = result(fabricated(rng; pb = 0.003, p = Dict(:average => 0.0, :g90 => 0.0), base = Dict{Symbol, Float64}()))
        @test count("not_testable", s) == 4 && startswith(ending(s), "no new default")
        # Safer, at a price.
        s = result(fabricated(rng; pb = 0.1, p = Dict(:average => 0.01, :g90 => 0.01), base = Dict(:average => 0.05, :g90 => 0.05)))
        @test count("with its price stated", ending(s)) == 2

        t = (; bethe = [fill(0.2, 60); fill(0.01, 940)], average = [fill(0.09, 60); fill(0.01, 940)])
        d = safer([t, t], :average; nboot = 200)
        @test d.verdict === :pass && d.count == 120 && d.bethe ≈ 0.06 && d.share == 0 && d.estimate ≈ -0.06
        @test safer([t, t], :average; failed = [1], nboot = 200).verdict === :failures
        half = (; t.bethe, average = [fill(0.2, 31); fill(0.09, 29); fill(0.01, 940)])
        @test safer([half], :average; nboot = 200).verdict === :fail                     # 31 of 60 is over half
        # The bound, not the mean, must be below the price, and in every cell.
        x = 0.01 .* randn(rng, 1000)
        y = (; bethe = zeros(1000), average = x .- mean(x) .+ 0.0048)
        @test no_price([y], :average).verdict === :fail && no_price([y], :average).means[1] ≈ 0.0048
        @test no_price([y], :average).bounds[1] ≈ 0.0048 + 1.645 * std(x) / sqrt(1000) atol = 1e-4
        ok = (; bethe = zeros(1000), average = fill(0.004, 1000))
        @test no_price([ok], :average).verdict === :pass && no_price([ok, y], :average).verdict === :fail
        one_large = (; bethe = [0.098; zeros(999)], average = [0.102; zeros(999)])
        @test no_price([one_large], :average).verdict === :pass && still_so(one_large, :average).verdict === :fail

        pass, bad = (:pass, :pass, :pass), (:pass, :pass, :fail)
        @test outcome_of(pass, pass, true) == "propose the average as the default"
        @test outcome_of(bad, pass, true) == outcome_of(pass, pass, false) == "propose γ = 0.9 as the default"
        @test outcome_of(pass, bad, false) == "no new default; average: offer as an option; γ = 0.9: offer as an option, for n up to about 20"
    end

    @testset "failures" begin
        rows = fabricated(Xoshiro(3); pb = 0.1, p = Dict(:average => 0.01, :g90 => 0.01), base = Dict(:average => 0.015))
        fail(r, y) = merge(r, NamedTuple{(Symbol("ok_", y),)}((false,)))
        i = findall(r -> r.family === :tracking && r.n == 20, rows)
        few = copy(rows)
        few[i[1:20]] = fail.(few[i[1:20]], :g90)
        @test isempty(too_many(few, :g90, DECIDING)) && length(error_table(few)[6][2].bethe) == 980
        few[i[21]] = fail(few[i[21]], :g90)
        @test too_many(few, :g90, DECIDING) == [(:tracking, 20)] && isempty(too_many(few, :average, DECIDING))
        s = result(few)
        @test ending(s) == "propose the average as the default" && count(": failures", s) == 1
        few[i[1:21]] = fail.(few[i[1:21]], :bethe)                                       # Bethe is needed by both
        @test length(too_many(few, :average, DECIDING)) == length(too_many(few, :g90, DECIDING)) == 1
    end

    @testset "rows and files" begin
        rows = averaged_rows(:test, ((:networks, 10), (:tracking, 10)), 2)
        r = rows[1]
        @test r.seed == averaged_seed(:test, :networks, 10, 1) && r.sums < 1e-10
        @test r.ok_average == (r.ok_bethe && r.ok_corrected)
        file = tempname()
        write_rows(file, rows, ["a header"])
        back = read_rows(file)
        @test length(back) == 4 && keys(back[1]) == keys(r) && back[1].T_bethe == r.T_bethe && back[3].family === :tracking
    end
end
