@testset "Exchange pools" begin

@testset "ExchangePool" begin
    @test_throws "out of scope" ExchangePool([0 1; 1 0]; nondirected = [1, 2])
    @test_throws "self-loop" ExchangePool([1 0; 0 0])
    @test_throws "2 entries for 3 pairs" ExchangePool(zeros(Int, 3, 3); pair_ids = [1, 2])
    @test_throws "unique" ExchangePool(zeros(Int, 2, 2); pair_ids = [1, 1])
    @test_throws "attribute blood" ExchangePool(zeros(Int, 2, 2); attributes = (blood = ['O'],))
    @test ExchangePool([0 1; 1 0]; nondirected = Int[]).pair_ids == 1:2
    @test_throws "needs ExchangeClearing.jl" clearing_comparison(ExchangePool([0 1; 1 0]); λ = 1, maxcycle = 2)
end

@testset "uncapped ensemble" begin
    rng = Xoshiro(61)
    A = rand_digraph(rng, 7; p = 0.4)
    pool = ExchangePool(A)
    m = exchange_ensemble(pool; λ = 0.7, method = :exact)
    @test m.P ≈ marginals(A; λ = 0.7, method = :exact).P
    @test unmatched_probability(pool; λ = 0.7, method = :exact) ≈ [m.P[i, i] for i in 1:7]
end

@testset "capped ensemble against enumeration" begin
    rng = Xoshiro(62)
    for trial in 1:25
        n = rand(rng, 2:7)
        A = trial % 2 == 0 ? rand_digraph(rng, n; p = 0.5) : rand_digraph_float(rng, n; p = 0.5)
        λ = rand(rng, (0.3, 1.0, 2.5))
        for cap in 2:n
            r = capped_ensemble(A; λ, maxcycle = cap)
            lz, idle = ref_capped(A, λ, cap)
            @test r.logZ ≈ lz atol = 1e-12
            @test r.unmatched ≈ idle atol = 1e-12
        end
    end
    @test capped_ensemble([0 1; 1 0]; λ = 0, maxcycle = 2).unmatched == [1.0, 1.0]
    @test_throws "maxpairs" capped_ensemble(zeros(Int, 26, 26); λ = 1, maxcycle = 2)
    @test_throws "at least 2" capped_ensemble([0 1; 1 0]; λ = 1, maxcycle = 1)
    @test_throws "subsets of pairs" capped_ensemble(ones(Int, 12, 12) - I; λ = 1, maxcycle = 3,
                                                   maxstates = 10)
end

@testset "maxcycle = n is the uncapped ensemble" begin
    rng = Xoshiro(63)
    for trial in 1:15
        n = rand(rng, 3:12)
        A = rand_digraph_float(rng, n; p = 0.35)
        λ = rand(rng, (0.5, 1.0, 3.0))
        r = capped_ensemble(A; λ, maxcycle = n)
        m = marginals(A; λ, method = :exact)
        @test r.logZ ≈ m.logZ rtol = 1e-10
        @test r.unmatched ≈ [m.P[i, i] for i in 1:n] atol = 1e-10
        @test capped_ensemble(A; λ, maxcycle = n + 5).logZ == r.logZ
    end
end

@testset "maxcycle = 2 is the matching partition function on reciprocated pairs" begin
    rng = Xoshiro(64)
    for trial in 1:15
        n = rand(rng, 3:12)
        A = rand_digraph(rng, n; p = 0.5)
        λ = rand(rng, (0.5, 1.0, 2.0))
        r = capped_ensemble(A; λ, maxcycle = 2)
        W = A .* transpose(A)                       # 2-cycle i ↔ j weighs λ² AᵢⱼAⱼᵢ
        mp = matching_partition(W; λ = λ^2, method = :exact)
        @test r.logZ ≈ mp.logZ rtol = 1e-10
        @test r.unmatched ≈ [mp.P[i, i] for i in 1:n] atol = 1e-10
    end
end

@testset "λ → ∞: share of maximum clearings" begin
    rng = Xoshiro(65)
    for trial in 1:15
        n = rand(rng, 3:7)
        A = Int.(rand_digraph(rng, n; p = 0.45) .> 0)
        # Uncapped, exactly (integer arithmetic) at a large λ.
        p = unmatched_probability(ExchangePool(A); λ = 10^6, method = :exact)
        @test p ≈ ref_maxclearing_share(A, n) atol = 1e-4
        for cap in 2:3
            @test capped_ensemble(A; λ = 1e6, maxcycle = cap).unmatched ≈
                  ref_maxclearing_share(A, cap) atol = 1e-4
        end
    end
end

@testset "relaxation_gap" begin
    rng = Xoshiro(66)
    for trial in 1:10
        A = rand_digraph(rng, 8; p = 0.4)
        r = relaxation_gap(ExchangePool(A); λ = 1.2, maxcycle = 3)
        @test r.gap >= -1e-12
        @test r.gap ≈ logpartition(A; λ = 1.2, method = :exact).logZ -
                      capped_ensemble(A; λ = 1.2, maxcycle = 3).logZ
        @test r.change ≈ r.unmatched_capped - r.unmatched_uncapped
        @test relaxation_gap(A; λ = 1.2, maxcycle = 8).gap ≈ 0 atol = 1e-10
    end
end

end
