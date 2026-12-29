# Run after `using ExchangeClearing` (inside the "ExchangeClearing extension" testset).
let EC = Base.require(Base.PkgId(Base.UUID("98167824-c036-4a36-8f7d-650ae2956a16"), "ExchangeClearing"))
    rng = Xoshiro(67)
    for trial in 1:10
        n = rand(rng, 3:7)
        A = Int.(rand_digraph(rng, n; p = 0.45) .> 0)
        pool = ExchangePool(A; pair_ids = ["p$i" for i in 1:n])
        # λ → ∞ against ExchangeClearing's enumeration of maximum clearings.
        for cap in (2, 3, nothing)
            mc = Base.invokelatest(EC.maximum_clearings, pool; maxcycle = cap)
            share = [count(cl -> !any(i in c for c in cl), mc.clearings) / length(mc.clearings)
                     for i in 1:n]
            p = cap === nothing ?
                unmatched_probability(pool; λ = 10^6, method = :exact) :
                capped_ensemble(pool; λ = 1e6, maxcycle = cap).unmatched
            @test p ≈ share atol = 1e-4
        end
        c = Base.invokelatest(EC.optimal_clearing, pool; maxcycle = 3)
        @test c.optimal && c.cycles == Base.invokelatest(EC.optimal_clearing, A; maxcycle = 3).cycles
        cmp = Base.invokelatest(clearing_comparison, pool; λ = 1, maxcycle = 3, capped = true)
        @test length(cmp.rows) == n
        @test [r.matched for r in cmp.rows] == c.matched
        @test [r.pair_id for r in cmp.rows] == pool.pair_ids
        @test [r.unmatched_probability for r in cmp.rows] ≈ unmatched_probability(pool; λ = 1)
        @test [r.unmatched_probability_capped for r in cmp.rows] ≈
              capped_ensemble(pool; λ = 1, maxcycle = 3).unmatched
        bymatrix = Base.invokelatest(clearing_comparison, A; λ = 1, maxcycle = 3)
        @test [r.unmatched_probability for r in bymatrix.rows] == [r.unmatched_probability for r in cmp.rows]
        sampled(s) = Base.invokelatest(clearing_comparison, pool; λ = 1, maxcycle = 3,
                                       marginal_options = (; method = :sis, nsamples = 100, seed = s))
        @test sampled(3).ensemble.P == sampled(3).ensemble.P && !sampled(3).ensemble.exact
        nocap = Base.invokelatest(clearing_comparison, pool; λ = 1, maxcycle = 3)
        @test nocap.capped === nothing && all(r -> isnan(r.unmatched_probability_capped), nocap.rows)
    end
end
