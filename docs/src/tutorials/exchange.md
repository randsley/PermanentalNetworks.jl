# Exchange pools

In a kidney exchange, patients whose own donor is incompatible swap donors in cycles.
Vertex ``i`` is a patient–donor pair, and ``i → j`` means the donor of ``i`` can give to
the patient of ``j``. A set of disjoint cycles is then a feasible set of exchanges, which
is exactly a configuration of the ensemble. The same model describes barter and credit
rings.

!!! warning "Not a clinical tool"
    The probabilities below describe a mathematical ensemble. They are not the chance
    that a patient receives a transplant, nor a priority between patients.

## A pool with a tie

Pair 2 can swap with pair 1 or with pair 3, but not both:

```jldoctest exchange
julia> using PermanentalNetworks, ExchangeClearing

julia> pool = ExchangePool([0 1 0; 1 0 1; 0 1 0]; pair_ids = ["a", "b", "c"])
ExchangePool(3 pairs, 4 compatibilities)
```

[ExchangeClearing.jl](https://github.com/randsley/ExchangeClearing.jl) finds an optimal
clearing, one that matches as many pairs as possible. There are two, and a solver returns
just one of them:

```jldoctest exchange
julia> maximum_clearings(pool; maxcycle = 3).clearings
2-element Vector{Vector{Vector{Int64}}}:
 [[1, 2]]
 [[2, 3]]
```

A single clearing would report `a` as matched and `c` as unmatched, or the reverse,
although the pool treats them alike. [`unmatched_probability`](@ref) keeps the symmetry:

```jldoctest exchange
julia> unmatched_probability(pool; λ = 1) ≈ [2, 1, 2] / 3
true

julia> round.(unmatched_probability(pool; λ = 1000); digits = 3)
3-element Vector{Float64}:
 0.5
 0.0
 0.5
```

As ``λ → ∞``, with 0/1 compatibilities, the probability tends to the share of maximum
clearings that leave the pair out. Smaller ``λ`` also gives weight to smaller clearings.

## Capping the cycle length

Operations in a cycle are usually simultaneous, so programmes cap its length, often at 3.
The ensemble above has no cap. [`capped_ensemble`](@ref) applies one, exactly, for pools
of up to 25 pairs:

```jldoctest exchange
julia> D = ExchangePool([0 1 0 0; 1 0 1 0; 0 0 0 1; 0 1 0 0]);   # 1↔2 and 2→3→4→2

julia> capped_ensemble(D; λ = 1, maxcycle = 3).unmatched ≈ [2, 1, 2, 2] / 3
true

julia> capped_ensemble(D; λ = 1, maxcycle = 2).unmatched
4-element Vector{Float64}:
 0.5
 0.5
 1.0
 1.0
```

With a cap of 2 the 3-cycle is gone, and pairs 3 and 4 can never be matched.
[`relaxation_gap`](@ref) measures how much a cap changes the ensemble. `exp(-gap)` is the
probability, without a cap, that no cycle exceeds it:

```jldoctest exchange
julia> exp(-relaxation_gap(D; λ = 1, maxcycle = 2).gap) ≈ 2/3
true

julia> isapprox(relaxation_gap(D; λ = 1, maxcycle = 3).gap, 0; atol = 1e-12)
true
```

If the gap at your cap is small, the uncapped ensemble, which scales to larger pools, is
a fair stand-in.

## A synthetic pool

`saidman_pool` draws a pool with the blood types, sensitisation and crossmatch
probabilities of Saidman et al. (2006), with no real patients involved:

```@example exchange
using PermanentalNetworks, ExchangeClearing
p = saidman_pool(16; seed = 1)
pool = ExchangePool(p.compat; pair_ids = p.pair_ids)
```

[`clearing_comparison`](@ref) sets the unmatched probability of each pair, without and
with the cap, beside the optimal clearing:

```@example exchange
t = clearing_comparison(pool; λ = 1, maxcycle = 3, capped = true)
println("pair  uncapped  capped  matched")
for r in t.rows
    println(rpad(r.pair_id, 6), rpad(round(r.unmatched_probability; digits = 2), 10),
            rpad(round(r.unmatched_probability_capped; digits = 2), 8), r.matched)
end
```

Reading the table:

* An uncapped probability of 1 means the pair is on no cycle at all. No clearing can
  match it. If only the capped one is 1, its cycles are all longer than the cap.
* An unmatched pair whose probability is well below 1 lies on some cycle. The clearing
  left it out because of competition, and possibly only because of a tie.

Counting over every maximum clearing separates those two cases:

```@example exchange
mc = maximum_clearings(pool; maxcycle = 3)
out = [count(c -> !any(cyc -> i in cyc, c), mc.clearings) for i in 1:16]
[(pair = pool.pair_ids[i], left_out = "$(out[i]) of $(length(mc.clearings))")
 for i in 1:16 if t.rows[i].unmatched_probability < 1]
```

A pair left out of only some of them is unmatched by a tie-break, not by necessity.

## Limits

* Exchanges are cycles only. Chains started by a non-directed donor are out of scope, and
  [`ExchangePool`](@ref) refuses them.
* The comparison describes one pool. Over many synthetic pools, these probabilities do
  help predict who stays unmatched, beyond blood type, sensitisation, degrees and short
  cycles: see [the experiment](../experiments/exchange.md) and its limits.
