# Exchange pools and their cycle-cover ensembles.

"""
    ExchangePool(compat; pair_ids = 1:n, attributes = (;), nondirected = nothing)

An exchange pool. Vertex `i` is an incompatible patient–donor pair (or a trader);
`compat[i, j] > 0` when the donor of `i` is compatible with the patient of `j`, with
that weight (see [`validate_adjacency`](@ref): square, finite, non-negative, zero
diagonal). `pair_ids` names the pairs; `attributes` is a `NamedTuple` of per-pair
vectors.

Non-directed donors (who start chains rather than closing cycles) are out of scope:
passing any in `nondirected` throws an `ArgumentError`. Every exchange here is a cycle.

The ensemble of a pool is the cycle-cover ensemble of `compat`: a configuration is a set
of vertex-disjoint exchange cycles, weighted by λ per matched pair and the product of
its compatibility weights. Its probabilities describe that ensemble; they are not
clinical priorities or the chance that a patient receives a transplant.

# Examples

```jldoctest
julia> ExchangePool([0 1; 1 0]; pair_ids = ["P1", "P2"])
ExchangePool(2 pairs, 2 compatibilities)

julia> ExchangePool([0 1; 1 0]; nondirected = [3])
ERROR: ArgumentError: non-directed donors (chains) are out of scope: every exchange here is a cycle among pairs; got 1 non-directed donor
[...]
```
"""
struct ExchangePool{T <: AbstractMatrix{<:Real}, I, A <: NamedTuple}
    compat::T
    pair_ids::I
    attributes::A

    function ExchangePool(compat::AbstractMatrix; pair_ids = nothing, attributes::NamedTuple = (;),
                          nondirected = nothing)
        if nondirected !== nothing && !isempty(nondirected)
            k = length(nondirected)
            throw(ArgumentError("non-directed donors (chains) are out of scope: every exchange " *
                                "here is a cycle among pairs; got $k non-directed donor$(k == 1 ? "" : "s")"))
        end
        validate_adjacency(compat)
        n = size(compat, 1)
        ids = pair_ids === nothing ? (1:n) : pair_ids
        length(ids) == n || throw(ArgumentError("pair_ids has $(length(ids)) entries for $n pairs"))
        allunique(ids) || throw(ArgumentError("pair_ids must be unique"))
        for (k, v) in pairs(attributes)
            length(v) == n || throw(ArgumentError("attribute $k has $(length(v)) entries for $n pairs"))
        end
        return new{typeof(compat), typeof(ids), typeof(attributes)}(compat, ids, attributes)
    end
end

function Base.show(io::IO, p::ExchangePool)
    print(io, "ExchangePool(", size(p.compat, 1), " pairs, ", count(!iszero, p.compat),
          " compatibilities)")
end

"""
    exchange_ensemble(pool; λ, kwargs...) -> MarginalResult

The cycle-cover ensemble of the pool (an [`ExchangePool`](@ref) or a compatibility matrix)
at λ, with no cap on cycle length: [`marginals`](@ref) of its compatibilities (keywords passed on), which carries ``\\log Z_λ``
and its provenance in `partition`. `P[i, i]` is the probability that pair `i` is
unmatched ([`unmatched_probability`](@ref)); `P[i, j]` the probability that the donor of
`i` gives to the patient of `j`.

```jldoctest
julia> pool = ExchangePool([0 1 0; 1 0 1; 0 1 0]);   # 1↔2, 2↔3

julia> exchange_ensemble(pool; λ = 1).logZ ≈ log(3)
true
```
"""
exchange_ensemble(pool::ExchangePool; λ::Real, kwargs...) = marginals(pool.compat; λ, kwargs...)
exchange_ensemble(compat::AbstractMatrix; kwargs...) = exchange_ensemble(ExchangePool(compat); kwargs...)

"""
    unmatched_probability(pool; λ, kwargs...) -> Vector{Float64}
    unmatched_probability(m::MarginalResult) -> Vector{Float64}
    unmatched_probability(r::CappedResult) -> Vector{Float64}

``p_{ii}`` for each pair: the probability that pair `i` is in no exchange cycle in the
uncapped ensemble at λ (the diagonal of [`exchange_ensemble`](@ref)'s `P`). Exact for
exact marginals; approximate marginals carry their error (see `MarginalResult`). `pool` is an
[`ExchangePool`](@ref) or a compatibility matrix. For a cap on cycle length, pass the result
of [`capped_ensemble`](@ref).

As ``λ → ∞`` with 0/1 compatibilities, ``p_{ii}`` tends to the share of
maximum-cardinality (uncapped) clearings that leave `i` unmatched (see the Theory page).

```jldoctest
julia> unmatched_probability(ExchangePool([0 1 0; 1 0 1; 0 1 0]); λ = 1) ≈ [2, 1, 2] / 3
true
```
"""
unmatched_probability(pool::Union{ExchangePool, AbstractMatrix}; λ::Real, kwargs...) =
    unmatched_probability(exchange_ensemble(pool; λ, kwargs...))
unmatched_probability(m::MarginalResult) = [m.P[i, i] for i in axes(m.P, 1)]

"""
    clearing_comparison(pool; λ, maxcycle, capped = false, marginal_options = (;),
                        kwargs...) -> NamedTuple

Needs ExchangeClearing.jl (`using ExchangeClearing`): tabulates, per pair, the
unmatched probability ``p_{ii}`` against whether the pair is matched in an optimal
clearing with cycles of at most `maxcycle` pairs
(`ExchangeClearing.optimal_clearing`). Returns `(rows, clearing, ensemble, capped)`:
one row `(pair, pair_id, unmatched_probability, unmatched_probability_capped, matched)`
per pair, the `Clearing`, the uncapped [`exchange_ensemble`](@ref), and with
`capped = true` the [`capped_ensemble`](@ref) at the same cap (else `nothing`, and the
capped column is `NaN`). `pool` is an [`ExchangePool`](@ref) or a compatibility matrix.
`marginal_options` holds keywords for the uncapped ensemble: in a pool too large for exact
marginals, give a seed, `(seed = 1,)`, to make the sampled ``p_{ii}`` repeatable. The other
keywords go to `optimal_clearing`.

This compares two descriptions of the pool; ``p_{ii}`` is not a clinical priority.

```jldoctest
julia> using ExchangeClearing

julia> pool = ExchangePool([0 1 0 0; 1 0 1 0; 0 0 0 1; 0 1 0 0]);  # 1↔2; 2→3→4→2

julia> t = clearing_comparison(pool; λ = 1, maxcycle = 3);

julia> [r.matched for r in t.rows]
4-element Vector{Bool}:
 0
 1
 1
 1

julia> [r.unmatched_probability for r in t.rows] ≈ [2, 1, 2, 2] / 3
true
```
"""
function clearing_comparison(pool; kwargs...)
    throw(ArgumentError("clearing_comparison needs ExchangeClearing.jl: run `using " *
                        "ExchangeClearing` (and pass an ExchangePool or a matrix; got $(typeof(pool)))"))
end
