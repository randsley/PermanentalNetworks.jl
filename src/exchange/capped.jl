# The cycle-cover ensemble restricted to cycles of bounded length, by exact enumeration.

"""
    CappedResult

The result of [`capped_ensemble`](@ref). Fields: `λ`; `maxcycle`; `logZ`, the
logarithm of the capped partition function; `unmatched`, ``p_{ii}`` for each pair under
the cap; `ncycles`, the number of cycles of length at most `maxcycle`; `nstates`, the
number of subsets of pairs the dynamic programme visited. Always exact (up to
floating-point rounding).
"""
struct CappedResult{L <: Real}
    λ::L
    maxcycle::Int
    logZ::Float64
    unmatched::Vector{Float64}
    ncycles::Int
    nstates::Int
end

function Base.show(io::IO, r::CappedResult)
    print(io, "CappedResult(λ = ", r.λ, ", maxcycle = ", r.maxcycle, ", logZ = ", r.logZ,
          ", ", r.ncycles, " cycles)")
end

"""
    capped_ensemble(pool; λ, maxcycle, maxpairs = 25, maxstates = 10^7,
                    maxncycles = 2 * 10^6) -> CappedResult

The cycle-cover ensemble of `pool` (an [`ExchangePool`](@ref) or a compatibility
matrix) with every cycle of at most `maxcycle` pairs:

```math
Z_λ^{(L)} = \\sum_{\\text{packings } 𝒫} \\prod_{c ∈ 𝒫} λ^{|c|} \\prod_{(i → j) ∈ c} A_{ij},
```

the sum over sets of vertex-disjoint cycles of length ``2 ≤ |c| ≤ L``. With
``L ≥ n`` this is ``Z_λ = \\operatorname{per}(I + λA)``, and with ``L = 2`` the matching
partition function of the reciprocated pairs with edge weights ``λ^2 A_{ij}A_{ji}``.

Computed exactly: the simple cycles up to length `maxcycle` are enumerated, then
``\\log Z`` of every subset ``S`` of pairs reached is found by a dynamic programme on
the smallest pair ``v`` of ``S`` (either ``v`` is unmatched, or it is the smallest pair
of a cycle ``c ⊆ S``), memoised over subsets. Removing pair ``i`` keeps exactly the
packings that leave ``i`` unmatched, so ``p_{ii} = Z^{(L)}(V ∖ i) / Z^{(L)}(V)``, from
the same memo.

Pools of more than `maxpairs` pairs (at most 62), with more than `maxncycles` cycles of
length up to `maxcycle`, or with more than `maxstates` subsets visited, throw an
`ArgumentError`.

# Examples

```jldoctest
julia> A = [0 1 0; 0 0 1; 1 1 0];   # 3-cycle 1→2→3→1 and 2↔3

julia> capped_ensemble(A; λ = 1, maxcycle = 3).logZ ≈ log(3)
true

julia> r = capped_ensemble(A; λ = 1, maxcycle = 2);   # only 2↔3

julia> r.logZ ≈ log(2), r.unmatched ≈ [1, 0.5, 0.5]
(true, true)
```
"""
function capped_ensemble(pool; λ::Real, maxcycle::Integer, maxpairs::Integer = 25,
                         maxstates::Integer = 10^7, maxncycles::Integer = 2 * 10^6)
    A = pool isa ExchangePool ? pool.compat : validate_adjacency(pool)
    _check_lambda(λ)
    n = size(A, 1)
    maxpairs <= 62 || throw(ArgumentError("maxpairs must be at most 62; got $maxpairs"))
    n <= maxpairs || throw(ArgumentError(
        "capped_ensemble enumerates cycle packings exactly; $n pairs is above maxpairs = " *
        "$maxpairs"))
    maxcycle >= 2 || throw(ArgumentError("maxcycle must be at least 2; got $maxcycle"))
    L = min(Int(maxcycle), n)
    cyc = _simple_cycles(A, L, maxncycles)
    if iszero(λ)
        return CappedResult(λ, L, 0.0, ones(n), length(cyc), 0)
    end
    llam = log(Float64(λ))
    lw = [length(c) * llam + sum(log(Float64(A[c[t], c[mod1(t + 1, length(c))]]))
                                 for t in eachindex(c)) for c in cyc]
    masks = [reduce(|, (UInt64(1) << (v - 1) for v in c)) for c in cyc]
    bystart = [Int[] for _ in 1:n]
    for (k, c) in enumerate(cyc)
        push!(bystart[c[1]], k)
    end
    memo = Dict{UInt64, Float64}(UInt64(0) => 0.0)
    function logz(S::UInt64)
        r = get(memo, S, NaN)
        isnan(r) || return r
        length(memo) < maxstates || throw(ArgumentError(
            "more than $maxstates subsets of pairs visited: the pool is too large or dense " *
            "for exact enumeration under this cap"))
        v = trailing_zeros(S) + 1
        terms = [logz(S & ~(UInt64(1) << (v - 1)))]
        for k in bystart[v]
            m = masks[k]
            (m & S) == m && push!(terms, lw[k] + logz(S & ~m))
        end
        mx = maximum(terms)
        r = mx + log(sum(t -> exp(t - mx), terms))
        memo[S] = r
        return r
    end
    full = n == 64 ? typemax(UInt64) : (UInt64(1) << n) - UInt64(1)
    lZ = logz(full)
    p = [exp(logz(full & ~(UInt64(1) << (i - 1))) - lZ) for i in 1:n]
    return CappedResult(λ, L, lZ, p, length(cyc), length(memo))
end

unmatched_probability(r::CappedResult) = copy(r.unmatched)

# The simple directed cycles of length 2..L, each from its smallest vertex. Refused beyond
# `limit`: a dense pool of 25 pairs has 5.8·10⁹ of length up to 8, more than memory holds.
function _simple_cycles(A::AbstractMatrix, L::Int, limit::Integer)
    n = size(A, 1)
    succ = [[j for j in 1:n if j != i && !iszero(A[i, j])] for i in 1:n]
    out = Vector{Vector{Int}}()
    path = Int[]
    onpath = falses(n)
    function extend(s)
        v = path[end]
        for w in succ[v]
            if w == s
                length(path) >= 2 || continue
                length(out) < limit || throw(ArgumentError(
                    "the pool has more than maxncycles = $limit cycles of at most $L pairs: " *
                    "lower maxcycle, or raise maxncycles if memory allows"))
                push!(out, copy(path))
            elseif w > s && !onpath[w] && length(path) < L
                push!(path, w); onpath[w] = true
                extend(s)
                onpath[w] = false; pop!(path)
            end
        end
    end
    for s in 1:n
        push!(path, s); onpath[s] = true
        extend(s)
        onpath[s] = false; pop!(path)
    end
    return out
end

"""
    relaxation_gap(pool; λ, maxcycle, kwargs...) -> NamedTuple

How much the cap on cycle length changes the ensemble: returns `(λ, maxcycle, gap,
unmatched_uncapped, unmatched_capped, change)` with

* `gap = log Zλ(uncapped) − log Zλ(capped) ≥ 0` (every capped packing is a cycle
  cover), so ``e^{-\\text{gap}}`` is the probability, in the uncapped ensemble, that no
  cycle is longer than the cap;
* `change = unmatched_capped − unmatched_uncapped`, the change in each ``p_{ii}``.

The uncapped side is [`exchange_ensemble`](@ref) with exact marginals; the capped side
[`capped_ensemble`](@ref) (keywords passed to it).

```jldoctest
julia> A = [0 1 0; 0 0 1; 1 1 0];

julia> r = relaxation_gap(A; λ = 1, maxcycle = 2);

julia> r.gap ≈ log(3 / 2), r.change ≈ [1, 0.5, 0.5] - [2, 1, 1] / 3
(true, true)
```
"""
function relaxation_gap(pool; λ::Real, maxcycle::Integer, kwargs...)
    p = pool isa ExchangePool ? pool : ExchangePool(pool)
    capped = capped_ensemble(p; λ, maxcycle, kwargs...)
    m = exchange_ensemble(p; λ, method = :exact)
    pu = unmatched_probability(m)
    return (; λ, maxcycle = capped.maxcycle, gap = m.logZ - capped.logZ,
            unmatched_uncapped = pu, unmatched_capped = capped.unmatched,
            change = capped.unmatched .- pu)
end
