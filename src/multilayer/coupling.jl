# Coupling between layers: Φλ = log Zλ(whole) − Σ_l log Zλ(layer l).

"""
    CouplingResult

The result of [`coupling`](@ref). Fields:

* `λ`: the value of λ.
* `Phi`: the estimate of ``Φ_λ = \\log Z_λ(𝒜) - \\sum_l \\log Z_λ(A_l)``.
* `method`: `:exact` when every part was computed exactly, `:structural` when no
  cross-layer edge lies on a cycle (so ``Φ_λ = 0`` without computing anything), else
  the method of the whole network's estimate, or `:mixed`.
* `exact::Bool`: whether `Phi` is exact (up to floating-point rounding).
* `loglower`, `logupper`: a certified bracket on ``Φ_λ``, combined by interval arithmetic from
  the brackets of the parts, and never below 0 (``Φ_λ ≥ 0`` always).
* `logstderr`: the standard error of `Phi` from sampling: the root sum of squares of the
  parts' standard errors, which are independent because every part is sampled with its
  own seed; `0.0` if exact, `NaN` if any part is a Bethe approximation. It is never
  merged with the bracket.
* `joint`: the [`PartitionResult`](@ref) of the whole network, or `nothing` for
  `:structural`.
* `layers`: the `PartitionResult` of each layer.
* `cross_marginals`: for each block `(l, m)` of cross-layer edges (including allowed
  identity links), the matrix of their marginals ``p_e``, the probability that a
  configuration uses edge ``e``; `nothing` without `marginals = true`.
* `marginals`: the [`MarginalResult`](@ref) of the whole network, or `nothing`.
* `seed`: the seed from which every part's seed was derived, or `nothing`.
"""
struct CouplingResult{L <: Real}
    λ::L
    Phi::Float64
    method::Symbol
    exact::Bool
    loglower::Float64
    logupper::Float64
    logstderr::Float64
    joint::Union{Nothing, PartitionResult{L}}
    layers::Vector{PartitionResult{L}}
    cross_marginals::Union{Nothing, Dict{Tuple{Int, Int}, Matrix{Float64}}}
    marginals::Union{Nothing, MarginalResult}
    seed::Union{Nothing, UInt64}
end

function Base.show(io::IO, c::CouplingResult)
    print(io, "CouplingResult(λ = ", c.λ, ", Phi = ", c.Phi, ", method = :", c.method)
    c.exact || print(io, ", bracket = [", c.loglower, ", ", c.logupper, "]")
    c.exact || isnan(c.logstderr) || print(io, ", logstderr = ", c.logstderr)
    print(io, ")")
end

"""
    coupling(L::LayeredNetwork; λ, method = :auto, marginals = true,
             marginal_method = :auto, marginal_options = (;), maxwork = 1e10,
             allow_random = true, proposal = :bp, seed = nothing, rtol = nothing,
             nsamples = nothing) -> CouplingResult

How much the layers of `L` depend on each other through cycles that cross layers:

```math
Φ_λ = \\log Z_λ(𝒜) - \\sum_l \\log Z_λ(A_l),
```

with ``𝒜`` the [`supra_adjacency`](@ref) and ``A_l`` the layers. The configurations
that use no cross-layer edge are exactly the products of one configuration per layer,
so ``e^{Φ_λ} = 1/\\Pr(\\text{no cross-layer edge is used})`` and:

* ``Φ_λ ≥ 0``;
* ``Φ_λ = 0`` exactly when no cross-layer edge of positive weight lies on a directed
  cycle (for instance when all cross-layer edges go one way between layers). This is
  checked first, from the strongly connected components; then nothing is computed
  and `method = :structural`.
* ``∂Φ_λ / ∂ \\log 𝒜_e = p_e`` for a cross-layer edge ``e``, its marginal in the whole
  network (the layers' partition functions do not depend on it).

The whole network and each layer are computed by [`logpartition`](@ref) with `method`,
`rtol`, `nsamples`, `maxwork`, `allow_random` and `proposal`, each with its own seed derived
from `seed`, so their errors are independent. With `marginals = true`, the cross-layer
marginals come from [`marginals`](@ref) on the whole network with `marginal_method`, the same
`maxwork`, `allow_random` and `proposal`, and its own derived seed. `marginal_options` holds
further keywords for `marginals` alone, for example `(nsamples = 10^5, nruns = 16)`.

This measures dependence in the cycle-cover ensemble; it is not a causal effect of one
layer on another.

# Examples

```jldoctest
julia> C2 = [0 1; 1 0];

julia> one_way = LayeredNetwork([C2, C2], Dict((1, 2) => [1 0; 0 0]));

julia> coupling(one_way; λ = 1).Phi           # no cycle crosses layers
0.0

julia> both = LayeredNetwork([C2, C2], Dict((1, 2) => [1 0; 0 0], (2, 1) => [1 0; 0 0]));

julia> c = coupling(both; λ = 1);   # Z = 5 (∅, 1↔2, 3↔4, both, 1↔3); layers 2 × 2

julia> c.Phi ≈ log(5 / 4), c.cross_marginals[(1, 2)] ≈ [0.2 0; 0 0]
(true, true)
```
"""
function coupling(L::LayeredNetwork; λ::Real, method::Symbol = :auto, marginals::Bool = true,
                  marginal_method::Symbol = :auto, marginal_options::NamedTuple = (;),
                  maxwork::Real = 1e10, allow_random::Bool = true, proposal::Symbol = :bp,
                  seed::Union{Nothing, Integer} = nothing,
                  rtol::Union{Nothing, Real} = nothing,
                  nsamples::Union{Nothing, Integer} = nothing)
    _check_lambda(λ)
    S = supra_adjacency(L)
    k = length(L.layers)
    # Seeds: part 0 is the whole network, l the layers, k + 1 the marginals.
    s64 = method === :exact && (!marginals || marginal_method === :exact) ? nothing :
          _resolve_seed(seed)
    partseed(b) = s64 === nothing ? nothing : _block_seed(s64, b)
    part(A, b) = logpartition(A; λ, method, seed = partseed(b), rtol, nsamples, maxwork,
                              allow_random, proposal)
    layers = [part(A, l) for (l, A) in enumerate(L.layers)]
    llo = sum(p.loglower for p in layers)
    lhi = sum(p.logupper for p in layers)
    lz = sum(p.logZ for p in layers)
    lse2 = sum(abs2, (p.logstderr for p in layers))

    if !_crosses_on_cycles(L, S)
        cm = marginals ? Dict{Tuple{Int, Int}, Matrix{Float64}}(
            (l, m) => zeros(length(_layer_range(L, l)), length(_layer_range(L, m)))
            for (l, m) in _cross_blocks(L, S)) : nothing
        return CouplingResult(λ, 0.0, :structural, true, 0.0, 0.0, 0.0, nothing, layers,
                              cm, nothing, s64)
    end
    joint = part(S, 0)
    Phi = joint.logZ - lz
    lower = max(0.0, joint.loglower - lhi)
    upper = max(0.0, joint.logupper - llo)
    se = sqrt(abs2(joint.logstderr) + lse2)
    parts = [joint; layers]
    exact = all(p -> p.regime === :exact, parts)
    ms = unique(p.method for p in parts)
    meth = exact ? :exact : length(ms) == 1 ? only(ms) : :mixed
    exact && (lower = upper = Phi; se = 0.0)
    m, cm = nothing, nothing
    if marginals
        m = PermanentalNetworks.marginals(S; λ, method = marginal_method,
                                          seed = partseed(k + 1), maxwork, allow_random,
                                          proposal, marginal_options...)
        cm = Dict{Tuple{Int, Int}, Matrix{Float64}}(
            (l, mm) => m.P[_layer_range(L, l), _layer_range(L, mm)]
            for (l, mm) in _cross_blocks(L, S))
    end
    return CouplingResult(λ, Phi, meth, exact, lower, upper, se, joint, layers, cm, m, s64)
end

# The blocks (l, m) of S with at least one cross-layer edge.
function _cross_blocks(L::LayeredNetwork, S::AbstractMatrix)
    k = length(L.layers)
    out = Tuple{Int, Int}[]
    for l in 1:k, m in 1:k
        l == m && continue
        B = view(S, _layer_range(L, l), _layer_range(L, m))
        any(!iszero, B) && push!(out, (l, m))
    end
    return out
end

# Whether some cross-layer edge of S joins two vertices of one strongly connected
# component, i.e. lies on a directed cycle.
function _crosses_on_cycles(L::LayeredNetwork, S::AbstractMatrix)
    comp = _scc(S)
    N = size(S, 1)
    for j in 1:N, i in 1:N
        iszero(S[i, j]) && continue
        _layer_of(L, i) != _layer_of(L, j) && comp[i] == comp[j] && return true
    end
    return false
end
