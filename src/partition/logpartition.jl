# log Zλ(A) = log per(I + λA), with its provenance.

"""
    PartitionResult

The result of [`logpartition`](@ref): an estimate of ``\\log Z_λ(A) =
\\log \\operatorname{per}(I + λA)`` with how it was obtained. Fields:

* `λ`: the value of λ used.
* `logZ`: the (estimate of) ``\\log Z_λ``; never ``Z_λ`` itself, which overflows.
* `method`: `:exact`, `:walk`, `:sis`, `:bethe`, or `:mixed` when the blocks of the
  decomposition used different methods.
* `regime`: `:exact` (computed exactly), `:dominant` (the walk estimator applies, with
  dominance factor `mu`) or `:general`; for several blocks, the hardest of theirs.
* `mu`: the dominance factor where the walk estimator was used; `NaN` otherwise.
* `loglower`, `logupper`: a certified bracket on ``\\log Z_λ`` (up to floating-point
  rounding), equal to `logZ` for exact results, `-Inf`/`Inf` when there is none.
* `logstderr`: the standard error of `logZ` from sampling; `0.0` for exact results and
  `NaN` for the Bethe approximation, whose error is a bias bounded by the bracket. It is
  never merged with the bracket.
* `nsamples`, `seed`: sampling provenance (`0` and `nothing` if nothing was sampled).
  Rerunning with the same `seed` gives the same result on any number of threads.
* `status`: `:ok`, or a warning from MatrixPermanents.jl such as `:not_converged` or
  `:below_certified_lower_bound`.
* `blocks`: the per-block `MatrixPermanents.PermanentEstimate`s of the fully
  indecomposable blocks of `I + λA` (one per strongly connected part of the network
  that contains a cycle, plus single idle vertices), or `nothing`.
"""
struct PartitionResult{L <: Real}
    λ::L
    logZ::Float64
    method::Symbol
    regime::Symbol
    mu::Float64
    loglower::Float64
    logupper::Float64
    logstderr::Float64
    nsamples::Int
    seed::Union{Nothing, UInt64}
    status::Symbol
    blocks::Union{Nothing, Vector{<:MatrixPermanents.PermanentEstimate}}
end

function Base.show(io::IO, r::PartitionResult)
    print(io, "PartitionResult(λ = ", r.λ, ", logZ = ", r.logZ, ", method = :", r.method,
          ", regime = :", r.regime)
    isnan(r.mu) || print(io, " (μ = ", r.mu, ")")
    r.regime === :exact || print(io, ", bracket = [", r.loglower, ", ", r.logupper, "]")
    isnan(r.logstderr) || r.logstderr == 0 || print(io, ", logstderr = ", r.logstderr)
    r.status === :ok || print(io, ", status = :", r.status)
    print(io, ")")
end

const _PARTITION_METHODS = (:auto, :exact, :walk, :sis, :bethe)

"""
    logpartition(A; λ, method = :auto, rtol = nothing, nsamples = nothing,
                 maxwork = 1e10, allow_random = true, seed = nothing, proposal = :bp,
                 selfloops = false) -> PartitionResult

``\\log Z_λ(A)`` for the non-negative adjacency matrix `A` (see
[`validate_adjacency`](@ref)), where

```math
Z_λ(A) = \\operatorname{per}(I + λA) = \\sum_{S ⊆ V} λ^{|S|} \\operatorname{per}(A[S])
```

sums over all sets of vertex-disjoint directed cycles, each weighted by λ per covered
vertex and the product of its edge weights; vertices outside the cycles are idle.

All computation is done by MatrixPermanents.jl's `permanent_estimate` on
``M = I + λA``:

* `:exact`: exactly, then the logarithm (exponential time in the size of the largest
  strongly connected part).
* `:walk`: Mann's walk estimator, when `M` is permutationally dominant with factor
  ``μ ≥ 1.25``; for a zero diagonal and ``λ r(A) < 1``, ``μ = 1/(λ r(A))`` with ``r(A)``
  the smaller of the largest row and column sums (see [`regime`](@ref)). `rtol` sets the sample count
  for a relative error bound; otherwise `nsamples` (default ``10^6``).
* `:sis`: sequential importance sampling, unbiased, with a certified bracket.
  `proposal = :bp` (belief-propagation proposals, the default here) has a far larger
  effective sample size on sparse and weighted networks than `:sinkhorn`, which can
  underestimate badly there (MatrixPermanents.jl's own default for `:sis` is
  `:sinkhorn`).
* `:bethe`: the Bethe approximation, deterministic, with a certified bracket.
* `:auto`: per fully indecomposable block of `M`, exact within `maxwork` units of work,
  else the walk if `allow_random` and dominant, else `:sis` (`:bethe` if not
  `allow_random`).

The result records the method, regime, certified bracket and stochastic error
separately; see [`PartitionResult`](@ref). An unknown `method` or invalid `A` or `λ`
throws an `ArgumentError`.

# Examples

```jldoctest
julia> star = [i == 1 && j > 1 || j == 1 && i > 1 for i in 1:7, j in 1:7];  # K₁,₆

julia> r = logpartition(star; λ = 1);   # Z₁ = 1 + 6λ² = 7

julia> r.logZ ≈ log(7), r.regime
(true, :exact)

julia> dag = [0 1 1; 0 0 1; 0 0 0];      # no cycles: only the empty configuration

julia> logpartition(dag; λ = 10).logZ
0.0
```
"""
function logpartition(A::AbstractMatrix; λ::Real, method::Symbol = :auto,
                      rtol::Union{Nothing, Real} = nothing,
                      nsamples::Union{Nothing, Integer} = nothing, maxwork::Real = 1e10,
                      allow_random::Bool = true, seed::Union{Nothing, Integer} = nothing,
                      proposal::Symbol = :bp, selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    _check_lambda(λ)
    method in _PARTITION_METHODS || throw(ArgumentError(
        "unknown method :$method; use one of $(join(map(m -> ":$m", _PARTITION_METHODS), ", "))"))
    M = _dense(_build_M(A, λ))
    if method === :exact
        l = _log_permanent(M)
        return PartitionResult(λ, l, :exact, :exact, NaN, l, l, 0.0, 0, nothing, :ok, nothing)
    end
    e = if method === :auto
        permanent_estimate(M; method = :auto, rtol, nsamples, maxwork, allow_random, seed,
                           proposal)
    elseif method === :walk
        permanent_estimate(M; method = :walk, rtol, nsamples, seed)
    elseif method === :sis
        permanent_estimate(M; method = :sis, nsamples, seed, proposal)
    else
        permanent_estimate(M; method = :bethe)
    end
    if e.method === :exact && _needs_balance(M)
        l = _log_permanent(M)
        return PartitionResult(λ, l, :exact, e.regime, e.mu, l, l, 0.0, e.nsamples, e.seed,
                               e.status, e.blocks)
    end
    return PartitionResult(λ, e.logvalue, e.method, e.regime, e.mu, e.loglower, e.logupper,
                           e.logstderr, e.nsamples, e.seed, e.status, e.blocks)
end

# log per(M) for a non-negative M with a positive permanent. In machine floating point the
# error grows like eps times the largest entry, so a matrix with large entries is balanced
# first: per(M) = per(S) exp(-Σ log r - Σ log c) for the Sinkhorn scaling S = r M c.
_needs_balance(M::AbstractMatrix) = eltype(M) <: Base.IEEEFloat && maximum(M) > 1e3

function _log_permanent(M::Matrix)
    _needs_balance(M) || return Float64(first(logpermanent(M)))
    s = MatrixPermanents.sinkhorn(M)
    return Float64(first(logpermanent(Matrix{Float64}(s.S)))) - sum(s.logr) - sum(s.logc)
end

"""
    regime(A; λ, selfloops = false) -> (regime, μ)

Whether ``M = I + λA`` is permutationally dominant enough for Mann's walk estimator:
`(:dominant, μ)` when its dominance factor ``μ ≥ 1.25``, else `(:general, μ)`. Nothing
else is computed. For a zero diagonal and ``λ r(A) < 1``, ``μ = 1/(λ r(A))`` with ``r(A)``
the smaller of the largest row sum and the largest column sum (`Inf` for ``λ = 0`` or no
edges). For larger λ the diagonal no longer dominates, but `M` can still be dominant if one
edge outweighs the rest of its row at every vertex, as on a directed cycle.
Whether a result is exact is decided by the work estimate in [`logpartition`](@ref),
so `regime` reports only the dominance side. This is for the whole matrix; `:auto`
decides per strongly connected block, so it can find a block dominant when the whole
is not.

# Examples

```jldoctest
julia> C = [0 1 0; 0 0 1; 1 0 0];    # a directed 3-cycle: r(C) = 1

julia> regime(C; λ = 0.5)
(:dominant, 2.0)

julia> regime(C; λ = 0.9)
(:general, 1.1111111111111112)

julia> regime(C; λ = 10)             # the cycle itself now dominates
(:dominant, 10.0)
```
"""
function regime(A::AbstractMatrix; λ::Real, selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    _check_lambda(λ)
    μ = Float64(MatrixPermanents.dominance(Matrix{Float64}(_build_M(A, λ))).mu)
    return (μ >= MatrixPermanents.WALK_MU_MIN ? :dominant : :general), μ
end
