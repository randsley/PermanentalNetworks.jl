# Edge marginals of the cycle-cover ensemble.

"""
    MarginalResult

The result of [`marginals`](@ref). Fields:

* `P`: the ``n × n`` marginal matrix, ``p_{ij} = M_{ij}\\operatorname{per}(M_{\\hat\\imath\\hat\\jmath})
  / \\operatorname{per}(M)`` with ``M = I + λA``: for ``i ≠ j`` the probability that the
  edge ``i → j`` is used, and ``p_{ii}`` the probability that ``i`` is idle (or, with
  self-loops, idle or on its loop). `P` is doubly stochastic.
* `logZ`: ``\\log Z_λ``, from `partition`.
* `method`: how `P` was computed: `:exact` (permanental minors) or `:bethe` (the Bethe
  beliefs, an approximation).
* `regime`: `:exact`, or for approximate marginals the [`regime`](@ref) of `M`.
* `exact::Bool`: whether `P` is exact (up to floating-point rounding).
* `M`: the matrix ``I + λA`` (its diagonal is needed by [`vertex_deletion`](@ref) and
  its entries by [`entropy`](@ref)).
* `λ`: the value of λ.
* `partition`: the [`PartitionResult`](@ref) that `logZ` comes from, with its bracket
  and errors.
"""
struct MarginalResult{L <: Real, TM <: AbstractMatrix}
    P::Matrix{Float64}
    logZ::Float64
    method::Symbol
    regime::Symbol
    exact::Bool
    M::TM
    λ::L
    partition::PartitionResult{L}
end

function Base.show(io::IO, m::MarginalResult)
    n = size(m.P, 1)
    print(io, "MarginalResult(n = ", n, ", λ = ", m.λ, ", logZ = ", m.logZ, ", method = :",
          m.method, ", regime = :", m.regime, m.exact ? "" : ", approximate", ")")
end

"""
    marginals(A; λ, method = :auto, maxwork = 1e10, selfloops = false,
              kwargs...) -> MarginalResult

The edge marginals of the cycle-cover ensemble of `A` at λ: the doubly stochastic
matrix ``P`` with ``p_{ij} = M_{ij}\\operatorname{per}(M \\text{ without row } i,
\\text{column } j) / \\operatorname{per}(M)``, ``M = I + λA``. For ``i ≠ j``, ``p_{ij}``
is the probability that a configuration uses the edge ``i → j``; ``p_{ii}`` is the
probability that ``i`` is idle.

* `:exact`: all permanental minors at once (MatrixPermanents.jl's `permanent_minors`,
  ``O(n^2 2^n)`` in the largest strongly connected part), in exact arithmetic for
  integer and rational inputs; for floating point, `M` is first balanced by Sinkhorn
  scaling, which leaves ``P`` unchanged, cannot overflow, and keeps the minors
  accurate when λ is large.
* `:bethe`: the beliefs of the Bethe approximation (`bethe_permanent`), with
  `exact = false`. Derived scores inherit their error.
* `:auto`: `:exact` when about ``n`` times the work of one permanent (from
  `MatrixPermanents.plan`) is within `maxwork`, else `:bethe`.

`logZ` and its provenance come from [`logpartition`](@ref) (exact with `:exact`, else
`:auto` with the given keywords, `:bethe` with `:bethe`), so it can be exact when `P` is
approximate.

# Examples

```jldoctest
julia> P3 = [0 1 0; 1 0 1; 0 1 0];

julia> m = marginals(P3; λ = 1);

julia> m.P * 3                        # P = [2 1 0; 1 1 1; 0 1 2] / 3
3×3 Matrix{Float64}:
 2.0  1.0  0.0
 1.0  1.0  1.0
 0.0  1.0  2.0
```
"""
function marginals(A::AbstractMatrix; λ::Real, method::Symbol = :auto, maxwork::Real = 1e10,
                   selfloops::Bool = false, kwargs...)
    validate_adjacency(A; selfloops)
    _check_lambda(λ)
    method in (:auto, :exact, :bethe) || throw(ArgumentError(
        "unknown method :$method for marginals; use :auto, :exact or :bethe " *
        "(sampled marginals arrive with :sis in v0.2)"))
    M = _build_M(A, λ)
    Md = _dense(M)
    if method === :auto
        n = size(Md, 1)
        method = MatrixPermanents.plan(Md).cost * n <= maxwork ? :exact : :bethe
    end
    if method === :exact
        P = _exact_marginals(Md)
        part = logpartition(A; λ, method = :exact, selfloops)
        return MarginalResult(P, part.logZ, :exact, :exact, true, M, λ, part)
    end
    b = bethe_permanent(Matrix{Float64}(Md))
    part = logpartition(A; λ, method = :auto, maxwork, selfloops, kwargs...)
    reg, _ = regime(A; λ, selfloops)
    return MarginalResult(copy(b.beliefs), part.logZ, :bethe, reg, false, M, λ, part)
end

# P = M .* D ./ per(M), D the permanental minors. Row i of P sums to 1 by the Laplace
# expansion, so each row is normalised by its own sum Σ_j M_ij D_ij = per(M).
function _exact_marginals(M::Matrix{T}) where {T <: Union{Integer, Rational}}
    W = T <: Integer ? BigInt : Rational{BigInt}
    D = permanent_minors(W, M)
    Z = sum(M[1, j] * D[1, j] for j in axes(M, 2))
    return Float64.((M .* D) ./ Z)
end

function _exact_marginals(M::Matrix{<:AbstractFloat})
    # P is unchanged by scaling rows and columns (each scale factor multiplies per(M) and
    # M_ij·D_ij alike), and entries on no perfect matching have p_ij = 0. Sinkhorn
    # balancing removes those and brings the entries to a common scale, so the
    # alternating sums behind the minors do not cancel when λ is large, and nothing
    # overflows. Any scaling is valid, converged or not.
    S = MatrixPermanents.sinkhorn(M).S
    D = permanent_minors(S)
    P = S .* D
    @inbounds for i in axes(P, 1)
        s = sum(view(P, i, :))
        for j in axes(P, 2)
            P[i, j] /= s
        end
    end
    return P
end
