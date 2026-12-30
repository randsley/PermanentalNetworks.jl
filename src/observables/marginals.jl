# Edge marginals of the cycle-cover ensemble.

"""
    MarginalResult

The result of [`marginals`](@ref). Fields:

* `P`: the ``n × n`` marginal matrix, ``p_{ij} = M_{ij}\\operatorname{per}(M_{\\hat\\imath\\hat\\jmath})
  / \\operatorname{per}(M)`` with ``M = I + λA``: for ``i ≠ j`` the probability that the
  edge ``i → j`` is used, and ``p_{ii}`` the probability that ``i`` is idle (or, with
  self-loops, idle or on its loop). `P` is doubly stochastic.
* `logZ`: ``\\log Z_λ``, from `partition`.
* `method`: how `P` was computed: `:exact` (permanental minors), `:sis` (self-normalised
  sequential importance sampling), `:fractional` (fractional belief propagation) or
  `:bethe` (the Bethe beliefs); the last two are approximations.
* `regime`: `:exact`, or for approximate marginals the [`regime`](@ref) of `M`.
* `exact::Bool`: whether `P` is exact (up to floating-point rounding).
* `Pstderr`: for `:sis`, the standard error of each entry of `P`, from the spread
  between independent runs; `nothing` otherwise (the error of `:fractional` and `:bethe` is a bias, not a
  sampling error).
* `ess`: for `:sis`, the effective sample size summed over the runs; `NaN` otherwise.
* `M`: the matrix ``I + λA`` (its diagonal is needed by [`vertex_deletion`](@ref) and
  its entries by [`configuration_entropy`](@ref)).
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
    Pstderr::Union{Nothing, Matrix{Float64}}
    ess::Float64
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
    marginals(A; λ, method = :auto, maxwork = 1e10, allow_random = true,
              nsamples = 10^4, nruns = 8, seed = nothing, proposal = :bp,
              rtol = nothing, selfloops = false) -> MarginalResult

The edge marginals of the cycle-cover ensemble of `A` at λ: the doubly stochastic
matrix ``P`` with ``p_{ij} = M_{ij}\\operatorname{per}(M \\text{ without row } i,
\\text{column } j) / \\operatorname{per}(M)``, ``M = I + λA``. For ``i ≠ j``, ``p_{ij}``
is the probability that a configuration uses the edge ``i → j``; ``p_{ii}`` is the
probability that ``i`` is idle.

* `:exact`: all permanental minors at once (MatrixPermanents.jl's `permanent_minors`,
  ``O(n^2 2^n)`` in the largest strongly connected part), in exact arithmetic for
  integer and rational inputs; for floating point, `M` is first balanced by Sinkhorn
  scaling, which leaves ``P`` unchanged and cannot overflow. Entries come out with an
  absolute error near ``10^{-15}``; those below ``10^{-6}`` are then recomputed as ratios
  of permanents, so that they are accurate relative to their own size, even at large λ.
* `:sis`: self-normalised marginals from sequential importance sampling
  (`permanent_estimate(M; method = :sis, marginals = true)`), `nruns` independent runs
  of `nsamples` trajectories, each seeded from `seed`; `P` is their mean and `Pstderr`
  the standard error between runs. `logZ` pools the runs' unbiased estimates of
  ``Z_λ``, with the certified bracket of `permanent_bounds`; an estimate outside the
  bracket sets `partition.status`. `proposal` is passed on (`:bp` or `:sinkhorn`).
  Self-normalised estimates carry a bias of order ``1/\\text{nsamples}``.
* `:bethe`: the beliefs of the Bethe approximation (`bethe_permanent`), with
  `exact = false`. Derived scores inherit their error. If belief propagation does not
  converge, it is run again with ten times the sweeps, and an error is thrown if that
  does not settle it.
* `:fractional`: fractional belief propagation with ``γ = 0.9``, with `exact = false`: the
  doubly stochastic ``β`` with ``β_{ij}(1 - β_{ij})^γ = x_i M_{ij} y_j`` for some ``x`` and
  ``y``. ``γ = 0`` would be Sinkhorn scaling and ``γ = 1`` is Bethe. In a
  [planned test](https://randsley.github.io/PermanentalNetworks.jl/dev/experiments/averaged/)
  on synthetic matrices it avoided almost all of Bethe's large errors, and its mean error
  was lower, or at most 0.002 higher, on every kind; beyond 20 vertices only banded matrices
  were tested. Deterministic. The entries
  are certified to within ``10^{-6}`` of this ``β`` (not of the exact marginals), or an
  error is thrown. It works on dense matrices, in ``O(n^3)`` per iteration: seconds for a
  strongly connected part of 500 vertices.
* `:auto`: `:exact` when the work of the minors, ``\\sum_b n_b^2 2^{n_b - 1}`` over the
  strongly connected parts of sizes ``n_b``, is within `maxwork`, else `:sis` if
  `allow_random`, else `:fractional`. This can be far more than the work of the permanent
  alone, which also uses sparsity, so `P` can be sampled where `logpartition` is exact.
  Recomputing small entries is not counted in it.

For `:exact`, `:fractional` and `:bethe`, `logZ` and its provenance come from [`logpartition`](@ref)
(exact with `:exact`; `:auto` for the other two, with the given keywords, including `rtol`,
which nothing else uses), so it can be exact when `P` is approximate.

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
                   allow_random::Bool = true, nsamples::Integer = 10^4, nruns::Integer = 8,
                   seed::Union{Nothing, Integer} = nothing, proposal::Symbol = :bp,
                   rtol::Union{Nothing, Real} = nothing, selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    _check_lambda(λ)
    method in (:auto, :exact, :sis, :fractional, :bethe) || throw(ArgumentError(
        "unknown method :$method for marginals; use :auto, :exact, :sis, :fractional or :bethe"))
    M = _build_M(A, λ)
    Md = _dense(M)
    if method === :auto
        method = _minors_work(Md) <= maxwork ? :exact : allow_random ? :sis : :fractional
    end
    if method === :exact
        P = _exact_marginals(Md)
        part = logpartition(A; λ, method = :exact, selfloops)
        return MarginalResult(P, part.logZ, :exact, :exact, true, nothing, NaN, M, λ, part)
    elseif method === :sis
        nruns >= 2 || throw(ArgumentError("nruns must be at least 2 for a standard error; got $nruns"))
        P, Pse, part, ess = _sis_marginals(Matrix{Float64}(Md), λ, nsamples, nruns, seed, proposal)
        return MarginalResult(P, part.logZ, :sis, first(regime(A; λ, selfloops)), false, Pse, ess,
                              M, λ, part)
    end
    P = method === :fractional ? _fractional_marginals(Matrix{Float64}(log.(Md)), _scc(Md)) :
        _bethe_marginals(Matrix{Float64}(Md))
    part = logpartition(A; λ, method = :auto, rtol, maxwork, allow_random, seed, proposal,
                        selfloops)
    reg, _ = regime(A; λ, selfloops)
    return MarginalResult(P, part.logZ, method, reg, false, nothing, NaN, M, λ, part)
end

# The Bethe beliefs, once they have converged. Belief propagation can stall when pairs of vertices
# are nearly separate and nearly balanced; more sweeps settle most of those cases.
const _BETHE_SWEEPS = (10_000, 100_000)      # at most, at first and in the second attempt

function _bethe_marginals(M::Matrix{Float64}; sweeps = _BETHE_SWEEPS)
    b = bethe_permanent(M; maxiter = sweeps[1])
    b.converged || (b = bethe_permanent(M; maxiter = sweeps[2]))
    b.converged && return Matrix{Float64}(b.beliefs)
    throw(ArgumentError(
        "the Bethe approximation did not converge in $(sweeps[2]) sweeps (its row and column " *
        "sums are off by up to $(b.residual), and log Bethe is certified only to within $(b.gap)), so " *
        "its marginals are not returned; use method = :fractional or :sis"))
end

# The work of `permanent_minors`: one pass over the subsets of columns of each fully
# indecomposable block, updating all its n_b² minors. The diagonal of M = I + λA is
# nonzero, so the blocks are the strongly connected components. `MatrixPermanents.plan`
# must not be used here: it prices the permanent alone, whose structured methods can be
# many orders of magnitude cheaper than the minors.
function _minors_work(M::AbstractMatrix)
    sizes = Dict{Int, Int}()
    for c in _scc(M)
        sizes[c] = get(sizes, c, 0) + 1
    end
    return sum(nb == 1 ? 1.0 : nb^2 * 2.0^(nb - 1) for nb in values(sizes); init = 0.0)
end

function _sis_marginals(M::Matrix{Float64}, λ, nsamples::Integer, nruns::Integer, seed,
                        proposal::Symbol)
    s64 = _resolve_seed(seed)
    runs = [permanent_estimate(M; method = :sis, marginals = true, nsamples,
                               seed = _block_seed(s64, r), proposal) for r in 1:nruns]
    for e in runs
        e.marginals === nothing && throw(ArgumentError(
            "sequential importance sampling completed no configuration (status " *
            ":$(e.status)); increase nsamples or use method = :fractional"))
    end
    P = sum(e.marginals for e in runs) ./ nruns
    Pse = sqrt.(sum((e.marginals .- P) .^ 2 for e in runs) ./ (nruns - 1) ./ nruns)
    # Each run is unbiased for Z: pool on the linear scale, relative to the largest.
    l = [e.logvalue for e in runs]
    lmax = maximum(l)
    w = exp.(l .- lmax)
    μ = sum(w) / nruns
    logZ = lmax + log(μ)
    logse = sqrt(sum(abs2, w .- μ) / (nruns - 1) / nruns) / μ
    lo, hi = runs[1].loglower, runs[1].logupper
    bad = findfirst(e -> e.status !== :ok, runs)
    status = bad !== nothing ? runs[bad].status :
             logZ < lo ? :below_certified_lower_bound :
             logZ > hi ? :above_certified_upper_bound : :ok
    part = PartitionResult(λ, logZ, :sis, :general, NaN, lo, hi, logse,
                           sum(e.nsamples for e in runs), s64, status, nothing)
    return P, Pse, part, sum(e.ess for e in runs)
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
    return _refine_small!(P, M)
end

# The minors are sums with cancellation, so an entry of P has an absolute error of a few
# eps: worthless for an entry of that size, which can even come out negative. Each small
# entry is recomputed as M_ij per(M without i, j) / per(M) from logarithms of permanents,
# whose errors are relative. Within a strongly connected component every edge lies on a
# cycle, so p_ij > 0; between components it is exactly 0.
const _SMALL_MARGINAL = 1e-6

function _refine_small!(P::Matrix{Float64}, M::Matrix{<:AbstractFloat})
    comp = _scc(M)
    for c in unique(comp)
        v = findall(==(c), comp)
        small = [(a, b) for b in eachindex(v), a in eachindex(v)
                 if M[v[a], v[b]] > 0 && P[v[a], v[b]] < _SMALL_MARGINAL]
        isempty(small) && continue
        B = Matrix{Float64}(M[v, v])
        l = _log_permanent(B)
        for (a, b) in small
            rows, cols = setdiff(eachindex(v), a), setdiff(eachindex(v), b)
            P[v[a], v[b]] = exp(log(B[a, b]) + _log_permanent(B[rows, cols]) - l)
        end
    end
    return P
end
