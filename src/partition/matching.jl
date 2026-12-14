# The monomer–dimer (matching) partition function of an undirected weighted graph.

"""
    MatchingResult

The result of [`matching_partition`](@ref). Fields:

* `λ`: the activity.
* `logZ`: the (estimate of) ``\\log \\sum_{\\text{matchings } M} λ^{|M|} \\prod_{e ∈ M} w_e``.
* `method`: `:exact` (loop hafnians), `:glauber` (Glauber dynamics with annealing), or
  `:mixed` when the connected components used different methods.
* `logstderr`: the standard error of `logZ` from sampling, `0.0` for exact results.
* `P`: with `marginals = true`, the symmetric matrix of edge marginals,
  `P[u, v]` the probability that the edge `{u, v}` is in the matching, and `P[v, v]`
  the probability that `v` is unmatched (rows sum to 1); else `nothing`.
* `Pstderr`: the standard errors of `P` from sampling (zeros where exact), or `nothing`.
* `nsweeps`, `nchains`, `burnin`, `nstages`: the sampling effort (sweeps of ``m``
  single-edge steps per chain and stage); `0` if nothing was sampled.
* `seed`: the seed used, or `nothing` if nothing was sampled.
* `components`: the vertex sets of the connected components (of size ≥ 2) and the
  method used for each.
"""
struct MatchingResult{L <: Real}
    λ::L
    logZ::Float64
    method::Symbol
    logstderr::Float64
    P::Union{Nothing, Matrix{Float64}}
    Pstderr::Union{Nothing, Matrix{Float64}}
    nsweeps::Int
    nchains::Int
    burnin::Int
    nstages::Int
    seed::Union{Nothing, UInt64}
    components::Vector{Pair{Vector{Int}, Symbol}}
end

function Base.show(io::IO, r::MatchingResult)
    print(io, "MatchingResult(λ = ", r.λ, ", logZ = ", r.logZ, ", method = :", r.method)
    r.logstderr > 0 && print(io, ", logstderr = ", r.logstderr)
    print(io, ")")
end

"""
    validate_symmetric(W) -> W

Check that `W` is a symmetric weight matrix of an undirected simple graph: square, at
least one vertex, finite non-negative real entries, `W == transpose(W)`, zero diagonal.
Throws an `ArgumentError` naming the first offending entry.

```jldoctest
julia> validate_symmetric([0 2; 2 0])
2×2 Matrix{Int64}:
 0  2
 2  0

julia> validate_symmetric([0 1; 2 0])
ERROR: ArgumentError: W[1, 2] = 1 but W[2, 1] = 2: an undirected graph needs a symmetric W
[...]
```
"""
function validate_symmetric(W::AbstractMatrix{<:Real})
    Base.require_one_based_indexing(W)
    m, n = size(W)
    m == n || throw(ArgumentError("W must be square; got a $m×$n matrix"))
    n >= 1 || throw(ArgumentError("W must have at least one vertex; got a 0×0 matrix"))
    for j in 1:n, i in 1:n
        a = W[i, j]
        (isfinite(a) && a >= 0) ||
            throw(ArgumentError("W[$i, $j] = $a: entries must be finite and non-negative"))
        i == j && !iszero(a) && throw(ArgumentError(
            "W[$i, $i] = $a: an undirected simple graph has no loops; the diagonal must be zero"))
        i < j && W[j, i] != a && throw(ArgumentError(
            "W[$i, $j] = $a but W[$j, $i] = $(W[j, i]): an undirected graph needs a symmetric W"))
    end
    return W
end
validate_symmetric(W::AbstractMatrix) =
    throw(ArgumentError("W must have real entries; got element type $(eltype(W))"))

"""
    matching_partition(W; λ, method = :auto, marginals = true, maxwork = 1e10,
                       nsweeps = 200, nchains = 8, burnin = 50, seed = nothing)
        -> MatchingResult

The monomer–dimer partition function of the undirected graph with symmetric edge
weights `W` (see [`validate_symmetric`](@ref)) at activity ``λ ≥ 0``:

```math
Z^{\\text{mat}}_λ(W) = \\sum_{\\text{matchings } M} λ^{|M|} \\prod_{e ∈ M} w_e ,
```

with λ per matched edge (dimer), and, with `marginals = true`, the probability that each
edge is matched. Computed per connected component:

* `:exact`: the loop hafnian of ``B = I + λW`` (MatrixPermanents.jl's `loop_hafnian`,
  ``O(n^4 2^{n/2})``); exact arithmetic for integer and rational inputs. Edge marginals
  from ``p_{uv} = λ w_{uv} Z(W - u - v) / Z(W)``, one loop hafnian per edge.
* `:glauber`: single-edge Glauber dynamics (heat bath: choose an edge uniformly, remove
  it if present, insert it with probability ``λw_e/(1 + λw_e)`` if both ends are free),
  whose stationary distribution is the one above. ``\\log Z`` comes from annealing the
  activity from 0 to λ in stages whose ratios are estimated from the chains (see the
  Theory page); marginals are the edge frequencies at λ. `nchains` independent chains
  (one random stream each, so results do not depend on the number of threads), each
  with `burnin` sweeps and then `nsweeps` recorded sweeps per stage, a sweep being
  ``m`` steps. The standard errors come from the spread between chains, assuming the
  chains have mixed and treating the stages as independent.
  Miao & Yin (arXiv:2609.21936) prove mixing in ``O_λ(m(\\log^2 n + \\log(1/ε)))``
  steps for **unweighted** graphs at fixed activity; with edge weights the chain is
  still correct but that bound is not proved for it.
* `:auto`: `:exact` for a component whose work (with marginals, times its number of
  edges plus one) is within `maxwork`, else `:glauber`.

**Not the same as** [`logpartition`](@ref) of a symmetric matrix. There,
``\\operatorname{per}(I + λA)`` counts directed cycle covers: an undirected edge
``\\{i, j\\}`` enters as the 2-cycle ``i → j → i`` with weight ``λ^2 w_{ij}^2``, and every
cycle of length ``≥ 3`` appears in both orientations. The two agree only for forests,
where ``\\operatorname{per}(I + λW) = Z^{\\text{mat}}_{λ^2}(W^{∘2})`` (entrywise squares).

# Examples

```jldoctest
julia> P3 = [0 1 0; 1 0 1; 0 1 0];       # matchings ∅, {12}, {23}

julia> r = matching_partition(P3; λ = 2);

julia> exp(r.logZ) ≈ 1 + 2 * 2, r.method
(true, :exact)

julia> r.P[1, 2] ≈ 2 / 5                  # λ w / Z
true
```
"""
function matching_partition(W::AbstractMatrix; λ::Real, method::Symbol = :auto,
                            marginals::Bool = true, maxwork::Real = 1e10,
                            nsweeps::Integer = 200, nchains::Integer = 8,
                            burnin::Integer = 50, seed::Union{Nothing, Integer} = nothing)
    validate_symmetric(W)
    _check_lambda(λ)
    method in (:auto, :exact, :glauber) || throw(ArgumentError(
        "unknown method :$method for matching_partition; use :auto, :exact or :glauber"))
    (nsweeps >= 1 && nchains >= 2 && burnin >= 0) || throw(ArgumentError(
        "need nsweeps ≥ 1, nchains ≥ 2 (for a standard error) and burnin ≥ 0; got " *
        "nsweeps = $nsweeps, nchains = $nchains, burnin = $burnin"))
    n = size(W, 1)
    comps = _components(W)
    logZ, var = 0.0, 0.0
    P = marginals ? Matrix{Float64}(I, n, n) : nothing
    Pse = marginals ? zeros(n, n) : nothing
    used = Pair{Vector{Int}, Symbol}[]
    s64 = nothing
    nstages_max = 0
    for (c, C) in enumerate(comps)
        length(C) < 2 && continue
        Wc = W[C, C]
        nc = length(C)
        nedges = count(!iszero, Wc) ÷ 2
        work = Float64(nc)^4 * 2.0^(nc / 2) * (marginals ? nedges + 1 : 1)
        mc = method === :auto ? (work <= maxwork ? :exact : :glauber) : method
        push!(used, C => mc)
        if mc === :exact
            l, Pc = _matching_exact(Wc, λ, marginals)
            logZ += l
            marginals && (P[C, C] .= Pc)
        else
            s64 === nothing && (s64 = _resolve_seed(seed))
            l, se, Pc, Psec, K = _matching_glauber(Wc, Float64(λ), marginals, nsweeps,
                                                   nchains, burnin, _block_seed(s64, c))
            logZ += l
            var += se^2
            nstages_max = max(nstages_max, K)
            if marginals
                P[C, C] .= Pc
                Pse[C, C] .= Psec
            end
        end
    end
    methods = unique(last.(used))
    meth = isempty(methods) ? :exact : length(methods) == 1 ? only(methods) : :mixed
    sampled = s64 !== nothing
    return MatchingResult(λ, logZ, meth, sqrt(var), P, Pse,
                          sampled ? Int(nsweeps) : 0, sampled ? Int(nchains) : 0,
                          sampled ? Int(burnin) : 0, nstages_max, s64, used)
end

# Connected components of the support of W, by breadth-first search.
function _components(W::AbstractMatrix)
    n = size(W, 1)
    seen = falses(n)
    comps = Vector{Vector{Int}}()
    for s in 1:n
        seen[s] && continue
        C = [s]
        seen[s] = true
        k = 1
        while k <= length(C)
            u = C[k]
            for v in 1:n
                if !seen[v] && !iszero(W[u, v])
                    seen[v] = true
                    push!(C, v)
                end
            end
            k += 1
        end
        push!(comps, sort!(C))
    end
    return comps
end

# B = I + λW: its loop hafnian sums over matchings (a loop of weight 1 = unmatched).
function _lhaf_matrix(W::AbstractMatrix, λ::Real)
    T = promote_type(eltype(W), typeof(λ), Int)
    B = Matrix{T}(undef, size(W)...)
    B .= λ .* W
    for i in axes(B, 1)
        B[i, i] = one(T)
    end
    return B
end

_lhaf(B::Matrix{<:Integer}) = loop_hafnian(BigInt, B)
_lhaf(B::Matrix{<:Rational}) = loop_hafnian(Rational{BigInt}, B)
_lhaf(B::Matrix) = loop_hafnian(B)

_logpos(x::Real) = x > 0 ? Float64(log(big(x))) :
    throw(ArgumentError("a matching partition function came out as $x ≤ 0, which is " *
                        "impossible: floating-point cancellation in the loop hafnian; " *
                        "use exact (integer or rational) weights or method = :glauber"))

function _matching_exact(W::AbstractMatrix, λ::Real, marginals::Bool)
    B = _lhaf_matrix(W, λ)
    Z = _lhaf(B)
    logZ = _logpos(Z)
    marginals || return logZ, nothing
    n = size(W, 1)
    P = zeros(n, n)
    for v in 1:n, u in 1:(v - 1)
        iszero(W[u, v]) && continue
        keep = [k for k in 1:n if k != u && k != v]
        Zuv = isempty(keep) ? one(Z) : _lhaf(B[keep, keep])
        P[u, v] = P[v, u] = Float64(B[u, v] * Zuv / Z)
    end
    for v in 1:n
        P[v, v] = 1 - sum(P[u, v] for u in 1:n if u != v; init = 0.0)
    end
    return logZ, P
end

# Glauber dynamics with annealing in t, at activity tλw_e, t from t₁ to 1.
# Z(t_{k-1})/Z(t_k) = E_{t_k}[(t_{k-1}/t_k)^{|M|}], with t₀ = 0 giving P_{t₁}(∅) = 1/Z(t₁).
function _matching_glauber(W::AbstractMatrix, λ::Float64, marginals::Bool, nsweeps::Integer,
                           nchains::Integer, burnin::Integer, seed::UInt64)
    n = size(W, 1)
    eu, ev, ew = Int[], Int[], Float64[]
    for v in 1:n, u in 1:(v - 1)
        iszero(W[u, v]) && continue
        push!(eu, u); push!(ev, v); push!(ew, Float64(W[u, v]))
    end
    m = length(eu)
    # Schedule: t₁ with t₁λΣw ≤ 1 (so P(∅) ≥ 1/e), then ratios 1 - 1/ν, ν = ⌊n/2⌋,
    # so each ratio's expectation is at least about 1/e.
    tot = λ * sum(ew)
    ts = Float64[]
    if tot > 0
        t = min(1.0, 1 / tot)
        push!(ts, t)
        r = 1 - 1 / max(1, n ÷ 2)
        r = max(r, 0.5)
        while t < 1
            t = min(1.0, t / r)
            push!(ts, t)
        end
    end
    K = length(ts)
    K == 0 && return 0.0, 0.0, Matrix{Float64}(I, n, n), zeros(n, n), 0
    est = zeros(K, nchains)                  # per stage and chain: mean of the ratio
    occ = marginals ? zeros(m, nchains) : zeros(0, nchains)
    unm = marginals ? zeros(n, nchains) : zeros(0, nchains)
    Threads.@threads for c in 1:nchains
        rng = _block_rng(seed, c)
        mate = zeros(Int, n)
        inM = falses(m)
        size_ = 0
        for k in 1:K
            a = ts[k] * λ
            ratio = k == 1 ? 0.0 : ts[k - 1] / ts[k]
            for s in 1:(burnin + nsweeps)
                for _ in 1:m
                    e = rand(rng, 1:m)
                    u, v = eu[e], ev[e]
                    if inM[e]
                        inM[e] = false; mate[u] = 0; mate[v] = 0; size_ -= 1
                    end
                    if mate[u] == 0 && mate[v] == 0
                        x = a * ew[e]
                        if rand(rng) * (1 + x) < x
                            inM[e] = true; mate[u] = v; mate[v] = u; size_ += 1
                        end
                    end
                end
                s <= burnin && continue
                est[k, c] += (k == 1 ? Float64(size_ == 0) : ratio^size_) / nsweeps
                if marginals && k == K
                    for e in 1:m
                        inM[e] && (occ[e, c] += 1 / nsweeps)
                    end
                    for v in 1:n
                        mate[v] == 0 && (unm[v, c] += 1 / nsweeps)
                    end
                end
            end
        end
    end
    logZ, var = 0.0, 0.0
    for k in 1:K
        x = view(est, k, :)
        μ = sum(x) / nchains
        μ > 0 || throw(ArgumentError(
            "annealing stage $k of $K saw no event in $nsweeps sweeps × $nchains chains: " *
            "increase nsweeps"))
        se = sqrt(sum(abs2, x .- μ) / (nchains - 1) / nchains)
        logZ -= log(μ)
        var += (se / μ)^2
    end
    marginals || return logZ, sqrt(var), nothing, nothing, K
    P, Pse = zeros(n, n), zeros(n, n)
    for e in 1:m
        x = view(occ, e, :)
        μ = sum(x) / nchains
        se = sqrt(sum(abs2, x .- μ) / (nchains - 1) / nchains)
        u, v = eu[e], ev[e]
        P[u, v] = P[v, u] = μ
        Pse[u, v] = Pse[v, u] = se
    end
    for v in 1:n
        x = view(unm, v, :)
        μ = sum(x) / nchains
        P[v, v] = μ
        Pse[v, v] = sqrt(sum(abs2, x .- μ) / (nchains - 1) / nchains)
    end
    return logZ, sqrt(var), P, Pse, K
end
