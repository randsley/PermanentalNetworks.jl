# A null model that keeps degrees and reciprocity: the interacting directed
# configuration model (Boguñá & Serrano, arXiv:2412.15923, section III.A.2).

"""
    ReciprocalNull

The fitted null model and samples returned by [`reciprocal_null`](@ref). Fields:

* `x`, `y`: the out- and in-fugacities of the vertices (``e^{-βε_{\\text{out},i}}`` and
  ``e^{-βε_{\\text{in},i}}`` up to the chemical potential).
* `K`: the reciprocity interaction ``e^{-βΔε}``: above 1 favours reciprocated pairs,
  below 1 disfavours them. `Inf` when every edge is reciprocated (one-way edges then have
  probability 0; `x == y` are the fugacities of the reciprocated pairs).
* `kout`, `kin`, `nreciprocated`: the targets, from the observed network.
* `iterations`, `residual`: the Newton steps used and the largest difference
  between an expected and a target count at the end.
* `samples`: the sampled networks, each a `BitMatrix` with zero diagonal.
* `seed`: the seed; sample `s` uses its own stream derived from it.
"""
struct ReciprocalNull
    x::Vector{Float64}
    y::Vector{Float64}
    K::Float64
    kout::Vector{Int}
    kin::Vector{Int}
    nreciprocated::Int
    iterations::Int
    residual::Float64
    samples::Vector{BitMatrix}
    seed::UInt64
end

function Base.show(io::IO, r::ReciprocalNull)
    print(io, "ReciprocalNull(n = ", length(r.x), ", K = ", r.K, ", ", length(r.samples),
          " samples, residual = ", r.residual, ")")
end

"""
    reciprocal_null(A; nsamples = 100, seed = nothing, tol = 1e-8,
                    maxiter = 200) -> ReciprocalNull

Samples from the maximum-entropy ensemble of directed simple graphs whose expected
out-degrees, in-degrees and number of reciprocated pairs equal those of the 0/1 matrix
`A`: the interacting directed configuration model of Boguñá & Serrano
(arXiv:2412.15923). Pairs ``\\{i, j\\}`` are independent; with ``a = x_i y_j``,
``b = x_j y_i``, the pair is empty, ``i → j`` only, ``j → i`` only, or reciprocated with
probabilities proportional to

```math
1, \\quad a, \\quad b, \\quad K a b .
```

The fugacities ``x, y`` and the interaction ``K`` are fitted so that the expected degrees
and the expected number of reciprocated pairs match, to within `tol` (absolute, on
counts), by damped Newton steps on their logarithms (the fit is a convex problem; see
the Theory page); failure to converge in `maxiter` steps throws an `ArgumentError`
naming the residual. When every edge of `A` is reciprocated the model is
the undirected configuration model on reciprocated pairs (``K = ∞``). A vertex with an
out- or in-degree of ``n - 1`` would need an infinite fugacity: refused.

`A` must be 0/1 (any real type): a weighted network throws an `ArgumentError` rather than
being binarised silently. Each sample `s` is drawn from its own random stream seeded from
`(seed, s)`, so results do not depend on the number of threads.

# Examples

```jldoctest
julia> A = [0 1 1 0 0 0; 1 0 0 0 1 0; 0 0 0 1 1 0; 0 0 1 0 0 1; 0 0 0 0 0 1; 1 0 0 0 0 0];

julia> null = reciprocal_null(A; nsamples = 4000, seed = 1);   # 10 edges, 2 reciprocated pairs

julia> null.nreciprocated, null.residual < 1e-8, null.K > 1   # K > 1: reciprocity favoured
(2, true, true)

julia> abs(sum(sum, null.samples) / 4000 - 10) < 0.2           # 10 edges on average
true
```
"""
function reciprocal_null(A::AbstractMatrix; nsamples::Integer = 100,
                         seed::Union{Nothing, Integer} = nothing, tol::Real = 1e-8,
                         maxiter::Integer = 200)
    B = _binary_support(A)
    n = size(A, 1)
    nsamples >= 1 || throw(ArgumentError("nsamples must be at least 1; got $nsamples"))
    tol > 0 || throw(ArgumentError("tol must be positive; got $tol"))
    kout = vec(sum(B; dims = 2))
    kin = vec(sum(B; dims = 1))
    L = sum(B .& transpose(B)) ÷ 2
    m = sum(kout)
    for i in 1:n
        (kout[i] < n - 1 && kin[i] < n - 1) || n == 1 || throw(ArgumentError(
            "vertex $i has out-degree $(kout[i]) and in-degree $(kin[i]) among $n vertices: " *
            "a degree of n - 1 = $(n - 1) needs an infinite fugacity, so this null cannot be fitted"))
    end
    x, y, K, iters, res = 2L == m && m > 0 ? _fit_symmetric(kout, tol, maxiter) :
                                             _fit_reciprocal(kout, kin, L, tol, maxiter)
    s64 = _resolve_seed(seed)
    samples = [_sample_reciprocal(x, y, K, _block_rng(s64, s)) for s in 1:nsamples]
    return ReciprocalNull(x, y, K, kout, kin, L, iters, res, samples, s64)
end

# The edges of a 0/1 adjacency matrix; anything else is refused, never binarised silently.
function _binary_support(A::AbstractMatrix)
    validate_adjacency(A)
    n = size(A, 1)
    for j in 1:n, i in 1:n
        a = A[i, j]
        (iszero(a) || isone(a)) || throw(ArgumentError(
            "A[$i, $j] = $a: reciprocal_null preserves binary degrees and reciprocity, so A " *
            "must be 0/1; binarise it explicitly (for example A .> 0) if that is what you mean"))
    end
    return BitMatrix(A .!= 0)
end

# Pair probabilities (one-way i → j, one-way j → i, reciprocated).
@inline function _pair_probs(xi, yj, xj, yi, K)
    a, b = xi * yj, xj * yi
    if isinf(K)                     # only reciprocated pairs: a = b = z_i z_j
        return 0.0, 0.0, a / (1 + a)
    end
    D = 1 + a + b + K * a * b
    return a / D, b / D, K * a * b / D
end

function _expected(x, y, K)
    n = length(x)
    eout, ein = zeros(n), zeros(n)
    er = 0.0
    for i in 1:n, j in (i + 1):n
        pa, pb, pr = _pair_probs(x[i], y[j], x[j], y[i], K)
        eout[i] += pa + pr
        ein[j] += pa + pr
        eout[j] += pb + pr
        ein[i] += pb + pr
        er += pr
    end
    return eout, ein, er
end

# The fit maximises entropy subject to the expected counts: equivalently, it minimises
# the convex function F(θ) = Σ_pairs log D_pair(θ) − θ·targets over the logarithms θ of
# the parameters, whose gradient is (expected − target) counts and whose Hessian is
# their covariance. Damped Newton with a backtracking line search; parameters whose
# target is 0 stay at θ = −∞ (probability 0). Pair (i, j)'s states other than "empty"
# are given by `states(i, j)`: tuples of parameter indices, each state's log-weight
# being the sum of θ over its tuple.
function _fit_newton(states, θ0::Vector{Float64}, target::Vector{Float64}, n, tol, maxiter)
    θ = copy(θ0)
    free = findall(isfinite, θ)
    P = length(θ)
    function evaluate(θ, want_derivatives::Bool)
        F = 0.0
        g = zeros(P)
        H = want_derivatives ? zeros(P, P) : zeros(0, 0)
        for i in 1:n, j in (i + 1):n
            st = states(i, j)
            lw = map(f -> sum(θ[k] for k in f), st)
            mx = max(0.0, maximum(lw))
            w = map(l -> exp(l - mx), lw)
            Z = exp(-mx) + sum(w)
            F += mx + log(Z)
            p = map(x -> x / Z, w)
            for (f, ps) in zip(st, p), k in f
                g[k] += ps
            end
            want_derivatives || continue
            for (f, ps) in zip(st, p), k in f, l in f
                H[k, l] += ps
            end
            for (f1, p1) in zip(st, p), (f2, p2) in zip(st, p), k in f1, l in f2
                H[k, l] -= p1 * p2
            end
        end
        for k in free
            F -= θ[k] * target[k]
        end
        g .-= target
        return F, g, H
    end
    res = Inf
    for it in 0:maxiter
        F, g, H = evaluate(θ, true)
        gf = g[free]
        res = maximum(abs, gf; init = 0.0)
        res <= tol && return θ, it, res
        Hf = H[free, free]
        δ = 1e-12 * max(1.0, maximum(abs, Hf; init = 0.0))
        Δ = -((Hf + δ * LinearAlgebra.I) \ gf)   # the ridge handles the x ↔ 1/y gauge
        t, slope = 1.0, dot(gf, Δ)
        while true
            θn = copy(θ)
            θn[free] .+= t .* Δ
            Fn, _, _ = evaluate(θn, false)
            # Near the optimum the decrease is below the rounding of F: allow for it.
            if Fn <= F + 1e-4 * t * slope + 64 * eps(max(abs(F), 1.0))
                θ = θn
                break
            end
            t /= 2
            t < 1e-14 && throw(ArgumentError(
                "reciprocal_null: the fit stalled (largest residual $res); the degrees and " *
                "reciprocity may be at the edge of what the model can reach"))
        end
    end
    throw(ArgumentError("reciprocal_null: the fit did not converge in $maxiter Newton " *
                        "steps (largest residual $res); the degrees and reciprocity may be " *
                        "at the edge of what the model can reach"))
end

function _fit_reciprocal(kout, kin, L, tol, maxiter)
    n = length(kout)
    m = max(sum(kout), 1)
    lg(k) = k == 0 ? -Inf : log(k / sqrt(m))
    θ0 = [lg.(kout); lg.(kin); L == 0 ? -Inf : 0.0]
    target = Float64[kout; kin; L]
    states(i, j) = ((i, n + j), (j, n + i), (i, n + j, j, n + i, 2n + 1))
    θ, it, res = _fit_newton(states, θ0, target, n, tol, maxiter)
    return exp.(θ[1:n]), exp.(θ[(n + 1):(2n)]), exp(θ[2n + 1]), it, res
end

# Every edge reciprocated: p(i ↔ j) = z_i z_j / (1 + z_i z_j), fitted to the degrees.
function _fit_symmetric(k, tol, maxiter)
    n = length(k)
    θ0 = [ki == 0 ? -Inf : log(ki / sqrt(max(sum(k), 1))) for ki in k]
    states(i, j) = ((i, j),)
    θ, it, res = _fit_newton(states, θ0, Float64.(k), n, tol, maxiter)
    z = exp.(θ)
    return z, copy(z), Inf, it, res
end

function _sample_reciprocal(x, y, K, rng)
    n = length(x)
    S = falses(n, n)
    for i in 1:n, j in (i + 1):n
        pa, pb, pr = _pair_probs(x[i], y[j], x[j], y[i], K)
        u = rand(rng)
        if u < pr
            S[i, j] = S[j, i] = true
        elseif u < pr + pa
            S[i, j] = true
        elseif u < pr + pa + pb
            S[j, i] = true
        end
    end
    return S
end

"""
    null_comparison(f, A; null = :reciprocal, nsamples = 100, seed = nothing)
        -> NamedTuple

Compares a statistic `f` (a function of an adjacency matrix returning a real number) of
the 0/1 network `A` with its distribution under a null model that keeps the expected
degrees and reciprocity ([`reciprocal_null`](@ref)). Returns

`(observed, null_mean, null_std, excess, excess_stderr, nsamples, seed, values)`

with `excess = observed - null_mean`, `null_std` the standard deviation of `f` across
the null samples, `excess_stderr = null_std / √nsamples` the sampling error of
`null_mean`, and `values` the statistic on each sample.

`null` is `:reciprocal`, or a `ReciprocalNull` already fitted to `A`, whose samples are
reused (so `nsamples` and `seed` are refused with it). No null that ignores reciprocity is offered: at small λ, ``\\log Z_λ ≈ c_2
λ^2`` is dominated by reciprocated pairs (see [`small_lambda_terms`](@ref)), so such a
null would mostly measure reciprocity. If `f` is itself random, its randomness adds to
`null_std`.

# Examples

```jldoctest
julia> A = [0 1 1 0 0 0; 1 0 0 0 1 0; 0 0 0 1 1 0; 0 0 1 0 0 1; 0 0 0 0 0 1; 1 0 0 0 0 0];

julia> r = null_comparison(B -> logpartition(B; λ = 0.5).logZ, A; nsamples = 500, seed = 1);

julia> r.observed ≈ logpartition(A; λ = 0.5).logZ, length(r.values)
(true, 500)
```
"""
function null_comparison(f, A::AbstractMatrix; null = :reciprocal,
                         nsamples::Union{Nothing, Integer} = nothing,
                         seed::Union{Nothing, Integer} = nothing)
    if null isa ReciprocalNull
        nsamples === nothing && seed === nothing || throw(ArgumentError(
            "nsamples and seed have no effect on a ReciprocalNull that is already sampled: " *
            "give them to reciprocal_null"))
        B = _binary_support(A)
        (vec(sum(B; dims = 2)) == null.kout && vec(sum(B; dims = 1)) == null.kin &&
         sum(B .& transpose(B)) ÷ 2 == null.nreciprocated) ||
            throw(ArgumentError("the ReciprocalNull given was not fitted to A (its target " *
                                "degrees or reciprocated pairs differ from those of A)"))
        nl = null
    elseif null === :reciprocal
        nl = reciprocal_null(A; nsamples = something(nsamples, 100), seed)
    else
        throw(ArgumentError("null = $(repr(null)) is not offered: only :reciprocal (or a " *
                            "fitted ReciprocalNull), since log Zλ at small λ is dominated " *
                            "by reciprocity and a null that does not keep it would mostly " *
                            "measure reciprocity"))
    end
    obs = _real_stat(f(A), "A")
    vals = [_real_stat(f(S), "null sample $s") for (s, S) in enumerate(nl.samples)]
    k = length(vals)
    μ = sum(vals) / k
    sd = k > 1 ? sqrt(sum(abs2, vals .- μ) / (k - 1)) : NaN
    return (; observed = obs, null_mean = μ, null_std = sd, excess = obs - μ,
            excess_stderr = sd / sqrt(k), nsamples = k, seed = nl.seed, values = vals)
end

function _real_stat(v, what)
    v isa Real && isfinite(v) || throw(ArgumentError(
        "f must return a finite real number; on $what it returned $(repr(v))"))
    return Float64(v)
end
