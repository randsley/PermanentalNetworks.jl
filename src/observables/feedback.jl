# Signed networks: how far positive and negative feedback cancel.

"""
    feedback_balance(J; λ, kwargs...) -> NamedTuple

How far positive and negative feedback cancel in the signed interaction matrix `J` of a
linear system ``\\dot x = Jx`` (a Jacobian, or the community matrix of ecology):

```math
Φ_λ(J) = \\frac{\\det(I - λJ)}{\\operatorname{per}(I + λ|J|)} ∈ [-1, 1].
```

Both sums run over the same configurations of disjoint cycles, with the same absolute
weights. In the determinant, each cycle counts with the opposite of the sign of its product,
so a configuration is positive unless it has an odd number of positive cycles. ``Φ = 1`` when
no cycle is positive; near 0, the two kinds cancel. Entries on the diagonal are
self-regulation, cycles of length 1.

Returns `(; λ, ratio, lower, upper, logabsdet, detsign, partition)`: `ratio` is ``Φ``;
`lower` and `upper` bracket it, from the certified bounds on ``\\log Z_λ(|J|)`` in `partition`
(a [`PartitionResult`](@ref)), and equal it when that is exact; `logabsdet` and `detsign` are
those of ``\\det(I - λJ)``, computed exactly (seconds for 100 vertices). Other keywords go to [`logpartition`](@ref).

If the system is stable, ``Φ_λ > 0`` for every ``λ ≥ 0``. The converse is false:
``Φ_λ > 0`` for every ``λ`` only rules out positive real eigenvalues, not growing oscillations.

See [`feedback_by_order`](@ref) for the balance at each number of vertices.

```jldoctest
julia> J = [-1 -1; 1 0];   # a self-limited prey and its predator

julia> feedback_balance(J; λ = 1).ratio ≈ 1    # no positive cycle
true

julia> feedback_balance(abs.(J); λ = 1).ratio ≈ -1/3    # (1 - 1 - 1) / (1 + 1 + 1)
true
```
"""
function feedback_balance(J::AbstractMatrix; λ::Real, kwargs...)
    _check_signed(J)
    _check_lambda(λ)
    detsign, logabsdet = _exact_logdet(J, λ)
    part = logpartition(abs.(J); selfloops = true, kwargs..., λ)
    # |det| ≤ per, whatever the rounding or the sampling error of log per.
    Φ(l) = iszero(detsign) ? 0.0 : detsign * exp(min(logabsdet - l, 0.0))
    lower, upper = minmax(Φ(part.loglower), Φ(part.logupper))
    return (; λ, ratio = Φ(part.logZ), lower, upper, logabsdet, detsign, partition = part)
end

"""
    feedback_by_order(J) -> NamedTuple

The balance of positive and negative feedback in the signed integer or rational matrix `J`,
for each number ``k = 1, …, n`` of vertices covered by cycles. Returns `(; net, total,
ratio)`, vectors indexed by ``k``, with

```math
\\det(I - λJ) = 1 + \\sum_k \\mathrm{net}_k λ^k, \\qquad
\\operatorname{per}(I + λ|J|) = 1 + \\sum_k \\mathrm{total}_k λ^k,
```

`net` and `total` exact, and `ratio = net ./ total`, `NaN` where there is no feedback at all.
See [`feedback_balance`](@ref) for the signs.

This is the *weighted feedback* of Dambacher et al. (2003), with the opposite sign: they
count stabilising feedback as negative, ``wF_k = -\\mathrm{ratio}_k``. (Where there is no
feedback, their program gives 1.) If ``\\dot x = Jx`` is stable, every `net` is positive.

```jldoctest
julia> J = [-1 -1 -1; 1 0 -1; 1 1 0];   # omnivory: 3 eats 1 and 2, and 2 eats 1

julia> r = feedback_by_order(J);

julia> Int.(r.net), Int.(r.total)
([1, 3, 1], [1, 3, 3])
```
"""
function feedback_by_order(J::AbstractMatrix)
    _check_signed(J)
    T = eltype(J)
    T <: Union{Integer, Rational} || throw(ArgumentError(
        "feedback_by_order needs exact entries (integers or rationals); got $T: convert " *
        "first, e.g. rationalize.(J)"))
    B = Matrix{T <: Integer ? BigInt : Rational{BigInt}}(J)
    total = partition_polynomial(abs.(B); selfloops = true)[2:end]
    net = _characteristic_coefficients(B)
    ratio = [iszero(t) ? NaN : Float64(c // t) for (c, t) in zip(net, total)]
    return (; net, total, ratio)
end

function _check_signed(J::AbstractMatrix)
    eltype(J) <: Real || throw(ArgumentError("J must have real entries; got $(eltype(J))"))
    Base.require_one_based_indexing(J)
    m, n = size(J)
    m == n || throw(ArgumentError("J must be square; got a $m×$n matrix"))
    n >= 1 || throw(ArgumentError("J must have at least one vertex; got a 0×0 matrix"))
    for I in CartesianIndices(J)
        isfinite(J[I]) || throw(ArgumentError("J[$(I[1]), $(I[2])] = $(J[I]) is not finite"))
    end
    return J
end

# Sign and log|det(I - λJ)|. The determinant can cancel completely, so it is computed in
# integers: every float is a rational, and each row is cleared of denominators.
function _exact_logdet(J::AbstractMatrix, λ::Real)
    n = size(J, 1)
    K = I - Rational{BigInt}(λ) * Matrix{Rational{BigInt}}(J)
    s = [lcm(denominator.(view(K, i, :))) for i in 1:n]
    d = det(BigInt[numerator(s[i] * K[i, j]) for i in 1:n, j in 1:n])
    iszero(d) && return 0, -Inf
    return Int(sign(d)), Float64(log(BigFloat(abs(d))) - sum(log ∘ BigFloat, s))
end

# c₁, …, cₙ in det(xI - B) = xⁿ + c₁xⁿ⁻¹ + … + cₙ, by Faddeev and LeVerrier's recursion; the
# divisions are exact. With x = 1/λ, these are the coefficients of det(I - λB).
function _characteristic_coefficients(B::Matrix{T}) where {T <: Union{BigInt, Rational{BigInt}}}
    n = size(B, 1)
    c = Vector{T}(undef, n)
    M = Matrix{T}(I, n, n)
    for k in 1:n
        BM = B * M
        c[k] = _exact_div(-tr(BM), k)
        M = BM + c[k] * I
    end
    return c
end
_exact_div(a::BigInt, k::Int) = div(a, k)
_exact_div(a::Rational, k::Int) = a / k
