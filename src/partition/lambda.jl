# Choosing λ: grids, calibration to a target occupancy, small-λ expansion.

"""
    lambda_grid(A; n = 25, lo = 0.01 / r(A), hi = 100 / r(A)) -> Vector{Float64}

`n` values of λ spaced evenly in ``\\log λ`` from `lo` to `hi`. The default range is
scaled by ``r(A)``, the smaller of the largest row sum and the largest column sum of
`A`: below ``1/r(A)`` the walk estimator applies (``μ = 1/(λ r(A))``), and the default
range spans two decades either side of it. `A` with no edges has no natural scale:
give `lo` and `hi`.

# Examples

```jldoctest
julia> lambda_grid([0 2; 2 0]; n = 3) ≈ [0.005, 0.5, 50]
true
```
"""
function lambda_grid(A::AbstractMatrix; n::Integer = 25, lo::Union{Nothing, Real} = nothing,
                     hi::Union{Nothing, Real} = nothing, selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    n >= 2 || throw(ArgumentError("n must be at least 2; got $n"))
    if lo === nothing || hi === nothing
        r = Float64(_radius(A))
        r > 0 || throw(ArgumentError("A has no edges, so it sets no scale for λ: give lo and hi"))
        lo = lo === nothing ? 0.01 / r : lo
        hi = hi === nothing ? 100 / r : hi
    end
    (isfinite(lo) && isfinite(hi) && 0 < lo < hi) ||
        throw(ArgumentError("need 0 < lo < hi, both finite; got lo = $lo, hi = $hi"))
    l, h = log(Float64(lo)), log(Float64(hi))
    g = [exp(l + (h - l) * (k - 1) / (n - 1)) for k in 1:n]
    g[1], g[end] = lo, hi
    return g
end

"""
    calibrate_lambda(A; occupancy = 0.5, tol = 1e-3, method = :exact,
                     selfloops = false, kwargs...) -> NamedTuple

Find ``λ^*`` at which the expected number of non-idle vertices is `occupancy · n`
(``n`` vertices), by bisection in ``\\log λ``. This is valid because occupancy is
non-decreasing in λ: ``d\\,E|S| / d \\log λ = \\operatorname{Var}|S| ≥ 0`` (see the
Theory page). Stops when the occupancy fraction is within `tol` of the target.

Returns `(λ = λ^*, occupancy, regime, mu)`, with the occupancy fraction reached and
[`regime`](@ref) at ``λ^*``. The marginals are computed with `method` (and the other
keywords, passed to [`marginals`](@ref)); the default `:exact` keeps the bisection
monotone, which approximate marginals need not be.

`occupancy` must lie in ``(0, ρ_{\\max})``, where ``ρ_{\\max}`` is the largest share of
vertices that disjoint cycles can cover (the limit as ``λ → ∞``); a larger target throws
an `ArgumentError` naming the share reached.

# Examples

```jldoctest
julia> P3 = [0 1 0; 1 0 1; 0 1 0];   # path: occupancy 4λ²/(1 + 2λ²) of 3

julia> c = calibrate_lambda(P3; occupancy = 1/3, tol = 1e-10);

julia> round(c.λ; digits = 6)        # 4λ²/(1 + 2λ²) = 1, so λ = 1/√2
0.707107
```
"""
function calibrate_lambda(A::AbstractMatrix; occupancy::Real = 0.5, tol::Real = 1e-3,
                          method::Symbol = :exact, selfloops::Bool = false, kwargs...)
    validate_adjacency(A; selfloops)
    n = size(A, 1)
    0 < occupancy < 1 || throw(ArgumentError("occupancy must lie strictly between 0 and 1; got $occupancy"))
    tol > 0 || throw(ArgumentError("tol must be positive; got $tol"))
    r = Float64(_radius(A))
    r > 0 || throw(ArgumentError("A has no edges, so no λ gives a positive occupancy"))
    function frac(λ)
        f = _occupancy(marginals(A; λ, method, selfloops, kwargs...)) / n
        isfinite(f) || throw(ArgumentError("the occupancy at λ = $λ is not finite ($f)"))
        return f
    end
    lo, hi = 0.01 / r, 100 / r
    flo = frac(lo)
    while flo > occupancy
        lo /= 100
        lo > floatmin(Float64) || throw(ArgumentError("occupancy $occupancy is reached for no λ > 0"))
        flo = frac(lo)
    end
    fhi = frac(hi)
    for _ in 1:8
        fhi >= occupancy && break
        hi *= 100
        fhi = frac(hi)
    end
    fhi >= occupancy || throw(ArgumentError(
        "occupancy $occupancy is above what disjoint cycles reach: $(round(fhi; digits = 6)) " *
        "of the vertices at λ = $hi"))
    λ, f = abs(flo - occupancy) <= abs(fhi - occupancy) ? (lo, flo) : (hi, fhi)
    while abs(f - occupancy) > tol && log(hi / lo) > 1e-14
        mid = sqrt(lo * hi)
        fm = frac(mid)
        fm < occupancy ? (lo = mid) : (hi = mid)
        λ, f = mid, fm
    end
    reg, μ = regime(A; λ, selfloops)
    return (; λ, occupancy = f, regime = reg, mu = μ)
end

"""
    small_lambda_terms(A) -> (; c2, c3)

The first terms of ``\\log Z_λ = c_2 λ^2 + c_3 λ^3 + O(λ^4)`` for `A` with a zero
diagonal:

* ``c_2 = \\sum_{i<j} A_{ij} A_{ji}``, the reciprocated weight (each 2-cycle once);
* ``c_3 = \\sum_{i<j<k} (A_{ij}A_{jk}A_{ki} + A_{ik}A_{kj}A_{ji}) = \\operatorname{tr}(A^3)/3``,
  the weight of directed triangles, each directed 3-cycle once.

They are the coefficients of ``λ^2`` and ``λ^3`` in ``Z_λ`` itself (see
[`partition_polynomial`](@ref)), since ``Z_λ`` has no linear term. Exact for exact
element types.

# Examples

```jldoctest
julia> A = [0 1 1; 1 0 1; 0 1 0];   # 1↔2, 2↔3 reciprocated; triangle 1→3→2→1

julia> small_lambda_terms(A)
(c2 = 2, c3 = 1)
```
"""
function small_lambda_terms(A::AbstractMatrix)
    validate_adjacency(A)
    B = promote_type(eltype(A), Int).(A)   # Bool → Int, so that products count
    c2 = _exact_half(sum(B .* transpose(B)))
    c3 = _div3(sum((B * B) .* transpose(B)))
    return (; c2, c3)
end

_exact_half(x::Integer) = x ÷ 2
_exact_half(x) = x / 2
_div3(x::Integer) = x ÷ 3
_div3(x) = x / 3
