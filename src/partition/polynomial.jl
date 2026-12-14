"""
    partition_polynomial(A; selfloops = false) -> Vector

The coefficients ``c_0, …, c_n`` of the permanental polynomial

```math
Z_λ(A) = \\operatorname{per}(I + λA) = \\sum_{k=0}^{n} c_k λ^k, \\qquad
c_k = \\sum_{|S| = k} \\operatorname{per}(A[S]),
```

so `c[k + 1]` is the total weight of the configurations covering exactly ``k``
vertices. Computed exactly by MatrixPermanents.jl's `permanental_polynomial` (``n + 1``
exact permanents and interpolation), for integer and rational `A`; floating-point `A`
is refused (convert it, e.g. with `rationalize.(A)`). The same coefficients give
``\\operatorname{per}(xI - A) = \\sum_k (-1)^k c_k x^{n-k}``.

# Examples

```jldoctest
julia> P3 = [0 1 0; 1 0 1; 0 1 0];   # path on three vertices: Zλ = 1 + 2λ²

julia> partition_polynomial(P3)
4-element Vector{BigInt}:
 1
 0
 2
 0
```
"""
function partition_polynomial(A::AbstractMatrix; selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    eltype(A) <: Union{Integer, Rational} || throw(ArgumentError(
        "partition_polynomial needs exact entries (integers or rationals); got " *
        "$(eltype(A)): convert first, e.g. rationalize.(A)"))
    return permanental_polynomial(_dense(promote_type(eltype(A), Int).(A)))
end
