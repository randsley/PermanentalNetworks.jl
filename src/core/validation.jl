# Input checks and small structural helpers.

"""
    validate_adjacency(A; selfloops = false) -> A

Check that `A` is an adjacency matrix this package accepts, and return it unchanged.
`A[i, j]` is the weight of the edge `i → j`. `A` must be square with at least one
vertex, with real, finite, non-negative entries (dense or sparse). Its diagonal must
be zero unless `selfloops = true`, in which case `A[i, i]` is the weight of a
self-loop at `i`. Throws an `ArgumentError` that names the first offending entry.

# Examples

```jldoctest
julia> validate_adjacency([0 1; 1 0])
2×2 Matrix{Int64}:
 0  1
 1  0

julia> validate_adjacency([0 -1; 1 0])
ERROR: ArgumentError: A[1, 2] = -1: entries must be finite and non-negative
[...]

julia> validate_adjacency([1 1; 1 0])
ERROR: ArgumentError: A[1, 1] = 1 is a self-loop: the diagonal of A must be zero unless selfloops = true
[...]
```
"""
function validate_adjacency(A::AbstractMatrix{<:Real}; selfloops::Bool = false)
    Base.require_one_based_indexing(A)
    m, n = size(A)
    m == n || throw(ArgumentError("A must be square; got a $m×$n matrix"))
    n >= 1 || throw(ArgumentError("A must have at least one vertex; got a 0×0 matrix"))
    _check_entries(A)
    if !selfloops
        @inbounds for i in 1:n
            a = A[i, i]
            iszero(a) || throw(ArgumentError("A[$i, $i] = $a is a self-loop: the diagonal of A " *
                                             "must be zero unless selfloops = true"))
        end
    end
    return A
end

validate_adjacency(A::AbstractMatrix; selfloops::Bool = false) =
    throw(ArgumentError("A must have real entries; got element type $(eltype(A))"))
validate_adjacency(A; selfloops::Bool = false) =
    throw(ArgumentError("A must be a matrix; got $(typeof(A))"))

_check_entry(a, i, j) = (isfinite(a) && a >= 0) ||
    throw(ArgumentError("A[$i, $j] = $a: entries must be finite and non-negative"))

function _check_entries(A::AbstractMatrix)
    @inbounds for j in axes(A, 2), i in axes(A, 1)
        _check_entry(A[i, j], i, j)
    end
    return nothing
end

function _check_entries(A::SparseMatrixCSC)
    rows, vals = rowvals(A), nonzeros(A)
    @inbounds for j in axes(A, 2), k in nzrange(A, j)
        _check_entry(vals[k], rows[k], j)
    end
    return nothing
end

function _check_lambda(λ)
    λ isa Real || throw(ArgumentError("λ must be a real number; got $(typeof(λ))"))
    (isfinite(λ) && λ >= 0) || throw(ArgumentError("λ must be finite and non-negative; got $λ"))
    return λ
end

# r(A) = min(largest row sum, largest column sum). For a zero diagonal, the dominance
# factor of I + λA is μ = 1/(λ r(A)) (theory.md, "Regimes").
# Summed in floating point, so that large integer weights cannot wrap around.
_radius(A::AbstractMatrix) = min(maximum(sum(float, A; dims = 2)), maximum(sum(float, A; dims = 1)))

# The element type of 1 + λA: wide enough for both (Bool → Int), and BigInt when an entry
# would not fit in a machine integer, which would otherwise wrap around silently.
function _scaled_eltype(A::AbstractMatrix{<:Real}, λ::Real)
    T = promote_type(eltype(A), typeof(λ), Int)
    (T <: Integer && T !== BigInt) || return T
    return big(maximum(A)) * big(λ) + 1 <= typemax(T) ? T : BigInt
end

# M = I + λA, sparse if A is sparse.
function _build_M(A::AbstractMatrix{<:Real}, λ::Real)
    T = _scaled_eltype(A, λ)
    l = convert(T, λ)
    n = size(A, 1)
    if A isa AbstractSparseMatrix
        return convert(SparseMatrixCSC{T, Int}, l .* A) + SparseMatrixCSC{T, Int}(I, n, n)
    end
    M = Matrix{T}(undef, n, n)
    M .= l .* A
    @inbounds for i in 1:n
        M[i, i] += one(T)
    end
    return M
end

_dense(M::AbstractMatrix) = M isa Matrix ? M : Matrix(M)
