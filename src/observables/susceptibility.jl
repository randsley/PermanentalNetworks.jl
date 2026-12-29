# The covariance of the vertices' activity, from the exact marginals of the network and of
# the network without each vertex in turn.

"""
    susceptibility(A; λ, maxwork = 1e10, selfloops = false) -> Matrix{Float64}

How the vertices influence each other's activity: the symmetric matrix

```math
χ_{ij} = \\frac{∂\\,\\mathrm{occ}_i}{∂ \\log λ_j} = \\operatorname{Cov}(a_i, a_j),
```

where ``a_i`` is 1 when vertex ``i`` is active (in a cycle, or on its self-loop) and 0 when
it is idle, ``\\mathrm{occ}_i`` is the probability that it is active, and ``λ_j`` is a
fugacity of vertex ``j`` alone, multiplying row ``j`` of `A`. A positive ``χ_{ij}`` means
that ``i`` and ``j`` tend to be active together, a negative one that they compete.

``χ_{ii} = \\mathrm{occ}_i (1 - \\mathrm{occ}_i)``; row ``i`` sums to
``d\\,\\mathrm{occ}_i / d \\log λ``, and the whole matrix to the variance of the number of
active vertices. Vertices in different strongly connected components are independent, and
their ``χ_{ij}`` is exactly 0.

Always exact, up to rounding. For floating-point input, the rounding error of ``χ_{ij}`` is
relative to the probabilities it is computed from, not to ``χ_{ij}`` itself: a value many
orders of magnitude below them can have no correct digits, or the wrong sign. Use integers
or rationals for `A` and `λ` if such values matter.

It takes the permanental minors of every network with one
vertex deleted, about ``n^3 2^{n-2}`` operations for a component of ``n`` vertices; more than
`maxwork` in all throws an `ArgumentError`.

For a different fugacity ``λ_i`` at each vertex, scale the rows: `susceptibility(Diagonal(l) *
A; λ = 1)`. The same holds for [`logpartition`](@ref) and [`marginals`](@ref).

```jldoctest
julia> susceptibility([0 1 0; 1 0 1; 0 1 0]; λ = 1) ≈ [2 1 -1; 1 2 1; -1 1 2] / 9
true
```

On this path, vertices 1 and 3 compete for vertex 2.
"""
function susceptibility(A::AbstractMatrix; λ::Real, maxwork::Real = 1e10,
                        selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    _check_lambda(λ)
    M = _dense(_build_M(A, λ))
    comp = _scc(M)
    blocks = [findall(==(c), comp) for c in unique(comp)]
    work = sum(v -> _susceptibility_work(length(v)), blocks)
    work <= maxwork || throw(ArgumentError(
        "the exact susceptibility needs about $(round(work; sigdigits = 2)) operations " *
        "(largest strongly connected component: $(maximum(length, blocks)) vertices), more " *
        "than maxwork = $maxwork"))
    χ = zeros(size(M))
    for v in blocks
        χ[v, v] = _block_susceptibility(M[v, v])
    end
    return χ
end

_susceptibility_work(n::Int) = n == 1 ? 1.0 : n * (n - 1)^2 * 2.0^(n - 2)

function _block_susceptibility(M::Matrix)
    n = size(M, 1)
    idle, active = _idle_active(M)
    χ = zeros(n, n)
    for j in 1:n
        χ[j, j] = idle[j] * active[j]
        n == 1 && break
        keep = setdiff(1:n, j)
        # P(i idle | j idle) is P(i idle) in the network without j, so Cov(a_i, a_j) =
        # P(j idle)·(P(i idle | j idle) - P(i idle)). Of the two equal differences, the one
        # between the smaller probabilities keeps its digits, at small λ and at large.
        idlej, activej = _idle_active(M[keep, keep])
        for (a, i) in enumerate(keep)
            d = idle[i] < 0.5 ? idlej[a] - idle[i] : active[i] - activej[a]
            χ[i, j] = idle[j] * d
        end
    end
    # Deleting i instead of j gives the same covariance, with another rounding error: that of
    # χ[i, j] is about eps times P(j idle) and the smaller of P(i idle) and P(i active).
    # Keep the better of the two, which also makes χ symmetric.
    err(i, j) = idle[j] * min(idle[i], active[i])
    for j in 1:n, i in 1:(j - 1)
        χ[i, j] = χ[j, i] = err(i, j) <= err(j, i) ? χ[i, j] : χ[j, i]
    end
    return χ
end

# The probabilities that each vertex is idle and that it is active, neither computed as one
# minus the other. A vertex on its self-loop, of weight M_ii - 1, is active.
function _idle_active(M::Matrix)
    P = _exact_marginals(M)
    n = size(M, 1)
    idle = [P[i, i] / Float64(M[i, i]) for i in 1:n]
    active = [sum(P[i, k] for k in 1:n if k != i; init = 0.0) + idle[i] * Float64(M[i, i] - 1)
              for i in 1:n]
    return idle, active
end
