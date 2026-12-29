# How the activity is shared among cycle lengths, by dynamic programming over vertex sets.

"""
    cycle_lengths(A; λ, maxwork = 1e10, selfloops = false) -> NamedTuple

Which cycle lengths carry the activity of the network. Returns `(; λ, logZ, expected,
membership)`:

* `expected[ℓ]`: the expected number of cycles of length `ℓ` in a random configuration;
* `membership[i, ℓ]`: the probability that vertex `i` is in a cycle of length `ℓ`. Row `i`
  sums to the probability that `i` is active; column `ℓ` to `ℓ * expected[ℓ]`.

Length 1 is a self-loop (`selfloops = true`), and `sum(ℓ * expected[ℓ])` over the lengths is
the [`occupancy`](@ref).

Always exact, up to rounding: each cycle has probability ``w(c)\\, Z_λ(A ∖ c) / Z_λ(A)``,
with ``w(c)`` the product of its ``λA_{ij}``, and the sums over cycles and over the rest of
the network are taken over sets of vertices, not over single cycles. Only non-negative
numbers are added, so nothing cancels. A strongly connected component of ``n`` vertices
takes about ``3^n`` operations and ``8n2^n`` bytes, whatever its density; more than `maxwork`
operations in all throws an `ArgumentError` (the default allows 20 vertices).

To forbid long cycles instead of counting them, see [`capped_ensemble`](@ref).

```jldoctest
julia> A = [0 1 0; 0 0 1; 1 1 0];   # 3-cycle 1→2→3→1 and 2↔3

julia> r = cycle_lengths(A; λ = 1);

julia> r.expected ≈ [0, 1/3, 1/3], r.membership ≈ [0 0 1; 0 1 1; 0 1 1] / 3
(true, true)
```
"""
function cycle_lengths(A::AbstractMatrix; λ::Real, maxwork::Real = 1e10,
                       selfloops::Bool = false)
    validate_adjacency(A; selfloops)
    _check_lambda(λ)
    M = _dense(_build_M(A, λ))
    comp = _scc(M)
    blocks = [findall(==(c), comp) for c in unique(comp)]
    work = sum(v -> 3.0^length(v), blocks)
    work <= maxwork || throw(ArgumentError(
        "the exact cycle lengths need about $(round(work; sigdigits = 2)) operations " *
        "(largest strongly connected component: $(maximum(length, blocks)) vertices), more " *
        "than maxwork = $maxwork"))
    n = size(M, 1)
    membership = zeros(n, n)
    logZ = 0.0
    for v in blocks
        B = M[v, v]
        F = Matrix{Float64}(B)
        # Every sum below is at most the product of the row sums of B, and Z is at least 1.
        l, m = sum(log, sum(F; dims = 2)) < 700 ? _block_cycle_lengths(F) :
               _block_cycle_lengths(Matrix{BigFloat}(B))
        logZ += l
        membership[v, 1:length(v)] = m
    end
    expected = [sum(view(membership, :, l)) / l for l in 1:n]
    return (; λ, logZ, expected, membership)
end

# log per(B) and, for each vertex and length, the probability that the vertex is in a cycle
# of that length. Sets of vertices are bit masks; index S + 1 holds the set S.
function _block_cycle_lengths(B::Matrix{T}) where {T <: AbstractFloat}
    n = size(B, 1)
    N = 1 << n
    # path[v, S]: weight of the paths through exactly S, from its smallest vertex to v.
    # cyc[S]: weight of the cycles through exactly S, for |S| ≥ 2.
    path, cyc = zeros(T, n, N), zeros(T, N)
    @inbounds for S in 1:(N - 1)
        s = trailing_zeros(S) + 1
        S == 1 << (s - 1) && (path[s, S + 1] = one(T))
        for v in s:n
            f = path[v, S + 1]
            iszero(f) && continue
            v == s || (cyc[S + 1] += f * B[v, s])
            for w in (s + 1):n
                b = 1 << (w - 1)
                S & b == 0 && !iszero(B[v, w]) && (path[w, (S | b) + 1] += f * B[v, w])
            end
        end
    end
    # Z[S] = per(B[S, S]): the smallest vertex of S is fixed (idle or on its loop), or in a
    # cycle through it and a non-empty subset C of the others.
    Z = zeros(T, N)
    Z[1] = one(T)
    @inbounds for S in 1:(N - 1)
        low = S & -S
        rest = S & ~low
        z = B[trailing_zeros(S) + 1, trailing_zeros(S) + 1] * Z[rest + 1]
        C = rest
        while C != 0
            z += cyc[(C | low) + 1] * Z[(rest & ~C) + 1]
            C = (C - 1) & rest
        end
        Z[S + 1] = z
    end
    m = zeros(T, n, n)
    for i in 1:n
        m[i, 1] = (B[i, i] - 1) * Z[((N - 1) & ~(1 << (i - 1))) + 1] / Z[N]
    end
    @inbounds for S in 1:(N - 1)
        iszero(cyc[S + 1]) && continue
        p = cyc[S + 1] * (Z[((N - 1) & ~S) + 1] / Z[N])
        for i in 1:n
            S & (1 << (i - 1)) == 0 || (m[i, count_ones(S)] += p)
        end
    end
    return Float64(log(Z[N])), Matrix{Float64}(m)
end
