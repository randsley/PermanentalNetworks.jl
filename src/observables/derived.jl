# Observables derived from a MarginalResult, with no further permanents.

"""
    occupancy(m::MarginalResult) -> Float64

The expected number of non-idle vertices, ``\\sum_i (1 - p_{ii}/M_{ii})``, which is
``n - \\operatorname{tr} P`` for a zero diagonal. It equals ``d \\log Z_λ / d \\log λ`` (see
the Theory page). With self-loops, a vertex on its loop is not idle.

```jldoctest
julia> occupancy(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ 4/3
true
```
"""
occupancy(m::MarginalResult) = _occupancy(m)
_occupancy(m::MarginalResult) =
    size(m.P, 1) - sum(m.P[i, i] / Float64(m.M[i, i]) for i in axes(m.P, 1))

"""
    vertex_deletion(m::MarginalResult) -> Vector{Float64}

For each vertex ``i``, ``R_i = \\log Z_λ(A) - \\log Z_λ(A \\setminus i) = -\\log(p_{ii} /
M_{ii})``, which is ``-\\log p_{ii}`` for a zero diagonal. Deleting ``i`` keeps exactly
the configurations in which ``i`` is idle, so this is how much of the partition function
depends on ``i`` being covered. Exact for exact marginals; with approximate marginals it
inherits their error. Sampled marginals give `Inf` for a vertex that was idle in no sampled
configuration, although its true score is finite (``p_{ii} > 0`` always).

```jldoctest
julia> vertex_deletion(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ [log(1.5), log(3), log(1.5)]
true
```
"""
function vertex_deletion(m::MarginalResult)
    return [log(Float64(m.M[i, i])) - log(m.P[i, i]) for i in axes(m.P, 1)]
end

"""
    edge_deletion(m::MarginalResult) -> Matrix{Float64}

For each edge ``i → j`` (``i ≠ j``, ``A_{ij} > 0``), ``\\log Z_λ(A) - \\log Z_λ(A
\\text{ without } i → j) = -\\log(1 - p_{ij})``; zero elsewhere (and everywhere at
``λ = 0``). ``Z_λ`` is affine in each off-diagonal entry, so removing the edge removes
exactly the configurations that use it. Exact for exact marginals, where it is always
finite, since the empty configuration uses no edge; with approximate marginals it inherits
their error, and an edge used by every sampled configuration gives `Inf`.

```jldoctest
julia> edge_deletion(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ log(1.5) * [0 1 0; 1 0 1; 0 1 0]
true
```
"""
function edge_deletion(m::MarginalResult)
    n = size(m.P, 1)
    E = zeros(n, n)
    @inbounds for j in 1:n, i in 1:n
        if i != j && !iszero(m.M[i, j])
            p = m.P[i, j]
            # Near p = 1, 1 - p loses its digits: exact rows sum to 1, so add up the rest.
            q = m.exact && p > 0.5 ? sum(m.P[i, k] for k in 1:n if k != j) : max(1 - p, 0.0)
            E[i, j] = p > 0.5 ? -log(q) : -log1p(-p)
        end
    end
    return E
end

"""
    configuration_entropy(m::MarginalResult) -> Float64

The Shannon entropy (in nats) of the distribution over configurations,
``\\log Z_λ - \\sum_{i ≠ j} p_{ij} \\log(λA_{ij})``, with absent edges contributing zero. A
configuration has probability ``\\prod λA_{ij} / Z_λ`` over the edges it uses, whose
expected negative logarithm is this. With self-loops, the sum also has the loops, each used
with probability ``p_{ii} λA_{ii}/M_{ii}``: idle and on its loop are different states.
Exact for exact marginals; with approximate marginals or `logZ` it inherits their error.

```jldoctest
julia> configuration_entropy(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ log(3)   # 3 equally likely
true
```
"""
function configuration_entropy(m::MarginalResult)
    s = 0.0
    @inbounds for j in axes(m.P, 2), i in axes(m.P, 1)
        # On the diagonal M = 1 + λA: the loop's share of p_ii.
        a = Float64(i == j ? m.M[i, i] - 1 : m.M[i, j])
        a > 0 && (s += (i == j ? m.P[i, i] * a / Float64(m.M[i, i]) : m.P[i, j]) * log(a))
    end
    return m.logZ - s
end

"""
    free_energy_density(m::MarginalResult) -> Float64

``\\log Z_λ / n``.

```jldoctest
julia> free_energy_density(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ log(3) / 3
true
```
"""
free_energy_density(m::MarginalResult) = m.logZ / size(m.P, 1)
