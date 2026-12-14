# Observables derived from a MarginalResult, with no further permanents.

"""
    occupancy(m::MarginalResult) -> Float64

The expected number of non-idle vertices, ``n - \\operatorname{tr} P``. It equals
``d \\log Z_λ / d \\log λ`` (see the Theory page).

```jldoctest
julia> occupancy(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ 4/3
true
```
"""
occupancy(m::MarginalResult) = _occupancy(m)
_occupancy(m::MarginalResult) = size(m.P, 1) - tr(m.P)

"""
    vertex_deletion(m::MarginalResult) -> Vector{Float64}

For each vertex ``i``, ``R_i = \\log Z_λ(A) - \\log Z_λ(A \\setminus i) = -\\log(p_{ii} /
M_{ii})``, which is ``-\\log p_{ii}`` for a zero diagonal. Deleting ``i`` keeps exactly
the configurations in which ``i`` is idle, so this is how much of the partition function
depends on ``i`` being covered. Exact for exact marginals; with approximate marginals it
inherits their error.

```jldoctest
julia> vertex_deletion(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ [log(1.5), log(3), log(1.5)]
true
```
"""
function vertex_deletion(m::MarginalResult)
    return [-log(m.P[i, i] / Float64(m.M[i, i])) for i in axes(m.P, 1)]
end

"""
    edge_deletion(m::MarginalResult) -> Matrix{Float64}

For each edge ``i → j`` (``i ≠ j``, ``A_{ij} > 0``), ``\\log Z_λ(A) - \\log Z_λ(A
\\text{ without } i → j) = -\\log(1 - p_{ij})``; zero elsewhere (and everywhere at
``λ = 0``). ``Z_λ`` is affine in each off-diagonal entry, so removing the edge removes
exactly the configurations that use it. `Inf` for an edge used by every configuration.
Exact for exact marginals; with approximate marginals it inherits their error.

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
            E[i, j] = -log1p(-m.P[i, j])
        end
    end
    return E
end

"""
    entropy(m::MarginalResult) -> Float64

The Shannon entropy (in nats) of the distribution over configurations,
``\\log Z_λ - \\sum_{ij} p_{ij} \\log M_{ij}``, with zero entries of ``M`` contributing
zero. A configuration ``σ`` (a permutation: cycles, with idle vertices fixed) has
probability ``\\prod_i M_{iσ(i)} / Z_λ``, whose expected negative logarithm is this.
Exact for exact marginals; with approximate marginals or `logZ` it inherits their error.

```jldoctest
julia> entropy(marginals([0 1 0; 1 0 1; 0 1 0]; λ = 1)) ≈ log(3)   # 3 equally likely
true
```
"""
function entropy(m::MarginalResult)
    s = 0.0
    @inbounds for j in axes(m.P, 2), i in axes(m.P, 1)
        a = Float64(m.M[i, j])
        a > 0 && (s += m.P[i, j] * log(a))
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
