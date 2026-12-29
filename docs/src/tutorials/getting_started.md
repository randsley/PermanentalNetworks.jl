# Getting started

This tutorial takes one small network from its adjacency matrix to the quantities the
package computes. It is small enough to check every number by hand.

## A network and its configurations

`A[i, j]` is the weight of the edge ``i → j``. Take five firms, where an edge means
"owes money to":

```jldoctest start
julia> using PermanentalNetworks

julia> A = [0 1 0 0 0
            0 0 1 0 0
            1 0 0 1 0
            0 0 1 0 1
            0 0 0 0 0];      # 1→2→3→1, 3↔4, 4→5
```

There are two directed cycles: ``1 → 2 → 3 → 1`` and ``3 ↔ 4``. They share firm 3, so
at most one can be used at a time. A **configuration** is a set of cycles with no vertex
in common; vertices outside the cycles are **idle**. This network has three: no cycle,
the 3-cycle, or the 2-cycle.

The partition function ``Z_λ(A) = \operatorname{per}(I + λA)`` adds up the
configurations, each weighted by ``λ`` per covered vertex and by its edge weights. Here
``Z_λ = 1 + λ^2 + λ^3``, and [`partition_polynomial`](@ref) returns those coefficients
exactly:

```jldoctest start
julia> Int.(partition_polynomial(A))
6-element Vector{Int64}:
 1
 0
 1
 1
 0
 0
```

[`logpartition`](@ref) returns ``\log Z_λ``, never ``Z_λ``, which overflows on larger
networks:

```jldoctest start
julia> r = logpartition(A; λ = 1);

julia> r.logZ ≈ log(3), r.method
(true, :exact)
```

## Which edges and vertices are used

[`marginals`](@ref) returns the matrix `P`. Off the diagonal, `P[i, j]` is the
probability that a configuration uses the edge ``i → j``; on it, `P[i, i]` is the
probability that `i` is idle. Every row and column sums to 1.

```jldoctest start
julia> m = marginals(A; λ = 1);

julia> round.(m.P; digits = 3)
5×5 Matrix{Float64}:
 0.667  0.333  0.0    0.0    0.0
 0.0    0.667  0.333  0.0    0.0
 0.333  0.0    0.333  0.333  0.0
 0.0    0.0    0.333  0.667  0.0
 0.0    0.0    0.0    0.0    1.0
```

At ``λ = 1`` the three configurations are equally likely. Firm 3 is idle in one of
them, firms 1, 2 and 4 in two. Firm 5 is always idle: it is owed money but owes
none, so it lies on no cycle.

Other observables follow from `P` without further permanents:

```jldoctest start
julia> occupancy(m) ≈ 5/3                 # expected number of covered vertices
true

julia> exp(configuration_entropy(m)) ≈ 3  # effective number of configurations
true

julia> vertex_deletion(m)[3] ≈ log(3)     # deleting firm 3 leaves only "no cycle"
true

julia> edge_deletion(m)[3, 4] ≈ log(3/2)  # deleting 3→4 loses one of three
true
```

## Choosing λ

``λ`` sets how strongly configurations that cover more vertices are favoured. Nothing in
the network fixes it, so it is always a required keyword. As it grows, the largest
configurations dominate:

```jldoctest start
julia> [round(occupancy(marginals(A; λ)); digits = 2) for λ in (0.1, 1, 10, 100)]
4-element Vector{Float64}:
 0.02
 1.67
 2.91
 2.99
```

Three common choices:

* **A grid.** [`lambda_grid`](@ref) spaces values evenly in ``\log λ``, on a range scaled
  to the network. Reporting a result over a grid shows whether it depends on ``λ``.
* **A target occupancy.** [`calibrate_lambda`](@ref) finds the ``λ`` at which a given
  share of the vertices is covered, which makes networks of different density
  comparable.
* **The small-λ limit.** [`small_lambda_terms`](@ref) returns ``c_2`` and ``c_3`` in
  ``\log Z_λ = c_2 λ^2 + c_3 λ^3 + O(λ^4)``: reciprocated weight and directed triangles.

```jldoctest start
julia> c = calibrate_lambda(A; occupancy_fraction = 0.4);

julia> isapprox(c.occupancy_fraction, 0.4; atol = 1e-3)
true

julia> small_lambda_terms(A)
(c2 = 1, c3 = 1)
```

A target the network cannot reach is refused. Here disjoint cycles cover at most three
of the five firms, so `calibrate_lambda(A; occupancy_fraction = 0.7)` throws an `ArgumentError`
that says so.

## Your own data

Entries must be finite and non-negative, and the diagonal zero unless you pass
`selfloops = true`; see [`validate_adjacency`](@ref). Sparse matrices are accepted.

```jldoctest start
julia> logpartition([1 1; 1 0]; λ = 1)
ERROR: ArgumentError: A[1, 1] = 1 is a self-loop: the diagonal of A must be zero unless selfloops = true
[...]
```

With Graphs.jl loaded, a graph can be passed directly with an explicit weight function,
for example `logpartition(g; weight = (u, v) -> 1, λ = 1)`; see the [API](../api.md)
page.

For an **undirected** network, first decide what a configuration should be. A symmetric
matrix is read as edges in both directions, so longer cycles count too. For pairings
only, use [`matching_partition`](@ref).

Next: [Regimes and uncertainty](regimes.md), for networks too large to compute exactly.
