# Multilayer coupling

Some networks come in layers: two markets, two kinds of contact, two time periods. This
tutorial measures how far the layers depend on each other through cycles that cross
between them.

## Two layers

Layer 1 is a 3-cycle; layer 2 has one reciprocated pair and an isolated vertex. Edges
between layers go in a dictionary keyed by `(from, to)`:

```jldoctest layers
julia> using PermanentalNetworks

julia> layer1 = [0 1 0; 0 0 1; 1 0 0];      # 1→2→3→1

julia> layer2 = [0 1 0; 1 0 0; 0 0 0];      # 1↔2, vertex 3 isolated

julia> down = [0 0 0; 0 0 1; 0 0 0];        # vertex 2 of layer 1 → vertex 3 of layer 2

julia> up = [0 0 0; 0 0 0; 1 0 0];          # vertex 3 of layer 2 → vertex 1 of layer 1

julia> L = LayeredNetwork([layer1, layer2], Dict((1, 2) => down, (2, 1) => up));
```

[`supra_adjacency`](@ref) gives the matrix of the whole network, with the vertices
numbered layer by layer; [`supra_index`](@ref) converts:

```jldoctest layers
julia> supra_index(L, 2, 3)
6
```

## Coupling

[`coupling`](@ref) compares the whole network with its layers taken separately:

```math
Φ_λ = \log Z_λ(\text{whole}) - \sum_l \log Z_λ(\text{layer } l).
```

```jldoctest layers
julia> c = coupling(L; λ = 1);

julia> c.Phi ≈ log(6/4), c.exact
(true, true)
```

By hand: each layer has two configurations, its cycle or nothing, so apart they have
``2 × 2 = 4``. Together they gain the crossing cycle ``1 → 2 → 6 → 1``, which can't be
used with the 3-cycle but can with either state of layer 2. That adds two, making six.

``e^{-Φ_λ}`` is the probability that no cycle crosses between layers, here ``4/6``. The
marginals of the cross-layer edges show where the crossing happens:

```jldoctest layers
julia> c.cross_marginals[(1, 2)][2, 3] ≈ 1/3
true
```

## When coupling is exactly zero

Edges between layers are not enough. Without a way back there is no crossing cycle, and
the coupling is zero however heavy the edges are:

```jldoctest layers
julia> one_way = LayeredNetwork([layer1, layer2], Dict((1, 2) => 100 * down));

julia> c0 = coupling(one_way; λ = 1);

julia> c0.Phi, c0.method
(0.0, :structural)
```

`:structural` means this was read off the strongly connected components, with nothing
estimated. So ``Φ_λ`` measures feedback between layers, not the number of links.

## The same actor in two layers

If vertices in different layers are the same person or firm, record it with
`identity_links`. You must also say whether a cycle may pass from one copy to the other,
because the answer changes the result:

```jldoctest layers
julia> same = [(1, 1) => (2, 1), (1, 2) => (2, 2)];

julia> forbid = LayeredNetwork([layer1, layer2]; identity_links = same,
                               identity_policy = :forbid);

julia> coupling(forbid; λ = 1).Phi
0.0

julia> allow = LayeredNetwork([layer1, layer2]; identity_links = same,
                              identity_policy = :allow, identity_weight = 0.5);

julia> round(coupling(allow; λ = 1).Phi; digits = 3)
0.236
```

With `:allow`, `identity_weight` is a modelling choice like ``λ``: report it, and check
how much the conclusion depends on it.

## Dependence on λ

``Φ_λ`` depends on ``λ``, so report it over a range:

```jldoctest layers
julia> [round(coupling(L; λ).Phi; digits = 3) for λ in (0.1, 0.5, 1, 2, 10)]
5-element Vector{Float64}:
 0.001
 0.105
 0.405
 0.636
 0.693
```

Here it levels off at ``\log 2``: for large ``λ`` the 3-cycle and the crossing cycle,
which cover the same number of vertices, are equally likely.

## Larger networks

Beyond exact computation, `coupling` estimates the whole network and each layer with
separate seeds, then combines them. `loglower` and `logupper` are a certified bracket and
`stderr` a sampling error, as in [Regimes and uncertainty](regimes.md). ``Φ_λ`` is a
difference of estimates, so its relative error can be large when the coupling is weak.

## Interpretation

``Φ_λ`` describes dependence within the cycle-cover ensemble. It is not a causal effect
of one layer on another. To judge whether a value is large, compare it with a null model.
[`reciprocal_null`](@ref) keeps each vertex's expected degrees and the number of
reciprocated pairs in a single layer, and [`null_comparison`](@ref) compares a statistic
with it.
