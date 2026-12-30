# PermanentalNetworks.jl

*Early release (0.x): the API may change between minor versions.*

PermanentalNetworks.jl computes and interprets the cycle-cover partition function of
weighted directed networks. For a non-negative ``n × n`` adjacency matrix ``A`` and
``λ ≥ 0``, it works with ``M = I + λA`` and

```math
Z_λ(A) = \operatorname{per}(M) = \sum_{S ⊆ V} λ^{|S|} \operatorname{per}(A[S]),
```

a sum over configurations of vertex-disjoint directed cycles, with the vertices
outside the cycles idle. All numerical kernels come from
[MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl).

## Example

```jldoctest
julia> using PermanentalNetworks

julia> A = [0 1 0; 1 0 1; 0 1 0];     # a path: Zλ = 1 + 2λ²

julia> m = marginals(A; λ = 1);

julia> exp(m.logZ) ≈ 3, occupancy(m) ≈ 4/3
(true, true)

julia> vertex_deletion(m) ≈ [log(1.5), log(3), log(1.5)]
true
```

## Tutorials

* [Getting started](tutorials/getting_started.md): from an adjacency matrix to
  marginals, on a network small enough to check by hand.
* [Regimes and uncertainty](tutorials/regimes.md): exact values, estimates, and how to
  read their errors.
* [Exchange pools](tutorials/exchange.md): kidney exchange, caps on cycle length, and
  optimal clearings.
* [Multilayer coupling](tutorials/multilayer.md): dependence between layers.
* [Feedback in a food web](tutorials/feedback.md): how far positive and negative feedback
  cancel in a signed network.
* [Exchange cycles in a Bose gas](tutorials/bosegas.md): cycle lengths and marginals checked
  against exact results from physics.

## Experiments

* [Does pᵢᵢ predict who stays unmatched?](experiments/exchange.md): a test on synthetic
  exchange pools, with the protocol fixed in advance.
* [Does log Zλ predict how far contagion persists?](experiments/contagion.md): a test on
  synthetic networks, with the protocol fixed in advance.
* [What does log Zλ capture about contagion?](experiments/mechanism.md): how much of that
  prediction simpler measures account for.
* [When can approximate assignment probabilities be trusted?](experiments/assignment.md): a warning
  for when the Bethe approximation is wrong, which failed its test.
* [A safer default for marginals?](experiments/averaged.md): two replacements for Bethe's marginals, tested
  on new kinds of matrices.

See [Theory](theory.md) for the identities behind each function.
