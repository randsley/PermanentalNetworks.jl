# PermanentalNetworks.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://randsley.github.io/PermanentalNetworks.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://randsley.github.io/PermanentalNetworks.jl/dev/)
[![Build Status](https://github.com/randsley/PermanentalNetworks.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/randsley/PermanentalNetworks.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

**Status:** early release (0.x); the API may change between minor versions.

PermanentalNetworks.jl computes and interprets the cycle-cover partition function of
weighted directed networks. For a non-negative adjacency matrix `A` and `λ ≥ 0` it
works with `Zλ(A) = per(I + λA)`, a sum over sets of vertex-disjoint directed cycles,
on the log scale. From it come the edge marginals and the observables derived from
them: occupancy, vertex and edge deletion scores, entropy, and coupling between the
layers of a multilayer network. Every result records how it was computed (exact,
dominant or general regime), with certified brackets and stochastic errors kept
separate. The main application is exchange networks (kidney exchange, barter and
credit rings). All numerical kernels come from
[MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl).

## Installation

The package is in Julia's General registry and needs Julia 1.10 or later:

```julia
julia> using Pkg; Pkg.add("PermanentalNetworks")
```

## Example

```julia
julia> using PermanentalNetworks

julia> A = [0 1 0; 1 0 1; 0 1 0];     # a path: Zλ = 1 + 2λ²

julia> m = marginals(A; λ = 1);

julia> exp(m.logZ) ≈ 3, occupancy(m) ≈ 4/3
(true, true)
```

The [documentation](https://randsley.github.io/PermanentalNetworks.jl/dev/) has tutorials, the
theory behind every function, and four experiments whose protocols were fixed in advance.

## Dependency on MatrixPermanents.jl

The kernels this package needs (`logpermanent`, `permanent_minors`, `sinkhorn`,
`permanent_bounds`, `bethe_permanent`, the walk estimator and `:auto` estimates) are in
MatrixPermanents.jl 0.2.3, which is in the General registry. To work against a
local checkout instead:

```julia
julia> using Pkg; Pkg.develop(path = "../MatrixPermanents.jl")
```
