# PermanentalNetworks.jl

*Pre-release: API will change.*

PermanentalNetworks.jl computes and interprets the cycle-cover partition function of
weighted directed networks. For a non-negative ``n × n`` adjacency matrix ``A`` and
``λ ≥ 0``, it works with ``M = I + λA`` and

```math
Z_λ(A) = \operatorname{per}(M) = \sum_{S ⊆ V} λ^{|S|} \operatorname{per}(A[S]),
```

a sum over configurations of vertex-disjoint directed cycles, with the vertices
outside the cycles idle. All numerical kernels come from
[MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl).
