# Feedback in a food web

In ecology, *loop analysis* asks what the signs of the interactions between species say about
the stability of their community. Often the signs alone leave the answer open, because some
feedback loops stabilise and others destabilise. [`feedback_by_order`](@ref) and
[`feedback_balance`](@ref) measure how far the two cancel.

## The model

Species 1 is a resource that limits itself. Species 2 eats 1, and species 3, an omnivore, eats
both. `J[i, j]` is the direct effect of species ``j`` on the growth of species ``i``:

```jldoctest feedback
julia> using PermanentalNetworks

julia> J = [-1 -1 -1
             1  0 -1
             1  1  0];
```

The signs are those of Eq. B.1 in Appendix B of Dambacher, Li and Rossignol (2002), *Relevance
of community structure in assessing indeterminacy of ecological predictions*, Ecology 83,
1372–1385, [Ecological Archives E083-022-A2](https://esapubs.org/archive/ecol/E083/022/appendix-B.htm)
(CC BY 4.0). All strengths are set to 1 here.

## The cycles

The sign of a cycle is the product of its entries. A negative cycle is stabilising: a
disturbance comes back with the opposite sign.

| Cycle | Product | Feedback |
|:--|--:|:--|
| 1 on itself | ``-1`` | stabilising |
| 1 and 2, 1 and 3, 2 and 3 (each eaten and eater) | ``-1`` each | stabilising |
| `J[1,3] * J[3,2] * J[2,1]` | ``-1`` | stabilising |
| `J[1,2] * J[2,3] * J[3,1]` | ``+1`` | destabilising |

Three configurations of disjoint cycles cover all three species: the two 3-cycles, and 1 on
itself together with the pair 2 and 3. One of the three is destabilising, so the net feedback at
that level is ``1 + 1 - 1 = 1`` out of a total of 3:

```jldoctest feedback
julia> r = feedback_by_order(J);

julia> Int.(r.net), Int.(r.total)
([1, 3, 1], [1, 3, 3])

julia> r.ratio ≈ [1, 1, 1/3]
true
```

With one or two species, all feedback is stabilising. With all three it is ambiguous: the signs
alone don't settle it.

## Strengths matter

Suppose that species 3 rarely eats species 1. Both 3-cycles use one of the two effects between
them, so both shrink, and the feedback is less ambiguous:

```jldoctest feedback
julia> weak = [-1 -1 -1//10; 1 0 -1; 1//10 1 0];

julia> feedback_by_order(weak).ratio ≈ [1, 1, 1/1.2]
true
```

## One number for all levels

[`feedback_balance`](@ref) combines the levels, with ``λ`` as the weight of each species covered.
At small ``λ`` the short cycles dominate, at large ``λ`` the configurations that cover every
species:

```jldoctest feedback
julia> [round(feedback_balance(J; λ).ratio; digits = 3) for λ in (0.1, 1, 10, 1000)]
4-element Vector{Float64}:
 0.998
 0.75
 0.396
 0.334
```

It needs only the logarithm of the permanent, so it also works on networks too large for
`feedback_by_order`. When the permanent is estimated by sampling, `lower` and `upper` bracket
the ratio.

## Where the feedback is

The other observables apply to the absolute strengths `abs.(J)`, with `selfloops = true`. For
example, the share of each cycle length:

```jldoctest feedback
julia> c = cycle_lengths(abs.(J); λ = 1, selfloops = true);

julia> c.expected ≈ [2/8, 4/8, 2/8]
true
```

Of the 8 configurations at ``λ = 1``, 2 contain the self-limitation of species 1, 4 a pair and 2
a 3-cycle.

## What it does not say

If a community is stable, `net` is positive at every level and the balance is positive for
every ``λ``. The converse is false. Here every cycle is stabilising, and yet the system
oscillates with growing amplitude:

```jldoctest feedback
julia> using LinearAlgebra

julia> K = [-1 0 -3; 3 -1 0; 0 3 -1];

julia> feedback_by_order(K).ratio == [1, 1, 1], maximum(real, eigvals(K)) > 0
(true, true)
```

To decide stability for given strengths, use the eigenvalues. The balance describes how much of
the feedback structure works against itself.
