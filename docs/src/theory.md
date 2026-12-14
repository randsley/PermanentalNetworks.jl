# Theory

Every identity the code relies on, with a proof sketch or a reference. Throughout,
``A`` is a non-negative ``n × n`` matrix, ``A_{ij}`` the weight of the edge ``i → j``,
``λ ≥ 0``, and ``M = I + λA``. Unless stated otherwise the diagonal of ``A`` is zero.

## Cycle covers

A permutation ``σ`` of ``V = \{1, …, n\}`` splits into disjoint cycles. Its weight in
``\operatorname{per}(M) = \sum_σ \prod_i M_{iσ(i)}`` is the product of ``M_{ii} = 1``
over its fixed points and ``λ A_{iσ(i)}`` elsewhere. Grouping permutations by their
set ``S`` of non-fixed points,

```math
Z_λ(A) = \operatorname{per}(I + λA) = \sum_{S ⊆ V} λ^{|S|} \operatorname{per}(A[S]),
```

where ``\operatorname{per}(A[S])`` (with zero diagonal) sums over the permutations of
``S`` without fixed points, i.e. over the covers of ``S`` by vertex-disjoint directed
cycles of length at least 2. A **configuration** is such a cover; the vertices outside
``S`` are **idle**. Each configuration ``σ`` has probability
``\prod_i M_{iσ(i)} / Z_λ``.

With self-loops (`selfloops = true`), ``M_{ii} = 1 + λA_{ii}`` and a loop is a cycle
of length 1; the same expansion holds with the diagonal kept in ``A[S]``.

Since ``M ≥ 0`` has positive diagonal, ``Z_λ ≥ 1``, with equality for every λ exactly
when ``A`` has no directed cycle: then every ``\operatorname{per}(A[S])`` with
``S ≠ ∅`` is zero.

**Scaling.** ``Z_λ(cA) = Z_{cλ}(A)`` for ``c > 0``, as ``I + λ(cA) = I + (cλ)A``.

**Blocks.** If the vertices can be ordered so that ``A`` is block upper triangular
(no edge from a later block to an earlier one), every cycle lies inside one block and
``Z_λ(A) = \prod_k Z_λ(A_{kk})``. In particular ``\log Z_λ`` is the sum over the
strongly connected components. MatrixPermanents.jl finds this structure itself (the
fine Dulmage–Mendelsohn decomposition of ``M``), so the cost of an exact computation is
that of the largest strongly connected component.

## Marginals

Let ``D_{ij} = \operatorname{per}(M \text{ without row } i \text{ and column } j)``
and

```math
p_{ij} = M_{ij} D_{ij} / \operatorname{per}(M).
```

``M_{ij} D_{ij}`` is the total weight of the permutations with ``σ(i) = j``, so
``p_{ij}`` is the probability that a configuration uses the edge ``i → j`` (for
``i ≠ j``), and ``p_{ii}`` the probability that ``i`` is idle. Each ``σ`` has exactly
one ``j`` with ``σ(i) = j`` and one ``i`` with ``σ(i) = j``, so ``P`` is **doubly
stochastic** (equivalently, the Laplace expansion of ``\operatorname{per}(M)`` along
row ``i`` or column ``j``).

**Invariance under scaling.** Multiplying row ``i`` of ``M`` by ``r > 0`` multiplies
``\operatorname{per}(M)`` by ``r``, and ``M_{kj}D_{kj}`` by ``r`` for every ``k, j``
(for ``k = i`` through ``M_{ij}``, for ``k ≠ i`` through ``D_{kj}``); likewise for
columns. So ``P`` is unchanged by any positive row and column scaling. The code
balances ``M`` by Sinkhorn scaling before computing the minors in floating point, which
keeps the entries on one scale.

## Deletion scores

**Vertex.** Deleting vertex ``i`` (its row and column) keeps exactly the
configurations in which ``i`` is idle, each with the same weight divided by
``M_{ii}``:

```math
Z_λ(A \setminus i) = Z_λ(A)\, p_{ii} / M_{ii},
\qquad R_i = -\log(p_{ii} / M_{ii}).
```

**Edge.** ``\operatorname{per}(M)`` is affine in each entry. Setting ``A_{ij} = 0``
(``i ≠ j``) removes exactly the permutations with ``σ(i) = j``:

```math
Z_λ(A \text{ without } i → j) = Z_λ(A)\,(1 - p_{ij}).
```

Both scores are exact given exact marginals; with approximate marginals they inherit
the error.

## Occupancy and λ

Write ``Z_λ = \sum_S λ^{|S|} w_S``. Then

```math
\frac{d \log Z_λ}{d \log λ} = \frac{\sum_S |S| λ^{|S|} w_S}{Z_λ} = E|S|,
\qquad
\frac{d^2 \log Z_λ}{d (\log λ)^2} = \operatorname{Var}|S| ≥ 0.
```

With a zero diagonal, ``|S|`` is the number of non-idle vertices, so
``E|S| = n - \operatorname{tr} P`` ([`occupancy`](@ref)), and it is non-decreasing in
λ. [`calibrate_lambda`](@ref) bisects on this. (With self-loops, ``n - \operatorname{tr} P``
counts the vertices on cycles of length at least 2, while ``E|S|`` also counts loops.)
As ``λ → ∞`` the occupancy tends to the largest number of vertices that disjoint cycles
can cover; as ``λ → 0`` it tends to 0.

**Small λ.** With a zero diagonal, ``\operatorname{per}(A[S]) = 0`` for ``|S| = 1``, so

```math
Z_λ = 1 + c_2 λ^2 + c_3 λ^3 + O(λ^4), \qquad \log Z_λ = c_2 λ^2 + c_3 λ^3 + O(λ^4),
```

with ``c_2 = \sum_{i<j} A_{ij}A_{ji}`` (the 2-cycles) and ``c_3`` the total weight of
the directed 3-cycles, each counted once: ``c_3 = \operatorname{tr}(A^3)/3``, since
with a zero diagonal every closed walk of length 3 is a 3-cycle, counted once per
starting vertex.

## Permanental polynomial

The coefficients ``c_k = \sum_{|S| = k} \operatorname{per}(A[S])`` of
``Z_λ = \sum_k c_k λ^k`` are those of the permanental polynomial (Merris, Rebman &
Watkins 1981):

```math
\operatorname{per}(xI + A) = \sum_k c_k x^{n-k}, \qquad
\operatorname{per}(xI - A) = \sum_k (-1)^k c_k x^{n-k},
```

by the same expansion over fixed points, and so
``Z_λ = (-λ)^n \operatorname{per}(-λ^{-1} I - A)``, since
``\operatorname{per}(cB) = c^n \operatorname{per}(B)``.

## Entropy

The configuration distribution has probabilities
``P(σ) = \prod_i M_{iσ(i)} / Z_λ``, so

```math
-\sum_σ P(σ) \log P(σ) = \log Z_λ - \sum_σ P(σ) \sum_i \log M_{iσ(i)}
= \log Z_λ - \sum_{ij} p_{ij} \log M_{ij},
```

with terms where ``M_{ij} = 0`` absent (they have ``p_{ij} = 0``).

## Regimes

Mann's walk estimator (Mann 2026, arXiv:2611.33485) needs ``M`` to be
**permutationally dominant**: with ``π(u)`` the column of the largest entry of row
``u``, ``μ \sum_{v ≠ π(u)} |M_{uv}| ≤ |M_{uπ(u)}|`` for all ``u``, with ``μ > 1``.
For ``M = I + λA`` with zero diagonal and ``λ \max_u \sum_v A_{uv} < 1``, ``π`` is
the identity and ``μ = 1 / (λ \max_u \sum_v A_{uv})``; using ``A^{\mathsf T}`` when that
is better, ``μ = 1/(λ\, r(A))`` with ``r(A)`` the smaller of the largest row sum and the
largest column sum. The walk is used when ``μ ≥ 1.25`` ([`regime`](@ref)).

Elsewhere, the Bethe approximation (Vontobel 2013) gives a certified bracket on
``\log \operatorname{per}(M)`` (Gurvits' lower bound from Schrijver's inequality; above,
the factor ``2^{n/2}`` of Anari & Rezaei, smaller for larger girth), and sequential
importance sampling gives an unbiased estimate with a standard error. The bracket and
the standard error are reported separately.

## References

* R. Merris, K. R. Rebman, W. Watkins (1981). Permanental polynomials of graphs.
  *Linear Algebra Appl.* 38, 273–288.
* R. L. Mann (2026). Fast algorithms for permanents of permutationally-dominant
  matrices. arXiv:2611.33485.
* P. O. Vontobel (2013). The Bethe permanent of a nonnegative matrix. *IEEE Trans.
  Inf. Theory* 59(3), 1866–1901.
* N. Anari, A. Rezaei (2025). A tight analysis of Bethe approximation for permanent.
  *SIAM J. Comput.* 54(4), FOCS19-81–101.
