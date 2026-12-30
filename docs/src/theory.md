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
keeps the entries on one scale. The minors still have absolute errors of a few units of
rounding, too much for the smallest ``p_{ij}``; those are recomputed as
``\exp(\log M_{ij} + \log D_{ij} - \log \operatorname{per}(M))`` within their strongly
connected component, each logarithm being accurate by itself.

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

``|S|`` is the number of non-idle vertices. Vertex ``i`` is idle in a share ``1/M_{ii}``
of the configurations in which it is fixed, so ``E|S| = \sum_i (1 - p_{ii}/M_{ii})``
([`occupancy`](@ref)), which is ``n - \operatorname{tr} P`` with a zero diagonal. It is
non-decreasing in λ, and [`calibrate_lambda`](@ref) bisects on this. (With self-loops,
``n - \operatorname{tr} P`` would count only the vertices on cycles of length at least 2,
which can fall as λ grows.)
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

## Susceptibility

Give each vertex its own fugacity ``λ_i``, multiplying row ``i`` of ``A``. A configuration
then has weight ``\prod_{i\text{ active}} λ_i`` times its edge weights, so
``∂ \log Z / ∂ \log λ_j = \mathrm{occ}_j``, the probability that ``j`` is active, and

```math
χ_{ij} = \frac{∂\,\mathrm{occ}_i}{∂ \log λ_j} = \frac{∂^2 \log Z}{∂ \log λ_i\, ∂ \log λ_j}
       = \operatorname{Cov}(a_i, a_j),
```

with ``a_i = 1`` when ``i`` is active, else 0. The matrix is symmetric and positive
semidefinite. Its row sums are ``d\,\mathrm{occ}_i / d\log λ`` for a common ``λ``, and its
total is the variance of the number of active vertices.

Configurations with ``j`` idle are the configurations of the network without ``j``. With
``q_i`` the probability that ``i`` is idle, and ``q_i^{(j)}`` the same in the network without
``j``,

```math
χ_{ij} = q_j \bigl(q_i^{(j)} - q_i\bigr) \quad (i ≠ j), \qquad χ_{ii} = q_i (1 - q_i).
```

`susceptibility` computes this from the exact marginals of the ``n`` networks with one vertex
deleted. ``Z`` factorises over the strongly connected components, so ``χ_{ij} = 0`` between
them.

## Cycle lengths

The configurations that contain a given cycle ``c`` are those of the network without its
vertices, so ``c`` occurs with probability ``w(c)\, Z_λ(A ∖ c) / Z_λ(A)``, where ``w(c)`` is the
product of its ``λA_{ij}``. Cycles through the same set ``S`` of vertices share the factor
``Z_λ(A ∖ S)``. With ``h(S)`` the total weight of the cycles through exactly ``S``, the expected
number of cycles of length ``ℓ`` is

```math
\sum_{|S| = ℓ} h(S) \frac{Z_λ(A ∖ S)}{Z_λ(A)},
```

and restricting the sum to the sets that contain ``i`` gives the probability that ``i`` is in a
cycle of length ``ℓ``. `cycle_lengths` finds ``h`` by extending paths one vertex at a time, and
``Z`` of every set ``S`` from its smallest vertex, which is fixed or in one cycle.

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

## Signed feedback

Let ``J`` have entries of either sign, and let ``|J|`` be the matrix of their absolute values.
The sign of a permutation is ``(-1)^{|c| - 1}`` for each of its cycles ``c``, and each vertex on
a cycle brings a factor ``-λ`` from ``I - λJ``, so a cycle contributes ``-λ^{|c|} \prod_{(i,j)
\in c} J_{ij}``. Hence

```math
\det(I - λJ) = \sum_{\text{configurations}} \prod_{c}
  \Bigl(-λ^{|c|} \prod_{(i,j) \in c} J_{ij}\Bigr),
```

the sum of ``\operatorname{per}(I + λ|J|)`` with a minus sign for each cycle of positive product.
Their ratio ``Φ_λ`` lies in ``[-1, 1]``, and is 1 for every ``λ`` exactly when no cycle is
positive.

The coefficients of ``λ^k`` are those of the characteristic polynomial ``\det(xI - J)``, with
``x = 1/λ``. If all eigenvalues of ``J`` have negative real parts, they are all positive, and so
is ``Φ_λ``. Conversely, ``Φ_λ > 0`` for every ``λ > 0`` says only that ``J`` has no positive real
eigenvalue. The ratio of the two coefficients of ``λ^k`` is, up to its sign, the weighted
feedback at level ``k`` of Dambacher et al. (2003), who computed it from the same determinant
and permanent.

`feedback_balance` computes the determinant exactly, in integer arithmetic, since it can cancel
completely.

## Entropy

The configuration distribution has probabilities
``P(σ) = \prod_i M_{iσ(i)} / Z_λ``, so

```math
-\sum_σ P(σ) \log P(σ) = \log Z_λ - \sum_σ P(σ) \sum_i \log M_{iσ(i)}
= \log Z_λ - \sum_{ij} p_{ij} \log M_{ij},
```

with terms where ``M_{ij} = 0`` absent (they have ``p_{ij} = 0``).

With self-loops a fixed point of ``σ`` stands for two states of the vertex: idle, with weight
1, or on its loop, with weight ``λA_{ii}``. A configuration tells them apart, so its
probability is the product of ``λA_{ij}`` over the edges and loops it uses, divided by
``Z_λ``, and in the sum above the term ``p_{ii} \log M_{ii}`` becomes
``p_{ii} (λA_{ii}/M_{ii}) \log(λA_{ii})`` ([`configuration_entropy`](@ref)).

## Regimes

Mann's walk estimator (Mann 2026, arXiv:2611.33485) needs ``M`` to be
**permutationally dominant**: with ``π(u)`` the column of the largest entry of row
``u``, ``μ \sum_{v ≠ π(u)} |M_{uv}| ≤ |M_{uπ(u)}|`` for all ``u``, with ``μ > 1``.
For ``M = I + λA`` with zero diagonal and ``λ \max_u \sum_v A_{uv} < 1``, ``π`` is
the identity and ``μ = 1 / (λ \max_u \sum_v A_{uv})``; using ``A^{\mathsf T}`` when that
is better, ``μ = 1/(λ\, r(A))`` with ``r(A)`` the smaller of the largest row sum and the
largest column sum. For larger λ, ``M`` can still be dominant with another ``π``, when one
edge outweighs the rest of its row at every vertex: for a directed cycle and ``λ > 1``,
``π`` is the cycle and ``μ = λ``. The walk is used when ``μ ≥ 1.25`` ([`regime`](@ref)).

Elsewhere, the Bethe approximation (Vontobel 2013) gives a certified bracket on
``\log \operatorname{per}(M)`` (Gurvits' lower bound from Schrijver's inequality; above,
the factor ``2^{n/2}`` of Anari & Rezaei, smaller for larger girth), and sequential
importance sampling gives an unbiased estimate with a standard error. The bracket and
the standard error are reported separately.

## Sampled marginals

`marginals(…; method = :sis)` runs ``R`` independent sequential-importance-sampling
runs. Run ``r`` gives an unbiased estimate ``\hat Z_r`` of ``Z_λ`` and self-normalised
marginals ``\hat P_r`` (weighted frequencies of each edge in the sampled
configurations, biased by ``O(1/N)`` for ``N`` trajectories). The package reports
``\hat P = \frac1R \sum_r \hat P_r`` with the standard error
``\operatorname{sd}_r(\hat P_r)/\sqrt R`` per entry, and
``\log \hat Z = \log \frac1R \sum_r \hat Z_r`` (still unbiased for ``Z_λ``), with
standard error ``\operatorname{sd}_r(\hat Z_r) / (\sqrt R\, \hat Z)`` by the delta
method. Each run has its own random stream, seeded from `seed` and the run's index.

## Matchings

For a symmetric weight matrix ``W`` with zero diagonal, the monomer–dimer partition
function (Heilmann & Lieb 1972) is

```math
Z^{\text{mat}}_λ(W) = \sum_{\text{matchings } M} λ^{|M|} \prod_{e ∈ M} w_e
= \operatorname{lhaf}(I + λW),
```

the loop hafnian: a perfect matching of the complete graph with loops on ``V`` pairs
each vertex either with a neighbour (weight ``λw_e``) or with itself (weight 1,
unmatched). It factorises over connected components. Removing the edge ``\{u, v\}``'s
endpoints keeps exactly the matchings that do not cover ``u`` or ``v``, so the edge
marginal is ``p_{uv} = λ w_{uv} Z^{\text{mat}}_λ(W - u - v) / Z^{\text{mat}}_λ(W)``.

**Versus cycle covers.** For a symmetric ``A``, ``\operatorname{per}(I + λA)`` counts
directed cycle covers: an undirected edge appears as the 2-cycle ``i → j → i`` of weight
``λ^2 w_{ij}^2``, and each cycle of length ``k ≥ 3`` of the graph appears twice (both
orientations) with weight ``λ^k \prod w``. For a forest only 2-cycles exist, so
``\operatorname{per}(I + λW) = Z^{\text{mat}}_{λ^2}(W^{∘2})``.

**Glauber dynamics.** Choose an edge ``e = \{u, v\}`` uniformly; remove it if present;
then, if ``u`` and ``v`` are both unmatched, insert it with probability
``x_e/(1 + x_e)``, ``x_e = λ w_e``. This is a heat-bath update of the indicator of ``e``
given the rest, so the chain is reversible with respect to
``π(M) ∝ \prod_{e ∈ M} x_e``. Miao & Yin (2026, arXiv:2609.21936) prove that for an
unweighted graph at fixed activity it mixes in ``O_λ(m(\log^2 n + \log(1/ε)))`` steps;
no such bound is proved here for weighted graphs.

**Annealing.** Write ``Z(t)`` for the partition function at activities ``t λ w_e``,
``0 = t_0 < t_1 < ⋯ < t_K = 1``. Since ``Z(t)`` is a polynomial in ``t`` with
``Z(0) = 1``,

```math
\frac{Z(t_{k-1})}{Z(t_k)} = E_{t_k}\!\left[(t_{k-1}/t_k)^{|M|}\right],
\qquad
\log Z(1) = -\sum_{k=1}^{K} \log E_{t_k}\!\left[(t_{k-1}/t_k)^{|M|}\right],
```

where the first stage is ``E_{t_1}[0^{|M|}] = P_{t_1}(M = ∅)``. The code takes
``t_1 λ \sum_e w_e ≤ 1`` (so ``P_{t_1}(∅) ≥ e^{-1}``, as ``Z(t_1) ≤ e^{t_1 λ \sum w}``)
and then ratios ``t_{k-1}/t_k = \max(1 - 1/⌊n/2⌋, 1/2)``, so each expectation is at
least 1/4, and about ``e^{-1}`` or more for large ``n``, because ``|M| ≤ n/2``. Each stage's expectation is estimated by
independent chains (carried over from the previous stage), its standard error from the
spread between chains, and the stages' relative errors are added in quadrature.

## Multilayer coupling

Let ``𝒜`` be the supra-adjacency of layers ``A_1, …, A_k`` with cross-layer edges (and,
with `identity_policy = :allow`, identity links as edges both ways). The
configurations of ``𝒜`` that use no cross-layer edge cover each layer separately, so
they are exactly the tuples of one configuration per layer, of total weight
``\prod_l Z_λ(A_l)``. Hence

```math
e^{-Φ_λ} = \frac{\prod_l Z_λ(A_l)}{Z_λ(𝒜)} = \Pr{}_λ(\text{no cross-layer edge is used}),
\qquad Φ_λ = \log Z_λ(𝒜) - \sum_l \log Z_λ(A_l) ≥ 0 .
```

``Φ_λ = 0`` exactly when no configuration uses a cross-layer edge, i.e. when no
cross-layer edge of positive weight lies on a directed cycle, i.e. when every
cross-layer edge joins two different strongly connected components of ``𝒜``. In
particular all cross-layer edges going one way (from lower to higher layers, say)
gives ``Φ_λ = 0``. `coupling` checks this from the strongly connected components
before computing anything.

**Derivative.** ``Z_λ(𝒜)`` is affine in each off-diagonal entry, with
``𝒜_e \, ∂Z_λ(𝒜)/∂𝒜_e`` the weight of the configurations using ``e``; the layers' partition
functions do not involve a cross-layer edge ``e``. So
``∂Φ_λ / ∂ \log 𝒜_e = 𝒜_e ∂ \log Z_λ(𝒜) / ∂𝒜_e = p_e``, its marginal in ``𝒜``.

**Uncertainty.** If each part carries a certified bracket
``[\ell_0, u_0]`` (whole) and ``[\ell_l, u_l]`` (layers), then
``Φ_λ ∈ [\max(0, \ell_0 - \sum_l u_l),\ \max(0, u_0 - \sum_l \ell_l)]``. Each part is
sampled from its own seeded stream, so their estimates are independent and the
standard error of ``\hat Φ`` is the root sum of squares of theirs.

## Temporal snapshots

A snapshot aggregates the events in a window into one adjacency matrix. A cycle cover
of the snapshot treats its edges as coexisting. That is right for **standing**
relations (an obligation, a compatibility, an ongoing tie that persists through the
window), and wrong for **sequential** ones: the edges ``a → b`` at time 2 and
``b → a`` at time 1 form a 2-cycle in the aggregate, but no chain of transmission
returns to ``a``. Such processes need time-respecting paths (each edge after the
previous one), for instance arborescences of the temporal event graph, which this
package does not provide; `semantics = :sequential` is therefore refused rather than
approximated.

As the window grows over nested windows, edges are only added (with `aggregate = :sum`,
`:max` or `:count`, weights only grow), and ``Z_λ`` is a polynomial with non-negative
coefficients in the entries of ``A``, so ``\log Z_λ`` is non-decreasing in the window.

## Reciprocity-preserving null

Boguñá & Serrano (2024) treat the two directed links of each pair ``\{i, j\}`` as
fermionic states with energies ``ε_{ij}, ε_{ji}`` and an interaction ``Δε`` when both are
occupied. With ``ε_{ij} = ε_{\text{out},i} + ε_{\text{in},j}`` and a constant ``Δε`` (their
interacting directed configuration model), pairs are independent and, writing
``x_i, y_i`` for the fugacities and ``K = e^{-βΔε}``, ``a = x_i y_j``, ``b = x_j y_i``,
the pair's four states (empty, ``i → j``, ``j → i``, both) have probabilities
proportional to ``1, a, b, Kab``. This is the maximum-entropy distribution over
directed simple graphs with given expected out-degrees, in-degrees and number of
reciprocated pairs, the sufficient statistics of ``(\log x, \log y, \log K)``.

**Fit.** With ``θ = (\log x, \log y, \log K)`` and targets ``c`` (the observed counts),
the fit minimises the convex function ``F(θ) = \sum_{i<j} \log D_{ij}(θ) - θ · c``,
``D_{ij} = 1 + a + b + Kab``: its gradient is the expected counts minus ``c``, its
Hessian their covariance. `reciprocal_null` takes damped Newton steps with a
backtracking line search. ``(\log x, \log y) → (\log x + s, \log y - s)`` leaves every
probability unchanged, so the Hessian is singular in that direction; a tiny ridge makes
the step unique without affecting the fit. A target of 0 fixes its parameter at 0
(``\log = -∞``). When every edge is reciprocated, the optimum is at ``K = ∞``: one-way
links have probability 0 and the model is the undirected configuration model
``p(i ↔ j) = z_i z_j / (1 + z_i z_j)`` fitted to the degrees. A degree of ``n - 1``
would need an infinite fugacity and is refused.

**Why reciprocity.** ``\log Z_λ = c_2 λ^2 + O(λ^3)`` with ``c_2`` the reciprocated
weight, so a null that does not keep reciprocity would mostly test reciprocity.

## Exchange pools

In an exchange pool (Roth, Sönmez & Ünver 2004), vertex ``i`` is an incompatible
patient–donor pair and
``A_{ij} > 0`` when the donor of ``i`` can give to the patient of ``j``. A configuration
of the cycle-cover ensemble is then a set of disjoint exchange cycles, and ``p_{ii}`` is
the probability that pair ``i`` is in none.

**Zero temperature.** For 0/1 ``A``, every configuration on ``S`` has weight
``λ^{|S|}``, so ``Z_λ = \sum_k N_k λ^k`` with ``N_k`` the number of configurations
covering ``k`` pairs. As ``λ → ∞`` the distribution concentrates on the configurations
with the largest ``k``, uniformly: ``p_{ii}`` tends to the share of maximum-cardinality
clearings (without a cap: every permutation supported on ``I + A`` moving the most
points) that leave ``i`` unmatched, with error ``O(1/λ)``. The same holds under a cap
for the capped ensemble and capped clearings. Uncapped maximum clearing is a
maximum-weight assignment on the support of ``I + A`` (Benedek et al. 2023).

**Capped ensemble.** With cycles of at most ``L`` pairs,
``Z^{(L)}_λ = \sum_{𝒫} \prod_{c ∈ 𝒫} λ^{|c|} \prod_{e ∈ c} A_e`` over packings ``𝒫`` of
disjoint cycles. For a set ``S`` of pairs with smallest element ``v``, every packing of
``S`` either leaves ``v`` unmatched or contains exactly one cycle ``c ∋ v``, whose
smallest pair is ``v``:

```math
Z^{(L)}(S) = Z^{(L)}(S ∖ v) + \sum_{c:\ \min c = v,\ c ⊆ S} w_c\, Z^{(L)}(S ∖ c),
```

computed on the log scale with memoisation over the subsets reached. The packings of
``V`` leaving ``i`` unmatched are the packings of ``V ∖ i``, so
``p_{ii} = Z^{(L)}(V ∖ i) / Z^{(L)}(V)``. For ``L ≥ n`` this is ``Z_λ``; for ``L = 2``
the cycles are the reciprocated pairs, a 2-cycle ``\{i, j\}`` weighing ``λ^2 A_{ij}A_{ji}``,
so ``Z^{(2)}_λ`` is the matching partition function with activity ``λ^2`` and edge
weights ``A_{ij}A_{ji}``.

**Relaxation gap.** Every capped packing is a cycle cover, so
``\log Z_λ - \log Z^{(L)}_λ = -\log \Pr_λ(\text{no cycle longer than } L) ≥ 0``.

## References

* R. Merris, K. R. Rebman, W. Watkins (1981). Permanental polynomials of graphs.
  *Linear Algebra Appl.* 38, 273–288.
* R. L. Mann (2026). Fast algorithms for permanents of permutationally-dominant
  matrices. arXiv:2611.33485.
* M. Chertkov, A. B. Yedidia (2013). Approximating the permanent with fractional belief
  propagation. *J. Machine Learning Research* 14, 2029–2066.
  <https://www.jmlr.org/papers/v14/chertkov13a.html>
* P. O. Vontobel (2013). The Bethe permanent of a nonnegative matrix. *IEEE Trans.
  Inf. Theory* 59(3), 1866–1901.
* T. Miao, Y. Yin (2026). Sampling matchings in near-linear time. arXiv:2609.21936.
* O. J. Heilmann, E. H. Lieb (1972). Theory of monomer-dimer systems. *Commun. Math.
  Phys.* 25, 190–232.
* N. Anari, A. Rezaei (2025). A tight analysis of Bethe approximation for permanent.
  *SIAM J. Comput.* 54(4), FOCS19-81–101.
* M. Boguñá, M. Á. Serrano (2024). Statistical mechanics of directed networks.
  arXiv:2412.15923.
* M. Benedek, P. Biró, G. Csáji, M. Johnson, D. Paulusma, X. Ye (2023). Computing balanced
  solutions for large international kidney exchange schemes when cycle length is unbounded.
  arXiv:2312.16653.
* A. E. Roth, T. Sönmez, M. U. Ünver (2004). Kidney exchange. *Q. J. Econ.* 119(2),
  457–488.
* J. M. Dambacher, H. W. Li, P. A. Rossignol (2002). Relevance of community structure in
  assessing indeterminacy of ecological predictions. *Ecology* 83(5), 1372–1385.
* J. M. Dambacher, H.-K. Luh, H. W. Li, P. A. Rossignol (2003). Qualitative stability and
  ambiguity in model ecosystems. *Am. Nat.* 161(6), 876–888.
* P. Borrmann, G. Franke (1993). Recursion formulas for quantum statistical partition
  functions. *J. Chem. Phys.* 98, 2484–2485.
* O. Penrose, L. Onsager (1956). Bose–Einstein condensation and liquid helium. *Phys.
  Rev.* 104, 576–584.
