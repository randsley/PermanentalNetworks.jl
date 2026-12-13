# PermanentalNetworks.jl — implementation plan

Place this file at `dev/plans/implementation.md` in the PermanentalNetworks.jl
repository (create the repository first: see Phase 0). In Claude Code, start in the
repository root and say, for example:

> Read `dev/plans/implementation.md` and implement Phase 1. Stop when its acceptance
> checks pass and summarise what changed.

Work one phase at a time, committing straight to `master` (no feature branches);
commit and push only when asked. The design behind this plan is
*PermanentalNetworks.jl — Revised design v0.5* (13 December 2026); where this plan
and the design differ, follow this plan and note the difference in the commit
message and `NEWS.md`.

---

## Context

PermanentalNetworks.jl computes and interprets the cycle-cover partition function of
weighted directed networks. For a non-negative n × n adjacency matrix `A` (entry
`A[i, j]` is the weight of the edge i → j, zero diagonal unless self-loops are
modelled) and `λ ≥ 0`:

- `M = I + λA` and `Zλ(A) = per(M) = Σ_{S⊆V} λ^|S| per(A[S])`.
- Each configuration is a set of vertex-disjoint directed cycles; vertices outside
  the cycles are idle.
- Edge marginals `pᵢⱼ = Mᵢⱼ · per(M without row i, column j) / per(M)`; `P` is doubly
  stochastic; `pᵢᵢ` is the probability that i is idle.

The flagship application is exchange networks (kidney exchange, barter and credit
rings). Contagion and shared beliefs are secondary hypotheses that must beat
baselines.

**Division of labour.** Every numerical kernel lives in MatrixPermanents.jl
(github.com/randsley/MatrixPermanents.jl): exact permanents, structural
decomposition, `logpermanent`, `permanent_minors`, `sinkhorn`, `permanent_bounds`,
`bethe_permanent`, the walk estimator, the `PermanentEstimate` type and `:auto` for
estimates. Those are being added in MatrixPermanents.jl phases 1–4 (see its
`dev/plans/permanental-networks.md`). This package adds graph meaning, observables,
λ handling, multilayer and temporal semantics, exchange pools and research
workflows. **Never reimplement a kernel here.** If a kernel is missing, use the
interim path given in the phase, mark it `# INTERIM: replace with MatrixPermanents.X`
and open an issue in MatrixPermanents.jl.

## Ground rules (all phases)

1. **Dependencies.** Hard: `LinearAlgebra`, `SparseArrays`, `Random`,
   `MatrixPermanents`. Weak, through package extensions: `Graphs` (adapters),
   `ExchangeClearing` (clearing baseline; our own sibling package, created alongside
   this one: see Phase 4). Nothing else without asking.
2. **Inputs.** Accept any `AbstractMatrix{<:Real}` with non-negative entries, dense
   or sparse; validate (square, non-negative, finite) with clear `ArgumentError`s.
   Treat the diagonal of `A` as self-loops only when the caller passes
   `selfloops = true`; otherwise require a zero diagonal and say so in the error.
3. **Log scale everywhere.** Never return `Zλ` itself as a primary result; return
   `log Zλ`. Values overflow `Float64` from modest n.
4. **Honest uncertainty.** Every result records the method, the regime (`:exact`,
   `:dominant` with its μ, or `:general`), any certified bracket, and any stochastic
   error, as separate fields. Never merge a certified bound and a standard error.
   Never fall back silently to a heuristic.
5. **Determinism.** Randomised results depend only on the inputs, the sample count
   and the seed, the same on any thread count (pass seeds through to
   MatrixPermanents.jl; for this package's own sampling, use one
   `Random.Xoshiro(seed)` stream per fixed block of work).
6. **Quality gates.** `Pkg.test()` passes with Aqua and JET; documentation builds
   with Documenter and its doctests pass; CI on Linux, macOS and Windows for the
   current Julia LTS and stable release.
7. **Documentation.** Every exported function has a docstring with a `jldoctest`;
   `NEWS.md` is updated with every phase; each mathematical identity used in
   code is stated in `docs/src/theory.md` with its proof sketch or reference.
8. **Interpretation.** Docstrings and documentation never describe a score as a
   causal effect, an infection probability, an individual's belief or a clinical
   priority.

---

## Phase 0 — Repository

1. Check that the name is free in the General registry and on GitHub.
   ExchangeClearing.jl is our own sibling package and does not exist yet: leave its
   weak dependency and extension out until it has a UUID (Phase 4).
2. `julia -e 'using Pkg; Pkg.generate("PermanentalNetworks")'`, `git init`, MIT
   licence, `CITATION.cff`, `README.md` with a one-paragraph scope statement and the
   status line "Pre-release: API will change".
3. `Project.toml`: dependencies and weak dependencies as in ground rule 1, with
   `[compat]` bounds; `[extensions]` entry `PermanentalNetworksGraphsExt = "Graphs"`
   (`PermanentalNetworksExchangeClearingExt = "ExchangeClearing"` follows in Phase 4). Until
   MatrixPermanents.jl phases 1–4 are released, depend on it with
   `Pkg.develop(path = "../MatrixPermanents.jl")` (or `url` + `rev`) and say so in the
   README.
4. Layout:

```
PermanentalNetworks.jl/
  Project.toml  README.md  LICENSE  CITATION.cff  NEWS.md
  .gitignore         includes CLAUDE.md (never committed), Manifest.toml, docs/build/
  src/PermanentalNetworks.jl
  src/core/          validation, types, indexing
  src/partition/     logpartition, regime, λ grids and calibration, polynomial
  src/observables/   marginals, deletions, occupancy, entropy, null normalisation
  src/multilayer/    LayeredNetwork, coupling
  src/temporal/      ContactEvents, snapshots
  src/exchange/      ExchangePool, capped enumeration, relaxation gap
  ext/PermanentalNetworksGraphsExt.jl
  ext/PermanentalNetworksExchangeClearingExt.jl
  test/runtests.jl  test/{fixtures,identities,properties,regimes,multilayer,
                          temporal,exchange,nulls}.jl
  docs/{Project.toml,make.jl,src/}
  benchmark/  experiments/  dev/plans/
  .github/workflows/CI.yml
```

5. CI workflow running tests, Aqua, JET and the documentation build.

**Acceptance.** The empty package loads, tests and docs run in CI on all three
operating systems.

## Phase 1 — Core partition function and observables (release v0.1)

Requires MatrixPermanents.jl phases 1–4. Interim paths are given for each item so
work can start now on small matrices.

### 1a. Types and validation (`src/core/`)

- `validate_adjacency(A; selfloops = false)`.
- `r(A) = min(maximum(row sums), maximum(column sums))`, used for the regime.

### 1b. `logpartition` (`src/partition/`)

`logpartition(A; λ, method = :auto, rtol = 1e-3, maxwork, allow_random = true,
seed = nothing, selfloops = false) -> PartitionResult`

- Builds `M = I + λA` (sparse if `A` is sparse) and calls MatrixPermanents.jl:
  `logpermanent` for `:exact`, `permanent_estimate(M; method = …)` otherwise, with
  `method = :auto` passed through (exact within `maxwork`; `:walk` when
  `μ = 1/(λ·r(A)) ≥ 1.25`; `:bethe` with its bracket otherwise).
- `PartitionResult` holds: `λ`, `logZ`, `method`, `regime`, `mu`, `loglower`,
  `logupper`, `logstderr`, `nsamples`, `seed`, `status`, and the per-block records
  from MatrixPermanents.jl.
- `regime(A; λ)` returns `(:dominant, μ)` or `(:general, μ)` without computing
  anything else; `:exact` is decided by the work estimate, so `regime` reports only
  the dominance side.
- Interim: exact only, via `MatrixPermanents.permanent` in `BigFloat` or `Rational`
  then `log`; throw an `ArgumentError` above n = 30.

### 1c. Marginals and derived observables (`src/observables/`)

`marginals(A; λ, method = :auto, …) -> MarginalResult` with fields `P`, `logZ`,
`method`, `regime`, `exact::Bool`, and the diagonal of `M`.

- Exact: `P = M .* permanent_minors(M) ./ exp(logZ)`, computed in log space or in
  exact arithmetic so small entries do not underflow. Interim: n² calls to
  `permanent`.
- Approximate: the Bethe beliefs `β` from `bethe_permanent`; mark `exact = false`.
  (Self-normalised SIS marginals arrive in Phase 2.)

Derived observables, all taking a `MarginalResult` (no new permanent evaluations):

| function | definition |
|---|---|
| `occupancy(m)` | `n − tr(P)`, the expected number of non-idle vertices |
| `vertex_deletion(m)` | `Rᵢ = −log(pᵢᵢ / Mᵢᵢ)` (equals `−log pᵢᵢ` with zero diagonal) |
| `edge_deletion(m)` | matrix of `−log(1 − pᵢⱼ)` for `i ≠ j` with `Aᵢⱼ > 0`, zero elsewhere |
| `entropy(m)` | `log Z − Σᵢⱼ pᵢⱼ log Mᵢⱼ`, zero-weight entries contributing zero |
| `free_energy_density(m)` | `log Z / n` |

Exact deletion identities (document them in `theory.md`): deleting vertex i keeps
exactly the configurations in which i is idle, so `Z(A without i) = Z(A)·pᵢᵢ/Mᵢᵢ`;
`Z` is affine in each off-diagonal entry, so zeroing `Aᵢⱼ` gives
`Z(A)·(1 − pᵢⱼ)`. With approximate marginals, these scores inherit the marginals'
error: state that in the docstrings.

### 1d. λ handling (`src/partition/`)

- `lambda_grid(A; n = 25, lo, hi)`: logarithmic grid; default range from
  `0.01/r(A)` to `100/r(A)`.
- `calibrate_lambda(A; occupancy = 0.5, tol = 1e-3)`: find `λ*` with
  `occupancy = target · n` by bisection in `log λ`. Valid because
  `d E|S| / d log λ = Var|S| ≥ 0`, so occupancy is non-decreasing in λ. Return `λ*`
  and the regime at `λ*`.
- `small_lambda_terms(A)`: `c₂ = Σ_{i<j} AᵢⱼAⱼᵢ` (reciprocated weight) and
  `c₃ = Σ_{i<j<k} (AᵢⱼAⱼₖAₖᵢ + AᵢₖAₖⱼAⱼᵢ)`, the total weight of directed
  triangles with each directed 3-cycle counted once (not once per starting
  vertex; equivalently `tr(A³)/3` for zero diagonal), so that
  `log Zλ = c₂λ² + c₃λ³ + O(λ⁴)`.

### 1e. Permanental polynomial (exact, small n)

`partition_polynomial(A)`: the coefficients `c_k = Σ_{|S|=k} per(A[S])` of
`Zλ = Σ_k c_k λ^k`, from MatrixPermanents.jl's `permanental_polynomial` when
available; interim: subset enumeration for n ≤ 16.

### Acceptance for Phase 1

Fixtures (exact rational arithmetic where possible), each its own test:

| graph (symmetric 0/1 adjacency) | `Zλ` | `Z₁` |
|---|---|---|
| star K₁,₆ (7 vertices) | `1 + 6λ²` | 7 |
| cycle C₆ plus one isolated vertex | `1 + 6λ² + 9λ⁴ + 4λ⁶` | 20 |
| path on three vertices | `1 + 2λ²` | 3 |

- Path at λ = 1: `P = [2 1 0; 1 1 1; 0 1 2] / 3`, `occupancy = 4/3`,
  `vertex_deletion = [log 1.5, log 3, log 1.5]`.
- Star: `R(centre) = log(1 + 6λ²)`, each leaf `log(1 + 6λ²) − log(1 + 5λ²)`.
- A directed acyclic graph gives `log Zλ = 0` for every λ.

Identities on random weighted directed matrices (n ≤ 8, exact):

- `Zλ = Σ_S λ^|S| per(A[S])` by enumeration.
- `P` doubly stochastic; `Σⱼ` and `Σᵢ` equal 1 to 1e-12.
- Vertex and edge deletion against explicit recomputation.
- `occupancy` against a central finite difference of `log Zλ` in `log λ`.
- `logpartition(c·A; λ) == logpartition(A; λ = c·λ)`.
- Permanental polynomial: `per(xI − A) = Σ_k (−1)^k c_k x^(n−k)` and
  `Zλ = (−λ)ⁿ per(−λ⁻¹I − A)`.
- `c₂`, `c₃` against the polynomial coefficients.
- `entropy` against `−Σ_σ P(σ) log P(σ)` by enumerating permutations.
- Block-triangular `A`: `log Z` equals the sum over strongly connected components.

Regimes: `:auto` chooses each branch on constructed matrices (small exact; large and
dominant; large and general) and records it; in the dominant regime, the estimate
lies within 4 standard errors of the exact value for n ≤ 25 in ≥ 99% of seeded
runs; every approximate result lies inside its certified bracket.

## Phase 2 — Scale and undirected networks (release v0.2)

Requires MatrixPermanents.jl Phase 5.

- `marginals(…; method = :sis)`: self-normalised marginals from
  `permanent_estimate(M; method = :sis)`, with effective sample size; checked
  against the Bethe lower bound.
- Undirected networks. `matching_partition(G; λ)` for a symmetric weighted matrix:
  `Σ_matchings λ^|M| ∏_{e∈M} w_e` (the monomer–dimer partition function), exact via
  MatrixPermanents.jl `loop_hafnian` for small n; for large n, single-edge Glauber
  dynamics with annealing (Miao & Yin, arXiv:2609.21936: near-linear mixing at fixed
  activity on any simple graph) for estimates of `log Z` and edge marginals. State in
  the docstring how this differs from `per(I + λA)` on a symmetric matrix (there, an
  undirected edge enters a 2-cycle as `w²` and longer cycles appear in both
  orientations).
- Benchmarks (`benchmark/`): time and accuracy of every method across n, density and
  λ; publish raw results with machine details.

**Acceptance.** SIS marginals agree with exact marginals for n ≤ 20 within their
reported error in ≥ 95% of seeded runs; matching partition function agrees with
brute-force enumeration of matchings for n ≤ 14.

## Phase 3 — Multilayer, temporal and null models (release v0.3)

### 3a. Multilayer (`src/multilayer/`)

- `LayeredNetwork(layers::Vector{<:AbstractMatrix}, cross::Dict{Tuple{Int,Int},
  <:AbstractMatrix}; identity_links = nothing)`. Identity links are typed
  (`:same_actor`) with an explicit policy on whether configurations may use them.
- `coupling(L; λ) -> CouplingResult`: `Φλ = log Zλ(𝒜) − Σ_l log Zλ(A_l)` with the
  cross-layer edge marginals. Facts to test: `Φλ ≥ 0`; `Φλ = 0` exactly when no
  positive-weight directed cycle crosses layers (in particular when cross-layer
  edges all go one way); `∂Φλ/∂ log A_e = p_e` for a cross-layer edge `e`.
- Results combine uncertainty from the joint and per-layer estimates (certified
  brackets combine by interval arithmetic; standard errors by root sum of squares
  assuming independent runs, which the code must ensure).

### 3b. Temporal (`src/temporal/`)

- `ContactEvents(src, dst, t; duration, layer, weight)` with a documented timestamp
  convention and provenance.
- `snapshot(events, window; semantics)`, where `semantics` is required:
  `:standing` (a relation that persists through the window: obligations,
  compatibilities, ongoing ties) or `:sequential`. For `:sequential`, throw an
  `ArgumentError` explaining that windowed cycles need not respect time order and
  pointing to time-respecting methods (arborescences) instead.
- `window_sensitivity(events, windows; λ)`: `log Zλ` and occupancy across window
  lengths.

### 3c. Null models (`src/observables/nulls.jl`)

- `reciprocal_null(A; nsamples, seed)`: samples from a directed configuration
  ensemble that preserves expected in- and out-degrees and reciprocity (the
  interacting directed configuration model of Boguñá & Serrano,
  arXiv:2412.15923; fit node energies and the interaction term by fixed-point
  iteration on expected degrees and reciprocity).
- `null_normalised(f, A; null, nsamples)`: `f(A)` minus its mean under the null, with
  the null's standard deviation. Because `log Zλ` at small λ is dominated by
  reciprocity, a null that does not preserve reciprocity is not offered.
- Graphs.jl extension: `logpartition`, `marginals` and `coupling` methods for
  `AbstractGraph` / `AbstractSimpleWeightedGraph`-like inputs with an explicit
  weight function; nothing is inferred.

**Acceptance.** Coupling facts above as tests; `:sequential` refuses with the
documented message; the null sampler reproduces target degrees and reciprocity
within sampling error.

## Phase 4 — Exchange networks (release v0.4)

`src/exchange/` and the ExchangeClearing.jl extension. ExchangeClearing.jl is our own
sibling package (github.com/randsley/ExchangeClearing.jl, planned in its own
`dev/plans/`); it owns clearing (optimal cycle packings under a cycle cap) and pool
generators. Until it is registered, take it through `[sources]` as with
MatrixPermanents.jl. Add the weak dependency and the extension in this phase.

- `ExchangePool(compat::AbstractMatrix; pair_ids, attributes)`: vertices are
  incompatible patient–donor pairs; `compat[i, j] > 0` when the donor of i is
  compatible with the patient of j. Non-directed donors (chains) are out of scope in
  v0.4: reject them with a clear error.
- `exchange_ensemble(pool; λ)`: `logpartition` and `marginals` on the pool;
  `unmatched_probability(pool; λ)` returns `pᵢᵢ` per pair.
- Zero-temperature link (document and test): for a 0/1 compatibility matrix,
  `Zλ = Σ λ^|S| per(A[S])` is dominated as λ → ∞ by the largest servable sets, so
  maximum-cardinality uncapped clearing is the λ → ∞ limit, and `pᵢᵢ` tends to the
  share of maximum clearings that leave pair i unmatched. Uncapped optimal clearing
  is a maximum-weight assignment on the support of `I + A` (Benedek et al.,
  arXiv:2312.16653).
- `capped_ensemble(pool; λ, maxcycle)`: exact enumeration of vertex-disjoint cycle
  packings with cycle length ≤ `maxcycle` (enumerate simple cycles up to that length,
  then a subset dynamic programme), for pools up to about 25 pairs; refuse larger
  pools. Return `log Z` and `pᵢᵢ` under the cap.
- `relaxation_gap(pool; λ, maxcycle)`: `log Z_uncapped − log Z_capped` and the
  change in each `pᵢᵢ`.
- ExchangeClearing.jl extension: `optimal_clearing(pool; maxcycle)` calling its
  clearing solver;
  `clearing_comparison(pool; λ, maxcycle)` tabulates `pᵢᵢ` against whether each pair
  is matched in the optimal clearing.
- Synthetic pools: the Saidman et al. (2006) generator, with seeds, lives in
  ExchangeClearing.jl; `experiments/` calls it.

**Acceptance.** Capped ensemble with `maxcycle = n` equals the uncapped ensemble;
with `maxcycle = 2` equals the matching partition function on the reciprocated
pairs with edge weight `λ²·AᵢⱼAⱼᵢ`;
the λ → ∞ limit of `pᵢᵢ` matches enumeration of maximum clearings on small pools;
the extension loads only when ExchangeClearing.jl is present.

## Phase 5 — Research release (v1.0)

- Stable, documented API; a "Theory" page with every identity; tutorials:
  getting started, regimes and uncertainty, exchange pools, multilayer coupling.
- `experiments/`: reproducible scripts for the flagship exchange study (synthetic
  pools; does `pᵢᵢ` add to known hard-to-match markers in predicting which pairs
  optimal clearing leaves unmatched?) and the secondary contagion tests, each
  reporting the falsification criterion: out-of-sample value beyond reciprocity
  (`c₂`), directed triangles (`c₃`), degree, spectral radius, clustering, temporal
  reachability and community mixing, against the reciprocity-preserving null.
  Negative results are reported.
- Registration in the General registry after MatrixPermanents.jl's required release;
  archival DOI (Zenodo).

## Out of scope unless asked

Causal or source inference, clinical or allocation decisions, identification of
individuals, scraping or collecting personal data, and any time-respecting contagion
model other than a documented pointer to arborescence methods.

## References for `docs/src/refs.bib`

- Merris, Rebman & Watkins (1981), Linear Algebra Appl. 38, 273–288.
- Heilmann & Lieb (1972), Commun. Math. Phys. 25, 190–232.
- Roth, Sönmez & Ünver (2004), Q. J. Econ. 119(2), 457–488.
- Abraham, Blum & Sandholm (2007), ACM EC, 295–304.
- Saidman et al. (2006), Transplantation 81(5), 773–782.
- Arslan & Omer (2024), Math. Program. Comput. 16(1), 151–184 (their KidneyExchange.jl,
  github.com/jeremyomer/KidneyExchange.jl, unregistered; unrelated to our
  ExchangeClearing.jl).
- Benedek et al. (2023), arXiv:2312.16653.
- Kivelä et al. (2014), J. Complex Netw. 2(3), 203–271.
- Boguñá & Serrano (2024), arXiv:2412.15923.
- Miao & Yin (2026), arXiv:2609.21936.
- Mann (2026), arXiv:2611.33485.
- Vontobel (2013), IEEE Trans. Inf. Theory 59(3), 1866–1901.
- Anari & Rezaei, SIAM J. Comput. 54(4) (2025), FOCS19-81–101.
