# News

## Planned for v0.2.0

* **Changed: `marginals` with `method = :auto` and `allow_random = false`** now falls back on
  `:fractional`, not `:bethe`, where exact marginals are too much work. `method = :bethe` gives the
  old result. `:auto` still samples when it may, and `logpartition` still uses Bethe.
* **`marginals(A; λ, method = :fractional)`**: fractional belief propagation with γ = 0.9 (Chertkov and
  Yedidia 2013). In a planned test on synthetic matrices it was safer than Bethe at no higher mean error.
* **`susceptibility(A; λ)`**: the covariance of the vertices' activity, which is how each
  vertex's occupancy responds to another vertex's own `λ`. Exact, for small networks.
* **`cycle_lengths(A; λ)`**: the expected number of cycles of each length, and each vertex's
  probability of being in one. Exact, for components of up to about 20 vertices.
* **`feedback_balance(J; λ)`** and **`feedback_by_order(J)`**: how far positive and negative
  feedback cancel in a signed interaction matrix, as `det(I - λJ) / per(I + λ|J|)` and for
  each number of vertices. New tutorial: feedback in a food web.
* **New tutorial: exchange cycles in a Bose gas**, with a test of `marginals` and
  `cycle_lengths` against the exact results for an ideal gas in a trap.

## Unreleased (planned for v0.1.1)

* **Fixed: unconverged Bethe marginals were returned without notice.** `marginals` with
  `method = :bethe`, or `:auto` with `allow_random = false`, now runs belief propagation again
  with ten times the sweeps if it has not converged, and throws an error if that fails too.

## v0.1.0

First registered release. Needs MatrixPermanents.jl 0.2.3 or later in 0.2.x, whose Bethe marginals are
corrected: 0.2.2 could report convergence too early.

### Changed after an audit of the API (29 December 2026)

* **Renamed:** `entropy` is `configuration_entropy` (StatsBase.jl exports `entropy`);
  `null_normalised` is `null_comparison`; `calibrate_lambda` takes and returns
  `occupancy_fraction`, not `occupancy`; `CouplingResult` has `loglower`, `logupper` and
  `logstderr`, not `lower`, `upper` and `stderr`.
* **Unknown keywords are refused** by `marginals` and everything that passes keywords to it.
  They were ignored. `coupling` takes its keywords explicitly, and `marginal_options` for
  those of `marginals` alone; `nsamples` no longer reaches the marginals.
* **No silent integer overflow:** `logpartition`, `marginals`, `matching_partition` and
  `small_lambda_terms` go over to `BigInt` when integer entries would not fit.
* **Small exact marginals** (below 10⁻⁶) are accurate relative to their own size. At large λ
  some came out negative, and `vertex_deletion` then failed.
* **Self-loops:** `occupancy` counts a vertex on its loop as not idle, so that it equals
  `d log Zλ / d log λ` and `calibrate_lambda` bisects on a monotone function;
  `configuration_entropy` tells idle from on-its-loop.
* **Regime:** sampled marginals report the regime of the matrix, not always `:general`.
* **Events:** `window_sensitivity` rows carry the events' `provenance`; a layer that no event
  has is refused.
* **Checks that could be bypassed:** the types `ExchangePool`, `LayeredNetwork` and
  `ContactEvents` have only checking constructors; `null_comparison` with a fitted null
  refuses weighted networks, another number of reciprocated pairs, `nsamples` and `seed`.
* **Exchange:** `capped_ensemble` refuses pools with more than `maxncycles` cycles;
  `clearing_comparison` takes `marginal_options`, for example a seed; `exchange_ensemble`,
  `unmatched_probability` and `clearing_comparison` accept a matrix, and
  `unmatched_probability` a `CappedResult`.

### New

* **Assignment probabilities study.** A score computed without the exact answer was meant to tell when the
  Bethe approximation of assignment probabilities is wrong. It failed its test: not usable on any of three
  kinds of matrices it was not tuned on. Protocol, code and data are in `dev/plans/assignment-marginals.md`
  and `experiments/assignment`.
* **Contagion mechanism experiment.** Most of what `log Zλ / n` adds to the prediction of contagion is in
  simpler quantities. Beyond counts of short cycles and other measures, a gain is not established (1.2 %,
  95 % interval −0.2 to 2.5). Protocol, code and data are in `dev/plans/contagion-mechanism.md` and
  `experiments/mechanism`.
* **Contagion experiment (Phase 5).** On synthetic networks, `log Zλ / n` improves the
  prediction of how much of a network stays infected in simulated SIS contagion, beyond 11
  established measures (squared error 30.4 % lower, 95 % interval 27.5 to 33.3). Protocol,
  code and data are in `dev/plans/contagion-tests.md` and `experiments/contagion`.
* **Exchange experiment (Phase 5).** On synthetic pools, the uncapped `pᵢᵢ` improves the
  prediction of which pairs optimal clearing leaves unmatched, beyond local network
  structure (log loss 18.6 % lower, 95 % interval 16.8 to 20.5). Protocol, code and data
  are in `dev/plans/exchange-experiment.md` and `experiments/exchange`.
* **Tutorials (Phase 5).** Getting started, regimes and uncertainty, exchange pools, and
  multilayer coupling, in the documentation; their examples run as doctests or at build
  time.
* **Exchange networks (Phase 4).**
  * `ExchangePool(compat; pair_ids, attributes)`; non-directed donors (chains) are
    refused.
  * `exchange_ensemble(pool; λ)` (marginals on the pool) and `unmatched_probability`
    (`pᵢᵢ`).
  * `capped_ensemble(pool; λ, maxcycle)` → `CappedResult`: exact `log Z` and `pᵢᵢ` with
    cycles of at most `maxcycle` pairs, by cycle enumeration and a memoised subset
    dynamic programme, for pools up to 25 pairs.
  * `relaxation_gap(pool; λ, maxcycle)`: `log Z_uncapped − log Z_capped` and the change
    in each `pᵢᵢ`.
  * ExchangeClearing.jl extension (weak dependency): `optimal_clearing` and
    `maximum_clearings` accept an `ExchangePool`; `clearing_comparison(pool; λ,
    maxcycle)` tabulates `pᵢᵢ` (uncapped, and capped with `capped = true`) against
    whether each pair is matched in the optimal clearing.
  * The Theory page states the zero-temperature link, the capped recursion and the
    relaxation gap.
* **Multilayer, temporal and null models (Phase 3).**
  * `LayeredNetwork(layers, cross; identity_links, identity_policy, identity_weight)`,
    `supra_adjacency`, `supra_index`. Identity links (`:same_actor`) need an explicit
    `identity_policy`: `:forbid` (recorded, never used) or `:allow` with a weight.
  * `coupling(L; λ)` → `CouplingResult`: `Φλ = log Zλ(whole) − Σ log Zλ(layer)` with
    the cross-layer edge marginals. `Φλ = 0` is detected from the strongly connected
    components (`method = :structural`, nothing computed). Brackets combine by
    interval arithmetic (and never go below 0); standard errors by root sum of squares,
    each part sampled from its own derived seed.
  * `ContactEvents(src, dst, t; duration, layer, weight, n, provenance)` with a
    half-open timestamp convention; `snapshot(events, window; semantics)`, where
    `semantics = :standing` is required and `:sequential` is refused with an
    explanation; `window_sensitivity(events, windows; λ, semantics)`.
  * `reciprocal_null(A; nsamples, seed)` → `ReciprocalNull`: the interacting directed
    configuration model of Boguñá & Serrano (arXiv:2412.15923), keeping expected
    degrees and the number of reciprocated pairs; `null_comparison(f, A)` compares a
    statistic with it.
  * Graphs.jl extension: `logpartition`, `marginals` and `coupling` for
    `AbstractGraph`s with an explicit `weight(u, v)`.
* **Scale and undirected networks (Phase 2).**
  * `marginals(A; λ, method = :sis)`: self-normalised marginals from MatrixPermanents.jl's
    sequential importance sampling, `nruns` independent seeded runs pooled, with a
    standard error per entry (`Pstderr`) and the effective sample size (`ess`); `logZ`
    pools the runs' unbiased estimates and is checked against the certified bracket
    (`partition.status`). `method = :auto` now uses `:sis` when exact marginals are too
    costly and `allow_random`, else `:bethe`.
  * `matching_partition(W; λ)` → `MatchingResult`: the monomer–dimer partition function
    of an undirected weighted graph and its edge marginals, per connected component,
    exactly through MatrixPermanents.jl's `loop_hafnian`, or by single-edge Glauber
    dynamics with annealing (independent seeded chains, standard errors from their
    spread). `validate_symmetric` checks the input. The docstring and the Theory page
    state how this differs from `logpartition` on a symmetric matrix.
  * `logpartition` gains `proposal` (default `:bp`) for `:sis` and `:auto`. The first
    benchmark run showed MatrixPermanents.jl's default `:sinkhorn` proposals falling
    below the certified lower bound on sparse 50-vertex networks.
  * `benchmark/run.jl`: time and accuracy of every method across size, density and λ;
    raw results with machine details in `benchmark/results/`.
* **Core partition function and observables (Phase 1).**
  * `validate_adjacency`: square, finite, non-negative, dense or sparse; zero diagonal
    unless `selfloops = true`.
  * `logpartition(A; λ, method)` → `PartitionResult`: `log Zλ = log per(I + λA)` through
    MatrixPermanents.jl's `logpermanent` and `permanent_estimate` (`:exact`, `:walk`,
    `:sis`, `:bethe`, `:auto`), with method, regime, μ, certified bracket, standard
    error, sampling provenance, status and per-block results kept separate.
    `regime(A; λ)` reports the dominance side only.
  * `marginals(A; λ, method)` → `MarginalResult`: exact edge marginals from all
    permanental minors at once (exact arithmetic for integer and rational inputs;
    Sinkhorn-balanced floating point otherwise, accurate for any λ), or the Bethe
    beliefs, marked approximate.
  * Derived observables: `occupancy`, `vertex_deletion`, `edge_deletion`, `configuration_entropy`,
    `free_energy_density`.
  * λ handling: `lambda_grid`, `calibrate_lambda` (bisection in log λ on occupancy),
    `small_lambda_terms` (`c₂`, `c₃`).
  * `partition_polynomial`: the coefficients of `Zλ`, exactly, through
    MatrixPermanents.jl's `permanental_polynomial`.
  * A Theory page states every identity used, with proof sketches.
* Package skeleton: project layout, Graphs.jl weak dependency with an empty
  `PermanentalNetworksGraphsExt`, tests with Aqua and JET, Documenter set-up and CI on
  Linux, macOS and Windows for the Julia LTS and current release.

### Differences from the implementation plan

* ExchangeClearing.jl is a weak dependency from Phase 4.
* `ExchangePool` takes a `nondirected` keyword only to refuse non-directed donors.
* `clearing_comparison` reports the uncapped `pᵢᵢ`, and the capped one with
  `capped = true`, next to the optimal clearing's `matched`; without ExchangeClearing.jl
  it throws an `ArgumentError` saying to load it.
* `logpartition`'s `rtol` defaults to `nothing` (MatrixPermanents.jl's default sample
  count, `10^6` for the walk), not `1e-3`: with Mann's bound at `conf = 0.99`,
  `rtol = 1e-3` asks for `7.6·10^6 n²` walk samples at μ = 4 and `8.1·10^8 n²` at
  μ = 1.25, hours for moderate `n`. A `nsamples` keyword is added.
* `method = :auto` follows MatrixPermanents.jl, which uses sequential importance
  sampling (with its certified bracket) for general blocks when `allow_random`, and the
  Bethe approximation only with `allow_random = false`; the plan named Bethe.
* `marginals` with `method = :auto` chooses exact marginals when the work of all the
  permanental minors, `Σ n_b² 2^(n_b − 1)` over the strongly connected parts, fits in
  `maxwork`. It used `n` times the work of one permanent, which on sparse networks can be
  far too low: a 50-vertex network was computed "exactly" for over an hour per λ.
* `calibrate_lambda` uses exact marginals by default (`method = :exact`), so the
  bisection is monotone; it returns `(λ, occupancy_fraction, regime, mu)`.
* `matching_partition` puts λ on each matched edge (dimer), as in the plan's formula
  `Σ λ^|M| ∏ w_e` and in Miao & Yin; `logpartition` puts it on each covered vertex.
* Miao & Yin's mixing bound is for unweighted graphs at fixed activity; the Glauber
  dynamics here also accepts edge weights, where it is correct but no bound is proved.
  Their counting algorithm (Jerrum–Sinclair dynamics with learned monomer weights) is
  not implemented: `log Z` comes from plain annealing over activity.
* `MarginalResult` gains `Pstderr` and `ess`.
* `reciprocal_null` fits by damped Newton steps on the convex dual, not by the plan's
  fixed-point iteration: the plain fixed point needed over 10⁵ iterations near
  saturated degrees, Newton reaches machine precision in about ten steps.
* `reciprocal_null` accepts only 0/1 matrices (no silent binarisation of weights);
  `null_comparison` offers only this null, as the plan requires.
* `coupling` takes `marginals`, `marginal_method` and `marginal_options`; `window_sensitivity` takes
  explicit windows `(t0, t1)` (for window lengths, pass windows from a common start)
  and needs `semantics`, as `snapshot` does.
* The Graphs.jl methods refuse undirected graphs unless `both_directions = true`, and
  need `weight`; no weights are read from weighted graph types.
* The plan's interim exact-only paths were not needed: MatrixPermanents.jl, in the General
  registry, has all the kernels since 0.2.1.
