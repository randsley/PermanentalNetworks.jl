# News

## Unreleased

### New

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
  * Derived observables: `occupancy`, `vertex_deletion`, `edge_deletion`, `entropy`,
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

* No ExchangeClearing.jl weak dependency yet: ExchangeClearing.jl is our own sibling
  package and does not exist yet. The dependency and extension arrive in Phase 4.
* `logpartition`'s `rtol` defaults to `nothing` (MatrixPermanents.jl's default sample
  count, `10^6` for the walk), not `1e-3`: with Mann's bound at `conf = 0.99`,
  `rtol = 1e-3` asks for `7.6·10^6 n²` walk samples at μ = 4 and `8.1·10^8 n²` at
  μ = 1.25, hours for moderate `n`. A `nsamples` keyword is added.
* `method = :auto` follows MatrixPermanents.jl, which uses sequential importance
  sampling (with its certified bracket) for general blocks when `allow_random`, and the
  Bethe approximation only with `allow_random = false`; the plan named Bethe.
* `marginals` with `method = :auto` chooses exact marginals when about `n` times the
  work of one permanent (MatrixPermanents.jl's cost model) fits in `maxwork`.
* `calibrate_lambda` uses exact marginals by default (`method = :exact`), so the
  bisection is monotone; it returns `(λ, occupancy, regime, mu)`.
* `regime` uses MatrixPermanents.jl's internal `_best_dominance` (marked `INTERIM`):
  MatrixPermanents.jl has no public function for the dominance factor alone.
* `matching_partition` puts λ on each matched edge (dimer), as in the plan's formula
  `Σ λ^|M| ∏ w_e` and in Miao & Yin; `logpartition` puts it on each covered vertex.
* Miao & Yin's mixing bound is for unweighted graphs at fixed activity; the Glauber
  dynamics here also accepts edge weights, where it is correct but no bound is proved.
  Their counting algorithm (Jerrum–Sinclair dynamics with learned monomer weights) is
  not implemented: `log Z` comes from plain annealing over activity.
* `MarginalResult` gains `Pstderr` and `ess`.
* The plan's interim exact-only paths were not needed: MatrixPermanents.jl's kernels
  (its plan's phases 1–5) are available on its `main` branch.
