# Plan: `method = :fractional` for marginals

*Approved by the author on 30 December 2026, with the four recommendations at the end.*

**Goal.** Offer the method that the [averaged marginals study](averaged-marginals.md) proposes, fractional belief propagation with
γ = 0.9, and use it where `marginals` now falls back on Bethe without being asked.

## What the code does today
1. **`:auto` rarely uses Bethe.** It computes exactly if the work allows, then samples (`:sis`). Bethe is the fallback only with
   `allow_random = false`.
2. **Sampling should stay the default.** On 12 networks at n = 20 its mean T was 0.002, against 0.035 for γ = 0.9. It is slow: about
   5 s at n = 20 and 42 s at n = 200 (4 threads), against 0.2 s for γ = 0.9 at n = 200. The study did not compare the two.
3. **A bug: `marginals(A; λ, method = :bethe)` does not check that Bethe converged.** On 3 of 20 banded matrices from the
   study's pilot (n = 100) it returned unconverged beliefs, off by up to 7e-4, with `partition.status = :ok` and no warning.
   `:auto` with `allow_random = false` takes the same path. Version 0.1.0 has this bug.

## Stage 1: the bug, on `main`, for 0.1.1
- If `bethe_permanent` has not converged, try again with ten times the sweeps.
- If it still has not, throw an error that gives the certified gap and names `:sis` as the way out.
- **Test:** a stored band from the pilot that fails today; it must either agree with the study's converged solver to 1e-6 or throw.
- **Release after 0.1.0 is merged** in the General registry (due 2 January 2027). The pending registration is tied to
  its own commit, so work on `main` does not disturb it.

A better Bethe solver belongs in MatrixPermanents.jl, as separate work.

## Stage 2: the method, on `v0.2.0-dev`
`marginals(A; λ, method = :fractional)` returns the unique β with unit row and column sums and
β(1 − β)^0.9 ∝ M, up to row and column factors, M = I + λA.

- **Where:** a new file `src/partition/fractional.jl`, about 120 lines, ported from `scale` and `fractional` in
  `experiments/assignment/methods.jl`. No new dependency.
- **By block:** each strongly connected component apart, as the exact method does. Entries between components are exactly 0.
- **When it stops:** by a certificate, not by the size of the last step. The objective is Bethe's plus 0.1 times an entropy. Bethe's
  part is concave (Vontobel), so the whole is strongly concave with modulus at least 0.1, and a duality gap g bounds the distance to the
  solution by √(20 g), over all entries together. If the bound is not below 1e-6 within the allowed iterations, it throws.
- **What the bound means:** closeness to the fractional solution, *not* to the exact marginals. The documentation says so.
- **`MarginalResult`:** no new field. `method = :fractional`, `exact = false`, `Pstderr = nothing`. `logZ` comes from `logpartition`,
  as for `:bethe`.
- **γ is not a keyword.** Only 0.9 was tested as a default. A keyword can be added later without breaking anything; it
  could not be removed.
- **Size:** dense, O(n³) per step. The study's code took 0.05 s at n = 100, 0.2 s at 200, 1.9 s at 400 and 7.7 s at 800, against 0.1 s for
  Bethe at 800. That is acceptable for a first version, and the documentation gives the figures.
- **Everything that passes keywords on** (`exchange`, `coupling` through `marginal_options`, derived scores) accepts it. This gets a test, not
  new code.

## Stage 3: the fallback, on `v0.2.0-dev`
With `allow_random = false` and too much work for exact marginals, `:auto` uses `:fractional` in place of `:bethe`.
- **`logpartition` is not touched:** its Bethe value has a certified bracket, which the fractional method lacks.
- **It changes results**, so it goes in 0.2.0, first in the NEWS. `method = :bethe` gives the old behaviour.
- One existing test (`test/phase2.jl`) expects `:bethe` there and changes with it.

## Tests
- **Closed form:** on an isolated m-cycle pair (2 × 2, and even cycles of length 2m), the odds of the two permutations with weights U and V are
  (U/V)^(1/(m(1 − γ))).
- **Optimality:** log β + γ log(1 − β) − log M is a sum of row and column terms, on random networks.
- **Limits of the family:** γ = 0 gives Sinkhorn, and γ → 1 tends to Bethe (internal function).
- **The study's figures:** stored matrices, one of each kind, agree with the experiment's solver to 1e-6.
- **Structure:** relabelling, transposition, separate blocks, entries on no cycle, self-loops, one vertex, no edges; integer, rational, sparse and
  Graphs.jl input; λ from 1e-10 to 1e10.
- **Refusal:** with one iteration allowed it throws, and names the cause.
- The whole suite on Julia 1.10 and 1.13, Aqua, and the doctests.

## Documentation
The docstring and the regimes tutorial: when to use which method, the time figures, and the study's limits. Synthetic matrices; beyond n = 20 only bands;
4-cycles still a weak spot; Bethe slightly better on tracking; the average better on log loss. Credit goes to Chertkov and Yedidia (2013), Williams (2014)
and Williams and Lau (2018).

## Not in this plan
- The average of Bethe and corrected Sinkhorn: it passed the tests too, but was not preferred.
- A sparse or faster solver; other values of γ; fractional values of log Z.
- Any change to when `:auto` samples.

## Decisions, as approved
| Question | Decision |
|:--|:--|
| Unconverged Bethe: throw, or return with a warning? | throw |
| γ as a keyword? | not now |
| Change the `:auto` fallback in 0.2.0? | yes |
| Fix the bug first, as 0.1.1? | yes |
