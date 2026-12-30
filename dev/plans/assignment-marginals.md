# Protocol: when can approximate assignment probabilities be trusted?

*Approved by the author on 29 December 2026, before any matrix of this study was drawn. Later changes
are recorded as dated amendments at the end, never by editing the text above them.*

**Question.** For a weight matrix W, let P be the exact probability that row i is matched to column j
when permutations are weighted by the product of their entries. Can a cheap score, computed without
P, tell when the Bethe approximation of P is wrong? And how far can it be trusted on kinds of
matrices it was not tuned on?

## What is already known
- Sinkhorn, Bethe and exact marginals have been compared at n = 8 (Mena et al. 2020) and n = 14
  (Chen & Liu 2026, preprint). We cite this and do not claim it.
- The determinant correction to Sinkhorn is McCullagh's (2012); Streit (2015) used the same kind of
  saddle-point determinant for data association. We claim neither.
- We found no tested predictor of the error of these marginals. The search was not exhaustive.
- **Exploratory, 160 Gaussian matrices, n = 8 and 12:** the distance between Bethe and corrected
  Sinkhorn had rank correlation 0.85 to 0.97 with Bethe's true error within each setting. This chose
  the main score. It is not evidence for the answer.

## Methods compared
1. Sinkhorn. 2. Bethe. 3. Fractional, halfway between them. 4. Corrected Sinkhorn: McCullagh's
formula differentiated, C, then made positive as Q·exp((C − Q)/Q) and rescaled, where Q is Sinkhorn.
The exponent is clamped to ±30. The raw C can be negative, so it is reported but not used.

## Error measures
- **Main:** T, the total variation distance to P, averaged over rows.
- Excess log loss, −Σ P log(P̂/P) / n, and mean absolute error of log marginals (Mena et al.'s
  measure). Estimates of 0 where P > 0 are counted, then floored at 1e-12.
- Calibration error in ten fixed bins, computed from P itself, so no sampling noise.

## Matrices
| Family | Weights | Used for |
|:--|:--|:--|
| Gaussian | independent normal log weights | tuning and test |
| Points | noisy copies of random points, Gaussian kernel | tuning and test |
| Clusters | groups of near-identical rows and columns | test only |
| Sparse | random zeros, at least one permutation kept | test only |
| Near 4-cycles | weakly linked, nearly balanced 2 × 2 blocks | test only |

- **Sizes:** tuning at n = 8 and 12; test at 8, 12 and 16.
- **Spread:** each family has one temperature, drawn so that the mean row entropy of Sinkhorn covers
  its range evenly.
- **Numbers:** 400 tuning matrices per family and size, 300 test matrices per family and size.
- **Large n:** two- and three-block matrices, exact by summing over contingency tables, n up to at
  least 200. Descriptive only: how errors shrink with n.

## Scores
- **Main score G:** total variation distance between Bethe and corrected Sinkhorn.
- **Baseline B, which G must beat:** n, mean row entropy, largest entry and Sinkhorn–Bethe distance.
- **Also reported:** Chen & Liu's 4-cycle score.

Each predictor of log T is a ridge regression fitted on the tuning matrices only.

## Decisions, in this order
1. **Does G add to B?** Δ is the percentage fall in mean squared error of predicted log T on the test
   matrices of the three unseen families, each weighted equally, with a 95% bootstrap interval.
   Supported if Δ is at least 10% and the lower bound is above 0. Otherwise not established.
2. **Is the warning usable?** On the tuning matrices, set the lowest threshold on predicted T that
   catches 95% of matrices with T > 0.05. Usable if, in *every* unseen family, it still catches at
   least 90%, and flags at most 30% of matrices with T ≤ 0.05. Reported family by family.

Decision 2 is tested whatever decision 1 shows. If a family has fewer than 50 matrices on either side
of 0.05, decision 2 is "not testable" there, never a pass.

**Secondary, no verdict:** which method is best by each error measure, and whether the choice of
measure explains why Mena et al. preferred Sinkhorn while Chen & Liu's table favours Bethe.

## Checks before the main run
- P agrees with enumeration at n ≤ 7, and has unit row and column sums at every size.
- The 2 × 2 case: with off-diagonal weight 0.1, exact 0.0099 and Sinkhorn 0.0909.
- The halfway method solves the balanced and unbalanced 2 × 2 case exactly.
- Shuffled scores must give no gain. A planted score must be found.
- **Pilot:** 20 matrices per family and size on separate seeds, for time, failures and the counts on
  each side of 0.05. It may change numbers and temperature ranges, by amendment, not the decisions.
- Failures to converge are counted and reported by family. A method that fails on over 2% of a
  family's matrices gets no verdict there.

## Limits
Exact answers stop near n = 16 except for block matrices, so success there is not proof at n = 200.
All matrices are synthetic. A passing score is an empirical warning, not an error bound.

## References
Chen & Liu 2026, arXiv 2612.17129. McCullagh 2012, arXiv 1205.5723. Mena, Varol, Nejatbakhsh, Yemini
& Paninski 2020, PMLR 118:1–9. Streit 2015, 18th International Conference on Information Fusion.

## Amendment 1, 30 December 2026: a large-N check from the ideal Bose gas

*Approved by the author on 30 December 2026, before any result of the study existed. Nothing above this
heading changes: decisions 1 and 2 and their marks stand.*

**Why.** Exact marginals stop near n = 16. For N trapped bosons at sampled positions, the matrix
M_ij = exp(−|x_i − x_j|² / (2 sinh u)) has unknown marginals P at large N, but their *average* over
positions is known exactly, from the canonical recursion. That gives a test at N = 150.

**What it can show.** With f the exact one-cycle fraction (the mean of tr P / N), P̂ an approximation
and T its error as defined above:

`|mean(tr P̂ / N) − f| ≤ mean(T)`

because no entry of a row can be wrong by more than that row's total variation distance. So the
average bias is a **lower bound** on the average error. A small bias proves nothing, since errors of
opposite sign cancel.

**Data.** 3D harmonic trap, u = (ζ(3)/N)^(1/3) / t, at t = T/T₀ = 0.6, 1.0 and 1.4.
- N = 40, 80 and 150, with 2,000 independent snapshots per cell: cycle lengths drawn from the
  recursion, then positions from each cycle's Gaussian ring. New seeds.
- N = 12, with 500 snapshots per cell and exact P: a check of the inequality, and of how far the
  bias falls short of T.
- To reduce noise, tr P̂ / N is regressed on the snapshot's own one-cycle count, whose mean is f.

**Methods.** Bethe has the verdict. Sinkhorn, halfway and corrected Sinkhorn are descriptive. The
correction needs an analytic derivative at these sizes, checked against finite differences at n ≤ 12.

**Decision 3: is the warning contradicted at large N?** Freeze the predictor of T from the tuning
matrices. Convert predicted log T to T with the mean of exp(residual) on the tuning matrices.
- **Contradicted** if, in any of the 9 cells, the bias exceeds the mean predicted T: the one-sided
  lower bound of (±bias − mean predicted T) is above 0, at 95% shared equally over the 18 tests.
- **Not contradicted** otherwise. This is never reported as confirmed.
- If contradicted, the warning's claim is limited to the sizes tested with exact answers, whatever
  decision 2 shows.

**Descriptive.** Bias against N at each t; the condensate fraction bᵀĜb / N against its exact value,
with Ĝ_ij = P̂_ij / M_ij. The inequality above does not cover the condensate.

**Convergence.** Bethe is found by message passing, accepted when beliefs change by under 1e-7 over
20 iterations and rows and columns sum to 1 within 1e-6. Every failure goes to MatrixPermanents'
solver. No snapshot is dropped silently: over 2% unsolved in a cell means no verdict there, and if
any cell has no verdict, decision 3 can be "contradicted" but not "not contradicted".

**Checks first.** The sampler's one-cycle and condensate means agree with the recursion. Message
passing agrees with the package at n = 16 and 40 within 1e-3, **including isolated particles**, or
the package solver is used throughout. Sinkhorn on a cell of N = 12 obeys the inequality.

**Already seen.** Sizing runs of 30 to 100 snapshots at N = 16, 40 and 150 recorded time, failures and
spread. Average errors were not computed. At N = 150, t = 1, message passing had not converged for 10
of 30 snapshots after 5,000 iterations. On some snapshots with N = 16 or 40 it differed from the
package by up to 0.009, so the tolerance above is not met yet. The spread after regression was at most
0.042, so 2,000 snapshots give 95% half-widths of about 0.002.

**Limits.** One kind of matrix, with strong geometric structure. The predictor includes n and is
extrapolated from n ≤ 12 to 150, which is part of what is tested.

## Amendment 2, 30 December 2026: the Bethe solver

*Approved by the author on 30 December 2026, before any result of the study existed.*

Message passing is accelerated (Anderson), with up to three attempts. Beyond amendment 1's conditions, a
result needs a certified gap in log Bethe of at most 1e-5. If the full matrix fails, groups exchanging
under 1e-7 of belief per row and column are solved apart, each certified, and must match the full solution
within 1e-3. Remaining failures go to MatrixPermanents 0.2.3, which fixes an error found while preparing
this study. While tuning, the average diagonal of Bethe's marginals was seen for four matrices (N = 150,
t = 1.4), without comparison to the exact value. No decision or mark changes.

## Amendment 3, 30 December 2026, after the pilot: settings left open

*Approved by the author on 30 December 2026, before the main run.* No error had been compared with any
score. Numbers of matrices are unchanged. The pilot is in
`experiments/assignment/results/2026-12-30-pilot.txt`.

- **Temperature:** log weights are scaled to unit spread, and 1/temperature lies between 0.05 and 20.
- **Floor:** errors and distances below 1e-6 count as 1e-6 before logarithms, because solver error lies
  below that.
- **Predictors:** ridge regression on log n and a full quadratic in the other scores, for the baseline and
  the test model alike. Sinkhorn–Bethe distance and G enter as logarithms. n enters linearly, because two
  tuning sizes cannot show a curve.
- **Corrected Sinkhorn:** unlinked groups are treated separately. Up to 2,048-bit arithmetic is used where
  double precision loses the answer.
- **Family details** are in `families.jl`.
