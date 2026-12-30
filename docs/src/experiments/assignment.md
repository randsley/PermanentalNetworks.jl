# When can approximate assignment probabilities be trusted?

Suppose each way of matching n rows to n columns has a weight: the product of the entries it uses. The
probability that row i goes to column j is then a ratio of permanents, which can be computed exactly only for
small n. The [Bethe approximation](../theory.md) is much cheaper, but it can be badly wrong, and it doesn't say when.

We tested a warning: a score, computed without the exact answer, meant to tell when Bethe is wrong.
**The warning is not usable.** It failed on all three kinds of matrices it had not been tuned on.

One of the approximations used to build the score, corrected Sinkhorn, did well in its own right. The
study was not designed to test that, so it is a lead, not a result.

!!! warning "Synthetic matrices only"
    Every matrix here was generated. Nothing was tested on real matching or tracking data.

## The question and the design

The [protocol](https://github.com/randsley/PermanentalNetworks.jl/blob/main/dev/plans/assignment-marginals.md)
was committed before any matrix of the study was drawn. It was amended three times, each time before
any error had been compared with any score.

**Four approximations:** Sinkhorn scaling, Bethe, a method halfway between them, and corrected Sinkhorn, which
differentiates [McCullagh's determinant formula](https://arxiv.org/abs/1205.5723) for the permanent.

**The error, T,** is the total variation distance to the exact probabilities, averaged over rows. A
matrix counts as wrong when Bethe's T is above 0.05.

**The score, G,** is the same distance between Bethe and corrected Sinkhorn. The baseline it had to beat uses the size n,
the mean row entropy, the largest entry, and the distance between Sinkhorn and Bethe.

| Family | Weights | Used for |
|:--|:--|:--|
| Gaussian | independent normal log weights | tuning and test |
| Points | noisy copies of random points | tuning and test |
| Clusters | groups of nearly identical rows and columns | test only |
| Sparse | random zeros | test only |
| Near 4-cycles | weakly linked, nearly balanced 2 × 2 blocks | test only |

Tuning used 1,600 matrices with n = 8 and 12. The test used 4,500, with n = 8, 12 and 16.

## Results

**Control.** With G shuffled within each family and size, the median gain over 20 shuffles was 0.1 %, and
the largest 2.6 %, well below the 10 % that counts.

| Question | Result | Verdict |
|:--|:--|:--|
| 1. Does G improve on the baseline, on the unseen families? | −4.9 % (95 % interval −13.2 to 3.3); at least 10 % needed | not established |
| 2. Is the warning usable on every unseen family? | failed on all three | **not usable** |
| 3. Is the warning contradicted at large n? | in none of 9 settings | not contradicted |

The gain is the fall in squared error when predicting log T. The warning had to catch at least 90 % of the wrong
matrices, and flag at most 30 % of the right ones:

| Unseen family | Gain from G | Wrong matrices caught | Right matrices flagged |
|:--|--:|--:|--:|
| Clusters | 39 % | 82 % of 152 | 4 % of 748 |
| Sparse | 51 % | 98 % of 293 | 33 % of 602 |
| Near 4-cycles | −99 % | 65 % of 675 | 0 % of 225 |

**Question 3 is not a confirmation.** Up to n = 150 it uses trapped bosons, for which the average of the
probabilities is known exactly but not the probabilities themselves. The average bias can only show that a warning is
too low, never that it is right. In the closest setting the bias was 0.0452 and the predicted error 0.0447. At n = 12, where
the true error is known, the prediction was too low in two of three settings: 0.072 against 0.083, and 0.039 against 0.044.

### Why it failed

This was examined after the results were seen. Within each unseen family, G ranks the matrices well: its rank correlation with
Bethe's error is 0.92 to 0.95. But its scale differs between families. Bethe's error is typically
0.4 × G on Gaussian and sparse matrices, 0.7 × G on points, and about 1 × G on clusters and near 4-cycles. A threshold
tuned on one kind of matrix is wrong for another.

### Comparing the methods

These results have no verdict. The mean T of each method on the test matrices:

| Family | Sinkhorn | Bethe | Halfway | Corrected Sinkhorn |
|:--|--:|--:|--:|--:|
| Gaussian | 0.124 | **0.043** | 0.069 | 0.052 |
| Points | 0.094 | 0.052 | 0.053 | **0.033** |
| Clusters | 0.054 | 0.030 | 0.034 | **0.018** |
| Sparse | 0.133 | **0.048** | 0.072 | 0.056 |
| Near 4-cycles | 0.105 | 0.145 | 0.067 | **0.037** |

* **Corrected Sinkhorn had a lower T than Sinkhorn on every test matrix.** Against Bethe it was lower on half of them.
* **Its worst cases are milder.** Its largest T was 0.18, against 0.49 for Bethe.
* **The measure matters.** By excess log loss, Bethe is the worst of the four in every family, and
  corrected Sinkhorn the best. Bethe puts some possible matches at 0, which a log measure punishes heavily. How heavily
  depends on the floor given to zeros, here 10⁻¹².
* **That may explain a disagreement.** [Mena et al. (2020)](https://proceedings.mlr.press/v118/mena20a.html) measured errors of log
  probabilities and preferred Sinkhorn; a table in [Chen and Liu's preprint (2026)](https://arxiv.org/abs/2612.17129) favours Bethe. On Gaussian and
  sparse matrices we see both: Bethe wins on T, and Sinkhorn on log errors.
* **Bethe's bias need not fade as n grows.** For bosons at the condensation temperature it was still 0.065 at
  n = 150, against −0.033 for corrected Sinkhorn. In matrices of two or three large blocks, every method's
  error did shrink with n.

## Limits

* Exact probabilities stop at n = 16 here, except for the block matrices.
* Five sparse matrices of the 4,500 were left out, because Bethe did not converge.
* The verdict is on this score, this predictor and this tuning. Tuning on more kinds of matrices might do better; that
  was not tested.
* The advantage of corrected Sinkhorn was noticed, not predicted. A [later study](averaged.md) tested its average with
  Bethe as a default.

## Data and code

The code is in
[`experiments/assignment`](https://github.com/randsley/PermanentalNetworks.jl/tree/main/experiments/assignment).
Its `results` folder holds one row per matrix, with the seeds, under `2026-12-30-main`; the package revisions
are in `2026-12-30-main.txt`, the figures above in `2026-12-30-main-report.txt`, and those chosen after
seeing the results in `2026-12-30-main-explore.txt`.
