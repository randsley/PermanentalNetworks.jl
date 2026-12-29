# Does pᵢᵢ predict who stays unmatched?

On synthetic kidney-exchange pools, the uncapped idle probability ``p_{ii}`` does carry
information about which pairs an optimal clearing leaves unmatched, beyond blood type,
sensitisation, degrees and short cycles. In 200 unseen pools of 50 pairs it reduced the
prediction error (log loss) by **18.6 %**, with a 95 % interval of 16.8 to 20.5 %. The
smallest gain that would count had been set at 1 % in advance.

It is not a shortcut: ``p_{ii}`` takes longer to compute than the clearing itself.

!!! warning "Synthetic pools only"
    This is a result about simulated pools, not about patients. It supports no clinical
    claim, and no priority between patients.

## The question and the design

The [protocol](https://github.com/randsley/PermanentalNetworks.jl/blob/main/dev/plans/exchange-experiment.md)
was committed before any pool was drawn, and later changed only by dated amendments.

* **Pools:** drawn with `saidman_pool` of ExchangeClearing.jl, which follows Saidman et al.
  (2006): 200 for training and 200 for testing at each size.
* **Outcome:** whether `optimal_clearing`, with cycles of at most 3 pairs, leaves the pair
  unmatched. Only pairs on some cycle of at most 3 are analysed: the others can never be
  matched.
* **Comparator:** a logistic regression on patient and donor blood type, sensitisation,
  patient sex, spousal donor, in-degree, out-degree, and the numbers of 2-cycles and
  3-cycles through the pair.
* **Test model:** the same, plus the logit of ``p_{ii}``.
* **Measure:** the percentage by which ``p_{ii}`` lowers the log loss on the test pools.
  The interval comes from resampling whole test pools.
* **Choice of λ:** λ is κ divided by the pool's mean out-degree. κ was chosen by
  cross-validation on the training pools, from 0.3, 1, 3, 10 and 30. It came out as 30.

## Results

**Control.** With ``p_{ii}`` shuffled within each pool, the median gain over 100 shuffles was
0.007 %, and 64 of them were above 0. The control would have been flagged with a median
above 0.1 %, or more than 95 shuffles above 0.

| Comparison | Gain | 95 % interval |
|:--|--:|:--|
| **Primary: 50 pairs, cycles of at most 3** | **18.6 %** | 16.8 to 20.5 |
| Comparator with squares and interactions | 18.6 % | 16.7 to 20.5 |
| Every pool given equal weight | 18.8 % | 16.9 to 20.8 |
| Outcome averaged over 10 random orders of the pairs | 18.2 % | 16.4 to 19.9 |
| Cycles of at most 2 | 7.1 % | 5.9 to 8.2 |
| Cycles of at most 4 | 25.2 % | 23.2 to 27.0 |
| Pools of 25 pairs | 19.1 % | 15.6 to 22.4 |
| Pools of 100 pairs | 14.9 % | 13.6 to 16.2 |

In the primary comparison the log loss fell from 0.355 to 0.289, over 8,928 test pairs.
Two further figures are for reference only. Against pair characteristics alone, without
degrees or cycles, the gain was 26.8 %. At 25 pairs, replacing ``p_{ii}`` by its version with
the same cap as the clearing, at a very large λ, gave 39.3 %. That version nearly equals the
outcome averaged over ties, so it is a ceiling and not evidence.

## What it costs

Mean time per test pool on an Apple M1 with 8 threads, for the chosen κ:

| Pairs | ``p_{ii}`` | Degrees and cycles | Largest standard error of ``p_{ii}`` |
|--:|--:|--:|--:|
| 25 | 0.28 s | 0.00002 s | 0.003 |
| 50 | 8.2 s | 0.0002 s | 0.006 |
| 100 | 39 s | 0.001 s | 0.008 |

At 100 pairs one optimal clearing took about 0.2 s. Anyone who wants to know who is
matched should compute the clearing. The result is consistent with the ensemble reflecting
the competition between pairs across the whole pool, which local counts miss, but the
experiment doesn't test that explanation directly. At 25 pairs most pools were
computed exactly. At 50 and 100 nearly all were sampled, and the standard errors in the
table, the largest over all training and test pools, are those of the sampling.

## Limits

* The comparator is local. The experiment doesn't show that ``p_{ii}`` does better than
  other network-wide measures.
* κ = 30 was the largest value on the grid. A later look at larger values (below) suggests
  that about 100 would have done slightly better.
* The interval holds the fitted models fixed. It leaves out the variation due to which
  training pools were drawn.
* One generator, one set of parameters, and cycles only: no chains, and no real pools.

## Exploratory: how the gain depends on κ

This was looked at after the result above, and doesn't change it. It uses the 200 training
pools of 50 pairs only, with 10-fold cross-validation by pool and a fixed ridge penalty of
10⁻⁴. The intervals come from resampling pools.

| κ | Cross-validated gain | Added by this step | 95 % interval of the step |
|--:|--:|--:|:--|
| 0.3 | 0.0 % | | |
| 1 | 0.1 % | 0.1 | −0.1 to 0.3 |
| 3 | 7.8 % | 7.8 | 6.4 to 9.1 |
| 10 | 15.4 % | 7.6 | 7.0 to 8.3 |
| 30 | 18.6 % | 3.2 | 2.5 to 3.8 |
| 100 | 19.6 % | 1.0 | 0.5 to 1.4 |
| 300 | 19.5 % | 0.0 | −0.3 to 0.2 |
| 1000 | 19.1 % | −0.4 | −0.6 to −0.2 |

The gain levels off at κ of about 100 to 300, about 1 percentage point above κ = 30. As κ
grows, ``p_{ii}`` tends to the share of maximum cycle covers that leave the pair out, so
most of the signal is already in the largest configurations. The slight fall at 1000 also
appears with other folds and other clipping limits. It need not mean that smaller
configurations carry information of their own: by then a fifth of the values are so close
to 0 or 1 that they are clipped. Using another κ for prediction would need confirming on
new pools.

## A fault found during the run

The run was stopped after 85 training pools, before κ was chosen, any test pool computed or
any score looked at. `marginals` had underestimated the cost of exact computation, so
that a few pools would have taken weeks. The function was corrected, and those pools
were then sampled like the others. The finished pools were kept, after three of them had
been recomputed with identical results. One, which had taken 6.7 hours, keeps its exact values. The
protocol's last amendment gives the details.

## Data and code

The code is in
[`experiments/exchange`](https://github.com/randsley/PermanentalNetworks.jl/tree/main/experiments/exchange).
Its `results` folder holds one row per pair and per pool, with the seeds, settings and
package revisions, under `2026-12-28-main`. The table above is in
`2026-12-28-main-summary.csv`.

Saidman SL, Roth AE, Sönmez T, Ünver MU, Delmonico FL (2006). Increasing the opportunity of
live kidney donation by matching for two- and three-way exchanges. *Transplantation*
81(5):773–782. [doi:10.1097/01.tp.0000195775.77081.25](https://doi.org/10.1097/01.tp.0000195775.77081.25)
