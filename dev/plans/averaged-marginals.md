# Protocol: is the average of Bethe and corrected Sinkhorn a safer default?

*Approved by the author on 30 December 2026, before any matrix of the new kinds below was drawn. Later
changes are recorded as dated amendments at the end, never by editing the text above them.*

**Question.** When exact probabilities P are out of reach, the package falls back on Bethe. Would
`A = (Bethe + corrected Sinkhorn) / 2` be safer, without being less accurate on typical matrices?

## Why the average, and not corrected Sinkhorn
Exploratory, on the five kinds of matrices of the [assignment study](assignment-marginals.md), after its
results were seen. At n = 20 (100 matrices each, new seeds), mean error T, and share with T > 0.1:

| Family | Bethe | Corrected Sinkhorn | Average |
|:--|--:|--:|--:|
| Gaussian | 0.025, 4 % | 0.052, 10 % | 0.023, 0 % |
| Points | 0.040, 8 % | 0.032, 1 % | 0.026, 0 % |
| Clusters | 0.023, 0 % | 0.013, 0 % | 0.014, 0 % |
| Sparse | 0.031, 5 % | 0.062, 19 % | 0.028, 0 % |
| Near 4-cycles | 0.133, 57 % | 0.044, 12 % | 0.081, 37 % |

- **Corrected Sinkhorn alone is not a good default.** From n = 8 to 20, Bethe improves on Gaussian and
  sparse matrices and corrected Sinkhorn does not. At n = 20 its error is twice Bethe's there.
- **The average had a lower mean error than Bethe in all 20 combinations** of family and size (8 to 20).
- **This chose the candidate. It is not evidence for the answer**, which needs new kinds of matrices.
- **The main risk is large n.** Bethe's lead over corrected Sinkhorn grows with n on two families, so the
  average may lose to Bethe beyond n = 20. Decision 3 tests this.

Known without a test: T(A) is never above the mean of the two methods' T, and A keeps unit row and column sums.
The weight ½ is fixed. It will not be tuned.

## Matrices, all of new kinds
| Family | Definition | n |
|:--|:--|:--|
| Networks | I + λA, the package's own use: random directed networks, mean degree 2 to 6, a share 0 to 1 of links reciprocated, half with log-normal weights; λ log-uniform from 0.1 to 10 | 10, 20 |
| Heavy tails | log weights from Student's t with 3 degrees of freedom | 10, 20 |
| Tracking | targets against detections in a plane, with missed detections and false alarms, as the usual square matrix with dummy rows and columns | 10, 20 |
| Bands | normal log weights where abs(i − j) ≤ 4, zero elsewhere | 20, 100 |

- **Temperature:** as in the assignment study, spread evenly over the entropy range, except for networks,
  where λ plays that part.
- **Numbers:** 1,000 matrices per family and size, with new seeds.
- **Exact P:** the existing dynamic programme to n = 20; for bands, one over the columns still open, at any n.
- **Deciding cells:** the four families at n = 20. Bands at n = 100 have their own decision. n = 10 is descriptive.

## Decisions
T is the total variation distance to P, averaged over rows. Differences are paired by matrix, with 95 %
bootstrap intervals (one-sided bounds where stated).

1. **Safer?** Over the four cells, equally weighted, the share of matrices with T > 0.1 is at most half
   Bethe's, and the interval of the difference is below 0. Fewer than 50 such matrices for Bethe in all:
   not testable.
2. **No price?** In *every* one of the four cells, the one-sided 95 % upper bound of mean T(A) − T(Bethe) is
   at most 0.005.
3. **Still so at n = 100?** On the bands at n = 100, the same bound is at most 0.005, and the share with
   T > 0.1 is not higher than Bethe's.

All three are reported whatever the others show.

| Result | What we do |
|:--|:--|
| 1, 2 and 3 pass | propose the average as the default approximation for marginals |
| 1 and 2 pass, 3 fails | offer it as an option, documented for n up to about 20 |
| only 1 passes | offer it as an option for avoiding large errors, with its price stated |
| 1 fails or is not testable | no change to the package; publish the result |

Changing the package needs the author's separate approval. Bethe's value of log Z and its certified bracket
are not affected in any case.

**Descriptive, no verdict:** corrected Sinkhorn alone, halfway and Sinkhorn; excess log loss, log error and
calibration; results by third of the entropy range; growth from n = 10 to 20 to 100; time per matrix.

## Checks before the main run
- The band programme agrees with the existing exact one at n ≤ 16, and with enumeration at n ≤ 7.
- P has unit row and column sums at every size, and on networks agrees with the package's exact marginals.
- **Control:** with the labels "Bethe" and "average" swapped at random within matrices, decision 1 must not
  pass, and the mean difference must be near 0.
- **Prior art:** a literature search for averages of Bethe and Sinkhorn-type marginals. If it has been done, it
  is cited and nothing is claimed.
- **Pilot:** 20 matrices per family and size on separate seeds, for time, failures and Bethe's count of T > 0.1
  only. No error of the average or of corrected Sinkhorn is looked at.
- A method that fails on over 2 % of a cell's matrices gets no verdict there, and a decision that needs that
  cell cannot pass. Failures are counted and reported.

## Limits
Every matrix is synthetic. Beyond n = 20 only bands are tested, and they are a special structure. The
marks 0.1, one half and 0.005 are judgements, chosen with the exploratory results above in view.
