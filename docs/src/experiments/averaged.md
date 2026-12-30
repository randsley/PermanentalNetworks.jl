# A safer default for marginals?

When a matrix is too large for exact marginals, the package offers the [Bethe approximation](../theory.md). The
[assignment study](assignment.md) showed that it is sometimes badly wrong. We tested two replacements on four new
kinds of matrices.

**Both are safer than Bethe, at no price in mean error.** The simpler one, fractional belief propagation with γ = 0.9,
was also the more accurate, so it is the one the study proposes. From version 0.2.0 it is `marginals(A; λ, method = :fractional)`,
and `:auto` uses it when it may not sample.

!!! warning "Synthetic matrices only"
    Every matrix here was generated. Beyond n = 20 only banded matrices were tested.

## The candidates

* **The average** of Bethe's marginals and those of corrected Sinkhorn, which differentiates
  [McCullagh's determinant formula](https://arxiv.org/abs/1205.5723) for the permanent.
* **Fractional belief propagation, γ = 0.9.** Its marginals β have unit row and column sums and satisfy
  β(1 − β)^γ ∝ W, up to row and column factors. γ = 0 is Sinkhorn scaling and γ = 1 is Bethe.

The second is not new. [Chertkov and Yedidia (2013)](https://www.jmlr.org/papers/v14/chertkov13a.html) studied the family for the
permanent, [Williams (2014)](https://doi.org/10.1109/ssp.2014.6884613) reported better marginals (we could read only the
abstract), and [Williams and Lau (2018)](https://doi.org/10.1109/tsp.2018.2802460) used γ = 0.55 for tracking. We found no earlier
use of the average, but the search was not exhaustive.

Both were chosen from exploratory results on the matrices of the assignment study. The value 0.9 was the best of the four
tried there (0.5, 0.6, 0.75 and 0.9), and need not be the best possible.

## The design

The [protocol](https://github.com/randsley/PermanentalNetworks.jl/blob/main/dev/plans/averaged-marginals.md) was committed before
any of the new matrices was drawn. It was amended twice before the main run: to add γ = 0.9 as a candidate, and to
replace a solver for Bethe that failed on some bands in the pilot.

| Family | Weights | n |
|:--|:--|:--|
| Networks | I + λA for random directed networks, the package's own use | 10, 20 |
| Heavy tails | log weights from Student's t with 3 degrees of freedom | 10, 20 |
| Tracking | targets against detections, with misses and false alarms | 10, 20 |
| Bands | normal log weights within 4 places of the diagonal, zero elsewhere | 20, 100 |

There were 1,000 matrices per family and size, all with exact marginals. **The error, T,** is the total variation distance to
them, averaged over rows. An error is large when T is above 0.1.

## Results

No method failed on any matrix. As a control, the labels of Bethe and each candidate were swapped at random; no advantage
remained.

| Question | Average | γ = 0.9 |
|:--|:--|:--|
| 1. Safer? Large errors at n = 20, against 4.0 % for Bethe (159 of 4,000) | none: **pass** | 1 matrix: **pass** |
| 2. No price? Highest upper bound on the added mean T, over the four families; at most 0.005 allowed | 0.0024: **pass** | 0.0017: **pass** |
| 3. Still so on bands at n = 100? Change in mean T | −0.0054: **pass** | −0.0072: **pass** |

To be preferred, the average also had to have a lower mean T than γ = 0.9 over the four families at n = 20. It was 0.0016 higher
(95 % interval 0.0013 to 0.0019).

Mean T, lowest in bold:

| Family | Bethe | Average | γ = 0.9 |
|:--|--:|--:|--:|
| Networks, n = 20 | 0.0428 | **0.0335** | 0.0337 |
| Heavy tails, n = 20 | 0.0197 | 0.0192 | **0.0139** |
| Tracking, n = 20 | **0.0089** | 0.0110 | 0.0104 |
| Bands, n = 20 | 0.0493 | 0.0346 | **0.0339** |
| Bands, n = 100 | 0.0453 | 0.0398 | **0.0380** |

### Without a verdict

* **Bethe is still the best on tracking at n = 20,** by about 0.0015 over γ = 0.9.
* **The gain is where the marginals are concentrated.** In the third of the matrices with the highest entropy, at n = 20 and 100,
  Bethe and γ = 0.9 are within 0.003 of each other, and Bethe is often slightly ahead.
* **The average is better on a log measure.** Its excess log loss was the lower of the two candidates' in every family and size, for
  example 0.008 against 0.019 on networks at n = 20, where Bethe's was 0.287. If small probabilities matter
  most, the average may be the better choice.
* **γ matters.** At n = 20 and 100, γ = 0.75 had a higher mean T than 0.9 in every family, and γ = 0.5 higher still. At n = 100 on bands,
  γ = 0.5 made large errors on 48 % of the matrices.
* **γ = 0.9 took longer than Bethe at n = 20,** about 2.5 to 3.6 times as long in this code, and half as long on bands at n = 100. The times
  are rough: several matrices ran at once.

## Limits

* Large errors were rare for Bethe too: 4.0 % at n = 20, and 1 matrix of 1,000 on bands at n = 100. So safety at
  n = 100 is hardly tested; what question 3 shows there is a lower mean error.
* Earlier work on the permanent found that the best γ moves towards Bethe as n grows. A fixed 0.9 may lose its advantage on
  large matrices.
* On nearly balanced 4-cycles, in the exploratory results, both candidates still made large errors on 37 to 44 % of the matrices
  (Bethe: 57 %).
* This concerns marginals only. Bethe's value of log Z and the certified bracket are a separate matter.

## Data and code

The code is in
[`experiments/averaged`](https://github.com/randsley/PermanentalNetworks.jl/tree/main/experiments/averaged). Its `results` folder
holds one row per matrix, with the seeds, under `2026-12-30-main`; the package revisions are in `2026-12-30-main.txt`, and the
figures above in `2026-12-30-main-report.txt`. The exploratory figures are in the protocol.
