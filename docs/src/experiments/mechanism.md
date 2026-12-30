# What does log Zλ capture about contagion?

[The first contagion experiment](contagion.md) found that ``\log Z_λ / n`` predicts how much of a
network stays infected, beyond 11 established measures. This one asks what that information is.
Most of it is in simpler quantities: the more of them the comparison includes, the less
``\log Z_λ`` adds. Beyond all of them it lowered the squared error of prediction by **1.2 %**, with
a 95 % interval of −0.2 to 2.5 %. By the rule fixed in advance, a gain is **not established**.

That is not evidence of no gain. A true gain of 1 % would have been found in only 45 % of
repeats, and the interval allows gains of up to about 2.5 %. The first experiment's verdict stands.

!!! warning "Simulated contagion only"
    This is a result about a simple model of contagion on synthetic networks. It supports no
    claim about real epidemics, or about the spread of beliefs or behaviour.

## The question and the design

The [protocol](https://github.com/randsley/PermanentalNetworks.jl/blob/main/dev/plans/contagion-mechanism.md)
was committed before any network of this experiment was drawn. It was amended once, before the pilot.

The four families of networks, the model of contagion and the outcome are those of the
[first experiment](contagion.md), with new seeds and these differences:

* **Numbers:** 1,200 matched sets of 50 vertices for training and 800 for testing, 5 networks each.
  At 100 vertices, 400 and 800 sets.
* **Infection rate:** s / (spectral radius of the base network), with s drawn between 1.5 and 4 for each set.
* **λ:** 3 / (mean degree of the base network), as the first experiment had chosen.

Each comparator contains the one before it:

| | Adds |
|:--|:--|
| C₁ | the 11 measures, and their products with s, λ and the infection rate |
| C₂ | numbers of directed cycles of lengths 2 to 6 |
| C₃ | closed walks: traces of A⁴ to A⁶ |
| C₄ | second eigenvalue, and localisation and overlap of the leading eigenvectors |
| C₅ | pairs of cycles that share a vertex, and how unevenly cycles spread over vertices |

Two questions were fixed, in this order:

1. Does ``\log Z_λ / n`` add to C₅? A gain counts if its interval is above 0 and the estimate is
   at least 1 %.
2. Only if it does: does it also add to C₅ together with its Bethe approximation, which is much
   cheaper to compute?

## Results

**Control.** With ``\log Z_λ / n`` shuffled within each set, the median gain over 100 shuffles was
−0.07 % for question 1 and −0.08 % for question 2, with 30 and 31 of them above 0. Neither was flagged.

| Comparison | Gain | 95 % interval | Verdict |
|:--|--:|:--|:--|
| **Question 1: added to C₅** | **1.2 %** | −0.2 to 2.5 | not established |
| Question 2: added to C₅ and Bethe | −0.2 % | −0.8 to 0.3 | not decided, because question 1 failed |

C₅ explains 91.5 % of the variance within sets.

### Where the information goes

| Comparator | Gain from ``\log Z_λ / n`` | 95 % interval |
|:--|--:|:--|
| C₁ | 11.7 % | 8.5 to 14.7 |
| C₂ | 6.2 % | 4.2 to 8.2 |
| C₃ | 6.1 % | 4.1 to 8.1 |
| C₄ | 3.8 % | 1.8 to 5.8 |
| C₅ | 1.2 % | −0.2 to 2.5 |

Cycle counts make the largest difference. The size of each step depends on the order in which the
measures were added, so the steps don't rank the explanations.

### Secondary results

These don't bear on the verdict. There are many of them, and no correction was made for that.

| Comparison | Gain | 95 % interval |
|:--|--:|:--|
| 100 vertices, question 1 | 1.8 % | 0.6 to 3.0 |
| 100 vertices, question 2 | −0.4 % | −1.9 to 0.6 |
| Bethe approximation added to C₅ | 2.1 % | 0.5 to 3.6 |
| Configuration entropy added to C₅ | 1.2 % | 0.3 to 2.1 |
| Occupancy added to C₅ | 0.7 % | −0.1 to 1.6 |
| ``\log \lvert\det(I + λA)\rvert`` added to C₅ | −0.2 % | −1.0 to 0.5 |
| ``\log Z_λ / n`` added to C₅ and that determinant | 1.1 % | −0.2 to 2.4 |
| Boosted trees in place of ridge regression, question 1 | −2.3 % | −6.0 to 1.2 |
| Weakest third of infection strengths, question 1 | 2.1 % | 0.2 to 4.0 |
| Middle third, question 1 | −0.6 % | −3.1 to 1.9 |
| Strongest third, question 1 | 0.2 % | −1.5 to 1.9 |
| Prevalence itself, on the base networks | 0.1 % | −2.1 to 2.1 |

* **A small gain may remain.** The results at 100 vertices, and for the Bethe value and the entropy, point
  that way. The design's error rates were not checked at 100 vertices. Settling it would take a new experiment.
* **No sign that the permanent itself is needed.** At neither size did ``\log Z_λ / n`` show a gain once
  the Bethe value was included.

## Limits

* "Beyond C₅" means beyond these measures. C₅ stops at cycles of length 6 and at pairs of cycles.
* The results are about differences *within* matched sets, except for the last row of the table above.
* The experiment shows which quantities share information, not what causes infection to persist.
* The intervals hold the fitted models fixed. They leave out the variation due to which training
  sets were drawn.
* Four training sets and two test sets were left out of the two rows with the determinant, because
  ``I + λA`` was singular for some of their networks.
* One model of contagion, four families of random networks, two sizes, and one rule for λ.

## Data and code

The code is in
[`experiments/mechanism`](https://github.com/randsley/PermanentalNetworks.jl/tree/main/experiments/mechanism).
Its `results` folder holds one row per network, with the seeds, under `2026-12-29-main`; the package
revisions are in `2026-12-29-main.txt` and the settings in `settings.jl`. The gains above are in `2026-12-29-main-summary.csv`,
and the planted effects in `2026-12-29-planted.csv`.
