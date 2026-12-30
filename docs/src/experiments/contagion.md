# Does log Zλ predict how far contagion persists?

On synthetic directed networks, ``\log Z_λ / n`` does carry information about how much of a
network stays infected, beyond 11 established measures that include the spectral radius. On
4,000 unseen networks of 50 vertices it reduced the squared error of prediction by
**30.4 %**, with a 95 % interval of 27.5 to 33.3 %. The smallest gain that would count had
been set at 1 % in advance.

The established measures already do most of the work. They explain 90.6 % of the variance
between comparable networks, and adding ``\log Z_λ / n`` raises that to 93.5 %. The 30 % is a
share of the error they leave.

!!! warning "Simulated contagion only"
    This is a result about a simple model of contagion on synthetic networks. It supports no
    claim about real epidemics, or about the spread of beliefs or behaviour.

## The question and the design

In a model with reinfection, infection persists by returning to vertices it has left, so
directed cycles matter. ``Z_λ`` counts sets of cycles that share no vertex, a constraint the
contagion doesn't have. The experiment therefore asks whether the two share structural
information. It doesn't test an identity between them.

The [protocol](https://github.com/randsley/PermanentalNetworks.jl/blob/main/dev/plans/contagion-tests.md)
was committed before any contagion was simulated, and later changed only by dated amendments.

* **Networks:** base networks from four families (even degrees, heavy-tailed degrees,
  communities, small worlds), with a mean degree of 3 to 6. For each one, 5 networks are drawn
  from `reciprocal_null`, which keeps its degrees and reciprocity on average. These 5 form a
  matched set. There are 400 sets for training and 800 for testing.
* **Contagion:** each infected vertex recovers at rate 1 and infects along each out-edge at
  rate 2 / (spectral radius of the base network). This is the SIS model in continuous time.
  Every vertex starts infected, and each network has 5,000 runs.
* **Outcome:** the mean share of vertices infected between times 25 and 50. A run that has
  died out counts as 0.
* **Comparator:** a ridge linear regression on edges, reciprocated pairs, directed triangles,
  the variances of in- and out-degree and their covariance, vertices with no in-edge or no
  out-edge, clustering, community assortativity, the largest strongly connected component, and
  the spectral radius.
* **Test model:** the same, plus ``\log Z_λ / n``.
* **Measure:** the percentage by which ``\log Z_λ / n`` lowers the mean squared error on the
  test sets. Every quantity is centred on its set's mean, so differences between sets cannot
  help. The interval comes from resampling whole test sets.
* **Choice of λ:** λ is κ divided by the mean degree of the base network. κ was chosen by
  cross-validation on the training sets, from 1, 3, 10, 30 and 100. It came out as 3.

Before the run, effects of known size were planted in simulated outcomes. With the noise
measured in a pilot, a true gain of 2 % had its interval above 0 in 94 % of 400 repeats, and a
gain of 1 % in 71 %.

## Results

**Control.** With ``\log Z_λ / n`` shuffled within each set, the median gain over 100 shuffles
was −0.04 %, and 21 of them were above 0. The control would have been flagged with a median
above 0.1 %, or more than 95 shuffles above 0.

| Comparison | Gain | 95 % interval |
|:--|--:|:--|
| **Primary: 50 vertices, all 11 measures** | **30.4 %** | 27.5 to 33.3 |
| Spectral radius left out of both models | 27.9 % | 25.1 to 30.6 |
| Comparator with squares and interactions | 31.8 % | 28.7 to 34.8 |
| 100 vertices | 26.1 % | 23.2 to 28.7 |
| 10 % of vertices infected at the start | 27.5 % | 24.3 to 30.6 |
| Infection rate 4 / (spectral radius) | 13.7 % | 11.1 to 16.3 |
| Infection rate 1.25 / (spectral radius) | −0.2 % | −0.3 to −0.1 |
| Outcome: share of runs that die out | 22.9 % | 20.3 to 25.4 |
| Outcome: share infected in surviving runs | 19.1 % | 16.2 to 21.9 |
| Base networks, relative to their 5 draws | 13.9 % | 7.6 to 20.6 |

* **In other units,** the primary gain is a fall of 16.6 % in root mean squared error. The
  share of pairs within a set put in the right order rises only from 93.4 % to 94.2 %.
* **The spectral radius doesn't replace it.** The gain is about the same whether or not both
  models contain the spectral radius.
* **No gain for weak contagion.** At a rate of 1.25 / (spectral radius), 97 % of runs die out by
  time 50. The interval lies just below 0. The planted effects show that this happens in about 17 % of
  repeats when there is no true gain, because a useless predictor adds fitting error. The
  protocol reads it as no gain found, not as harm.
* **By family,** for description only, with the models fitted on all four: even degrees 38 %,
  communities 35 %, small worlds 24 %, heavy-tailed degrees 19 %.

## What it costs

Mean time per test network on an Apple M1 with 8 threads, for the chosen κ:

| Vertices | ``\log Z_λ / n`` | The 11 measures | Largest standard error of ``\log Z_λ / n`` |
|--:|--:|--:|--:|
| 50 | 0.61 s | 0.0008 s | 0.001 |
| 100 | 1.4 s | 0.003 s | 0.004 |

It is no shortcut. Simulating the contagion itself, with 5,000 runs at one infection rate, took
about 0.3 s per network at either size. Anyone who wants the prevalence in this model should
simulate it.

At 50 vertices 763 of the 4,000 test networks were computed exactly, and at 100 vertices 8.
The rest were wholly or partly sampled. Noise is negligible beside the differences between
networks of a set: at both sizes it is below 0.04 % of their variance for the outcome, and
below 0.003 % for ``\log Z_λ / n``.

## Limits

* The result is about differences *within* matched sets: which of several networks, alike in
  degrees and reciprocity, keeps more vertices infected. It doesn't show how well
  ``\log Z_λ / n`` predicts the prevalence itself on arbitrary networks.
* ``\log Z_λ / n`` is scaled to each base network through λ, and the 11 measures are not. A
  later, exploratory look at the training sets
  ([`explore_mechanism.jl`](https://github.com/randsley/PermanentalNetworks.jl/blob/main/experiments/contagion/explore_mechanism.jl))
  suggests that this accounts for about a third of the gain: it fell from 28.5 % to 18.9 % once
  the measures could interact with λ and the infection rate.
* The comparator counts cycles of 2 and 3 only. The experiment doesn't show that
  ``\log Z_λ`` does better than counts of longer cycles or closed walks, or than other
  network-wide measures. [A second experiment](mechanism.md) tested this: beyond those counts,
  walks, spectral measures and overlaps of cycles, a gain was not established.
* It shows shared information, not the mechanism behind it.
* The interval holds the fitted models fixed. It leaves out the variation due to which
  training sets were drawn.
* One model of contagion, four families of random networks, and two sizes. The networks don't
  change with time.

## Data and code

The code is in
[`experiments/contagion`](https://github.com/randsley/PermanentalNetworks.jl/tree/main/experiments/contagion).
Its `results` folder holds one row per network, with the seeds, settings and package
revisions, under `2026-12-29-main`. The results table above is in `2026-12-29-main-summary.csv`, and
the planted effects are in `2026-12-29-planted-noise.csv`.
