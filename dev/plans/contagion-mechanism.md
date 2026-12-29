# Protocol: what does log Zλ capture? (contagion mechanism experiment)

*Approved by the author on 29 December 2026, before any network of this experiment was drawn. Later
changes are recorded as dated amendments at the end, never by editing the text above them.*

**Question.** `log Zλ / n` predicted SIS prevalence beyond 11 established measures. Is that because
of longer cycles, closed walks, spectral structure, or competition between cycles for vertices? And
does it need the exact permanent, or does its Bethe approximation do as well?

**The first experiment stands.** Its verdict is not reopened, whatever this one shows.

## What is already known (exploratory, first experiment's training sets only)
From `experiments/contagion/explore_mechanism.jl`, cross-validated gains of `log Zλ / n`:
- 28.5% over the 11 measures; 18.9% once they may interact with λ and the infection rate.
- 9% to 13% over richer sets of cycle counts, or of traces and localisation.
- **0.7% once the Bethe value is included.**

These figures chose the questions and the margin below. They are not evidence for the answers.

## Why these comparators
Write `c_k` for the number of directed cycles of length k, and `o₂₂` for the pairs of 2-cycles
sharing a vertex. For a 0/1 network without loops:

`log Zλ = c₂λ² + c₃λ³ + (c₄ − c₂/2 − o₂₂)λ⁴ + …`

Mutual exclusion thus enters as a penalty for overlap, first at λ⁴. At the λ used here (about 0.7)
the series cannot be cut short, so its terms serve as predictors, not as an approximation.

## Data, fixed before any results
- **Networks:** the first experiment's four families, sizes and matched sets of 5 null draws, on new seeds.
- **Numbers:** 800 training and 800 test sets of 50 vertices; more if the power check requires it.
- **Infection strength:** s drawn uniformly from 1.5 to 4 for each set, with β = s / (spectral
  radius of the base network). Below 1.5 almost every run dies out.
- **Contagion and outcome:** as before: every vertex infected at time 0, 5,000 runs, unconditional mean prevalence from time 25 to 50.
- **λ:** κ = 3, fixed from the first experiment; λ = κ / (mean degree of the base network).

## Comparators, each containing the one before
Every predictor is centred on its set's mean. **Regime terms** are its products with s, λ and β,
which are constant within a set and so carry no information by themselves.

| | Adds | Asks |
|:--|:--|:--|
| C₁ | the 11 measures, with regime terms | is the gain a matter of scaling? |
| C₂ | cycle counts of lengths 2 to 6, as counts and logarithms, with regime terms | is it longer cycles? |
| C₃ | traces of A⁴ to A⁶, likewise | do closed walks suffice? |
| C₄ | second eigenvalue modulus; localisation of the left and right leading eigenvectors, and their overlap | is it richer spectral structure? |
| C₅ | pairs of cycles sharing a vertex (lengths 2+2, 2+3, 2+4, 3+3); how unevenly cycles spread over vertices | is it competition for vertices? |

A test model adds `log Zλ / n` and its regime terms. Models are ridge regressions as before, with one
penalty for the 11 measures and one for all other comparator terms, both tuned by cross-validation over
training sets. That keeps a long list of weak predictors from handicapping the comparator.

## Decisions: two questions, in this order
Δ is the percentage fall in test mean squared error, with a 95% interval from a paired bootstrap over sets.

1. **Does `log Zλ` add to C₅?** The first experiment's tiers: not established (interval includes 0);
   below the minimum (Δ under 1%); supported (Δ at least 1%); strong (Δ at least 2%, lower bound above 1%).
2. **Only if 1 is supported or strong: does exact `log Zλ` add to C₅ plus the Bethe value?** The Bethe
   value comes with its own regime terms.
   - **Practically equivalent:** the whole interval is below 2%.
   - **The exact value adds something:** the whole interval is above 1%.
   - **Otherwise:** inconclusive.
   - If both hold (an interval inside 1% to 2%), it is reported as a small gain, not as equivalence.

**Why 2% and not 1%.** With a true gain near the exploratory 0.7%, showing it is below 1% would take
roughly 9,000 test sets. A 2% margin needs about 800, and matches the earlier threshold for "strong".

## How each outcome will be read
- **1 fails:** the information is recoverable from cycle counts, spectrum and overlaps. That is a useful finding, and is published.
- **1 holds, 2 equivalent:** `log Zλ` carries extra information, and a polynomial-time approximation
  delivers it. No claim that the exact permanent is needed.
- **1 holds, the exact value adds something:** evidence for information beyond local message passing.
- In no case does it show that `log Zλ` is irreducible to *every* other invariant, or a causal mechanism.

## Secondary analyses, reported whatever they show
- **The ladder:** the gain of `log Zλ` over each of C₁ to C₅, and of each step over the last.
- **Which observable:** occupancy, configuration entropy and `log Zλ / n`, each alone added to C₅.
- **Signs:** `log |det(I + λA)|`, which sums over the same configurations with signs.
- **Regime:** Δ in thirds of s.
- **Flexible model:** gradient-boosted trees with and without `log Zλ`, in case ridge misses nonlinearity.
- **100 vertices:** both decisions repeated on 400 training and 800 test sets.
- **Absolute prevalence:** uncentred prediction on the unmatched base networks, with s as a predictor.
  Always reported apart from the within-set results, because it answers a different question.

## Safeguards, outputs saved
- **Planted effects, before any new contagion:** true gains of 0, 0.5, 1, 2 and 5% for each decision.
  Required: a 2% gain in question 1 found in at least 80% of repeats, and equivalence declared in at least 80%
  when the true gain in question 2 is 0.7%. Otherwise add sets.
- **False claims:** with a true gain of 2% in question 2, equivalence may be declared in at most 5% of repeats.
- **Shuffled controls:** `log Zλ` permuted within sets, for each decision, read first; flagged as before.
- **Counts checked:** cycle and overlap counts against enumeration on small networks, and the λ⁴ formula above against exact coefficients.
- **Bethe:** its convergence is recorded for every network; any failure stops the analysis.
- **Pilot:** 20 sets for time and noise only.

## Steps
1. Commit and push this protocol before any new network is drawn.
2. Write the code and tests, and run the planted effects.
3. Pilot, then any dated amendment.
4. Main run, resumable: training sets, then test sets, then 100 vertices.
5. Analyse, controls first, and publish a docs page whatever it shows.

## Limits known now
One contagion model, synthetic networks, two sizes, κ fixed at 3. The comparators stop at cycles of length 6
and at pairs of cycles, so "beyond C₅" means beyond these, not beyond every statistic of cycles.

## Amendments

### 29 December 2026, before the pilot: more training sets, a change to the model, and settings left open

No contagion had been simulated on any network of this experiment. The figures are in
`experiments/mechanism/results/2026-12-29-planted.csv`.

- **More sets.** With 800 training and 800 test sets, a true gain of 2% in question 1 was found in 75% of
  600 repeats (80% required), and a true gain of 2% in question 2 was wrongly called equivalent in 6.0%
  (at most 5% allowed). The main run uses **1,200 training and 800 test sets** of 50 vertices. The size was
  chosen from 600 repeats and checked on new draws, 1,000 repeats each:

  | Requirement | Limit | Found |
  |:--|--:|--:|
  | question 1, true gain 2%: found | at least 80% | 85.1% |
  | question 2, true gain 0.7%: called equivalent | at least 80% | 94.4% |
  | question 2, true gain 2%: called equivalent | at most 5% | 4.5% |

  The last has a standard error of 0.7 points, so it is at the limit, not clearly below it.
- **The tested quantity enters as its remainder:** less what the comparator predicts of it by least squares on the
  training sets. With the comparator's terms this spans the same models. Entered as it is, `log Zλ / n` is so
  nearly a combination of them that ridge regression suppressed the rest. In a first check of 8 repeats, true
  gains of 2% were estimated at 1.2% and 1.7%, and half the repeats in question 2 called them equivalent.
- **What to expect.** A true gain of 1% in question 1 is supported in only 45% of repeats. A true gain of 2% in
  question 2 is inconclusive in 55%. With no true gain the estimate averages −0.1%.
- **Noise in these checks** is resampled, set by set, from what the first experiment's measures and `log Zλ`
  left unexplained on its training sets. Sets differ widely in it, which costs power.

Settings the protocol left open:

- **Penalties:** regime terms share the penalty of their column. The tested quantity and the Bethe value share
  that of the 11 measures.
- **C₅:** the pairs enter as counts and logarithms. Unevenness is the squared coefficient of variation, over
  vertices, of the number of cycles through each, for each length from 2 to 6.
- **Occupancy and entropy** are sampled, with 8 runs of 2,000, at 50 vertices only.
- **`log |det(I + λA)|`** is undefined where the matrix is singular. Such sets are left out of the analyses that
  use it, and counted.
- **Boosted trees:** depth 4, rate 0.05, at most 400 trees, the number tuned on training sets.
- **100 vertices:** 400 training sets, as planned. The error rates above were not checked there.
