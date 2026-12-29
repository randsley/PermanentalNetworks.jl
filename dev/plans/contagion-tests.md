# Protocol: contagion experiment

*Approved by the author on 29 December 2026, before any contagion was simulated. Later changes are
recorded as dated amendments at the end, never by editing the text above them.*

**Question.** Among directed networks with the same expected degrees and reciprocity, does `log Zλ / n` predict how much of the network stays infected, beyond 11 established measures?

**Why it might, or might not.** With reinfection, infection persists through recurrent paths, so cycles matter. But `Zλ` counts *vertex-disjoint* cycles and SIS has no such constraint: this tests for shared structural information, not a mathematical equivalence. The spectral radius may already hold that information, so a negative result is plausible.

## Data, fixed before any results
- **Base networks:** synthetic, 50 vertices, four families in equal numbers: even degrees, heavy-tailed degrees, planted communities, directed small worlds. Mean degree (3 to 6) and reciprocity (0 to 0.6) drawn at random.
- **Matched sets:** 5 draws from `reciprocal_null` fitted to each base network. Base networks are left out, because the null keeps degrees only on average.
- **Numbers:** 600 sets, 3,000 networks: 200 sets to train, 400 to test, with separate seeds.
- **The set is the unit throughout:** splitting, cross-validation, permutation and bootstrap never divide one.

## Contagion, fixed in advance
- **Model:** continuous-time SIS, simulated exactly. Recovery rate 1; infection rate per edge β = 2 / (spectral radius of the base network), the same for the whole set.
- **Start:** every vertex infected. **Burn-in:** times 0 to 25. **Observation:** times 25 to 50.
- **Replicates:** 200 independent runs per network. The pilot can change this only by a dated amendment.
- **Primary outcome:** unconditional mean prevalence over the observation window. A run that dies out counts as 0 from then on, so extinction is part of what is predicted.
- **Also saved, secondary:** the share of runs extinct by time 50, and mean prevalence in runs that survive to then (a finite-time stand-in for quasi-stationary prevalence).

## Models
- **Centring:** every quantity is centred on its set's mean, so the primary score is already a within-set score. Differences between sets cannot help.
- **B₂ (primary comparator), 11 measures:** edges, reciprocated pairs, directed triangles, in-degree variance, out-degree variance, their covariance, vertices with no in-edge or no out-edge, clustering, community assortativity, largest strongly connected component, and spectral radius.
- **B₁:** the ten without the spectral radius. **P₁** = B₁ + `log Zλ / n`. **P₂** = B₂ + `log Zλ / n`.
- **Fitting:** ridge linear regression, standardised from training data only, penalties tuned by cross-validation over sets.
- **λ:** κ / (mean degree of the base network), κ from 1, 3, 10, 30, 100, chosen for P₂ on training sets only, then frozen for every analysis.
- Temporal reachability doesn't apply to static networks, and time-respecting contagion stays out of scope.

## Decision rule: P₂ against B₂ only
- **Measure:** Δ = 100 (E_B − E_P) / E_B, with E the mean squared error on test sets; 95% interval from a paired bootstrap over sets. The matching fall in RMSE is reported beside it (1% in MSE is 0.50%, 2% is 1.01%).
- **Not established:** the interval includes 0. Wholly below 0: `log Zλ` made prediction worse.
- **Detectable but below the minimum:** the interval is above 0 but Δ is under 1%.
- **Supported:** the interval is above 0 and Δ is at least 1%.
- **Strong:** Δ is at least 2% and the lower bound exceeds 1%.

## Mandatory safeguards, outputs saved
- **Planted effects:** before any real outcome is analysed, run the pipeline on simulated outcomes with true gains of 0, 0.5, 1, 2 and 5%, many times each. Report bias, interval coverage, and how often each tier is reached. If a 2% gain has its interval above 0 in fewer than 80% of repeats, add sets before the main run.
- **Shuffled control:** 100 permutations of `log Zλ` within sets, refitting each time. Flagged if more than 95 gain or the median gain exceeds 0.1%. If flagged, stop and investigate.
- **Outcome noise:** the standard error of each network's prevalence, and the share of within-set variance that is simulation noise.
- **`log Zλ` noise:** the standard error of each estimate, against its within-set spread. Exact and sampled networks are reported separately.
- **Reading a null result:** the planted effects are repeated with the noise the pilot measures. If a 2% gain would then usually be missed, the result is "inconclusive", not "no information".
- **Workload:** the cost of every network is estimated, using the method that will actually run, before the main run starts.

## Secondary analyses, reported whatever they show
- **Spectral ablation:** P₁ against B₁. A gain there but not for P₂ means the spectral radius already holds the information.
- **Within-set ordering:** how often each model ranks two networks of a set correctly.
- **Original networks:** does a base network's excess of `log Zλ / n` over its null draws predict its excess prevalence, beyond the same excesses of B₂?
- **Nonlinear B₂:** squares and pairwise interactions added.
- **Other settings:** β at 1.25 and 4 / (spectral radius); 100 vertices; a start with 10% infected.
- **By family:** Δ in each of the four, descriptive only. **Cost:** time per network for `log Zλ` and for B₂.
- SIR is a possible later comparison, not part of this experiment.

## Steps
1. Commit and push this protocol (`dev/plans/contagion-tests.md`) before any contagion is simulated.
2. Build `experiments/contagion/`, reusing the exchange experiment's statistics. Check the simulator against exact results on tiny networks, and run the planted effects.
3. Pilot 5 sets per family on separate seeds, for time and noise only. No model comparison is looked at; changes are dated amendments.
4. Repeat the planted effects with the measured noise, and estimate the full workload.
5. Main run in two stages: every κ on training sets, then only the chosen κ on test sets. It saves as it goes and can resume.
6. Publish the result as a docs page, whatever it shows. It covers simulated contagion on synthetic networks, with no claim about real epidemics or beliefs.
