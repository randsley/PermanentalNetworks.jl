# Flagship experiment: does pᵢᵢ help predict who stays unmatched?

*Protocol, fixed on 27 December 2026 before any pilot or experiment was run. Later changes
are recorded as dated amendments at the end, never by editing the text above them.*

**Question.** On synthetic kidney-exchange pools, does the uncapped pᵢᵢ carry information about which pairs optimal clearing leaves unmatched that local network descriptors do not?

## Data, fixed before any results
- **Pools:** `saidman_pool`, 50 pairs each (primary); 25 and 100 as robustness checks. 200 training and 200 test pools with separate seeds.
- **Outcome:** pair unmatched in `optimal_clearing` with cycles of at most 3. Pairs are randomly relabelled first, so solver ties don't follow pair order.
- **Pairs analysed:** only those on at least one cycle of 3 or fewer. The rest can never be matched, so including them would inflate every score.

## Models
- **A (pair characteristics):** patient and donor blood type, PRA band, patient sex, spousal donor.
- **B (local structure, primary comparator):** A plus in-degree, out-degree, and the number of 2-cycles and 3-cycles through the pair, all as `log1p`.
- **Test model:** B plus logit pᵢᵢ, clipped by a fixed rule set before the run.
- **Fitting:** ridge logistic regression with identical preprocessing. Continuous predictors are standardised from training data only; penalties are tuned by cross-validation grouped by pool.
- **λ:** chosen from a small grid by the same training-only cross-validation, then frozen.
- **Ceiling only:** capped pᵢᵢ at large λ nearly equals the outcome averaged over ties, so it is never evidence.

## Decision rule
- **Measure:** Δ = 100 (L_B − L_test) / L_B, with L the held-out log loss, weighted by pair. The 95% interval comes from a paired bootstrap over whole test pools.
- **Not established:** the interval includes 0. If it lies wholly below 0, pᵢᵢ made prediction worse.
- **Detectable but below the minimum:** the interval is above 0 but Δ is under 1%.
- **Supported:** the interval is above 0 and Δ is at least 1%. **Strong:** the lower bound also exceeds 1%.
- 1% is our prespecified minimum effect of interest, not a universal threshold. Gains over A are descriptive only.

## Control and sensitivity checks, reported whatever they show
- **Shuffled control:** 100 within-pool permutations of pᵢᵢ, refitting each time, give a null distribution of Δ. If it sits systematically above 0, stop and investigate the pipeline before interpreting anything.
- **Nonlinear B:** add squares and pairwise interactions of the continuous predictors to B, then test pᵢᵢ against that.
- **Others:** equal weight per pool; caps of 2 and 4; other pool sizes; repeated relabelling to average over ties.
- **Cost:** time per pool for pᵢᵢ and for B's predictors, and pᵢᵢ sampling error, at 25, 50 and 100 pairs, shown beside the gain.

## Steps
1. Save this protocol as `dev/plans/exchange-experiment.md`, commit and push it before the pilot, so the criterion is dated.
2. Build `experiments/` with its own environment; test the regression, grouped cross-validation, permutations and bootstrap on simulated data with a known answer.
3. Pilot 5 pools on separate seeds for run time and sampling error only, with no predictive scores examined. Any change it forces is recorded as a dated amendment before the main run.
4. Run it once the Mac is idle; save raw per-pair results with seeds, package revisions, parameters and the Saidman citation.
5. Publish the result as a docs page, positive or negative, with no later change to the criterion. It covers synthetic pools only and makes no clinical claim.

## Amendments

### 27 December 2026, before the pilot: settings the protocol left open

No pool of the experiment had been drawn. The values are in
`experiments/exchange/settings.jl`.

- **Seeds:** size × 10⁶ + offset + k, with offset 0 for training, 100,000 for test and
  200,000 for pilot pools.
- **λ:** κ divided by the pool's mean out-degree, so that κ means the same at every size.
  κ is chosen from 0.3, 1, 3, 10 and 30 at 50 pairs and a cap of 3, then used unchanged in
  every other analysis.
- **pᵢᵢ:** exact when the work estimate is within 10⁹ units, else sequential importance
  sampling with 8 runs of 10,000 samples. Clipped to [10⁻⁴, 1 − 10⁻⁴] before the logit.
- **Fitting:** ridge penalties from 10⁻⁶ to 1 in powers of ten; 10 folds. Indicators are
  not standardised.
- **Bootstrap:** 10,000 resamples of the test pools, percentile interval. The fitted models
  are held fixed, so it does not cover the choice of training pools.
- **Shuffled control:** penalties are tuned again for every permutation, κ is not. It is
  flagged if more than 95 of the 100 permutations gain, or if their median gain exceeds 0.1%.
- **Cap of 4:** B also counts the 4-cycles through each pair, so that it sees every feasible
  length. With a cap of 2 it keeps the 3-cycle count.
- **Relabelling:** 10 random orders at 50 pairs, one at 25 and 100. The first is the primary
  outcome.
- **Ceiling:** the capped ensemble at λ = 1000, at 25 pairs only: its exact computation does
  not reach 50.

### 27 December 2026, after the pilot: two changes to the computation

The pilot (`experiments/exchange/results/2026-12-27-pilot*`, 5 pools per size) recorded run
times and sampling errors only; no outcome or predictive score was looked at. As planned
above, the main run would take about 25 hours.

- **Two stages.** All five κ are computed on the 50-pair training pools only. κ is chosen
  from them, and only that κ is computed on the test pools and at the other sizes. The
  analysis is unchanged, and no test pool is drawn before κ is fixed.
- **Exact work limit** raised from 10⁹ to 10¹⁰ units: the one 25-pair pool above the old
  limit takes 0.06 s exactly and about 3 s by sampling.

Known limitation, left as it is: at 50 and 100 pairs κ = 1 has much larger sampling errors
(largest standard error 0.036, against 0.004 for the other κ), which should only count
against choosing it.

### 28 December 2026, during stage 1 of the main run: which pools are computed exactly

The main run was stopped after 85 of the 200 training pools at 50 pairs. No predictive
score had been looked at, κ had not been chosen, and no test pool had been computed. (Two
work estimates, before and after the fix, were made for every pool from its compatibilities
alone.)

- **Cause.** `marginals` compared the work limit with the cost of one permanent, but its
  exact method computes all the permanental minors, which can take many orders of
  magnitude more. Pool 50000082 took 6.7 hours, against about 41 s for a sampled pool, and
  pool 50000086 was unfinished after nearly 5 hours. Raising the limit to 10¹⁰ let in more
  such pools, but the old limit would not have kept them all out.
- **Change.** `marginals` now estimates the work of the minors themselves. The limit stays
  at 10¹⁰, in these units. Pools whose large strongly connected part made them slow are
  sampled, as the others of that size already were. Settings, models, comparisons and the
  decision rule are unchanged.
- **Data kept.** All 85 finished pools are kept. 84 were sampled, by code this change does
  not touch: three of them, recomputed with the new code, came out identical. Pool
  50000082 keeps its exact pᵢᵢ, the same quantity without sampling error; the new code
  would sample it. Compared with it, sampling was within 3 standard errors for 238 of 250
  values, and off by at most 0.0033, except at κ = 1 (at most 0.033), the limitation
  already noted above.
- **Going on with a run.** `generate.jl` now continues a run with other code only if that
  code reproduces the first, middle and last saved primary training pools exactly, and it
  records the new revisions in the run's `.txt` file.
