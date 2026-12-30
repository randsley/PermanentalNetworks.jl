# Experiments

## exchange

Does the uncapped `pᵢᵢ` help predict which pairs optimal clearing leaves unmatched? The
protocol, fixed before any run, is `dev/plans/exchange-experiment.md`; the settings it
leaves open are in `exchange/settings.jl`.

```
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments experiments/exchange/test/runtests.jl            # known answers
julia --project=experiments -t auto experiments/exchange/generate.jl pilot   # times and errors only
julia --project=experiments -t auto experiments/exchange/generate.jl main    # committed code only; hours
julia --project=experiments -t auto experiments/exchange/analyse.jl experiments/exchange/results/<date>-main
```

| File | Contents |
|:--|:--|
| `pools.jl` | cycle counts, `pᵢᵢ`, and the outcome under a random relabelling |
| `stats.jl` | ridge logistic regression, cross-validation and bootstrap by pool, permutations |
| `data.jl` | the tables of pairs and pools |
| `analysis.jl` | the protocol's comparisons |
| `kappa.jl`, `analyse_kappa.jl` | exploratory: the gain at larger κ, training pools only |

An interrupted main run goes on with `generate.jl main <date>-main`. After a change of code
it does so only if the new code reproduces saved pools exactly.

The pools are synthetic (Saidman et al. 2006). Nothing here is a clinical result.

## contagion

Does `log Zλ / n` help predict how much of a network stays infected, beyond established
measures? The protocol, fixed before any run, is `dev/plans/contagion-tests.md`; the result
is `docs/src/experiments/contagion.md`.

```
julia --project=experiments -t auto experiments/contagion/test/runtests.jl     # known answers
julia --project=experiments -t auto experiments/contagion/planted.jl bank      # 25 minutes, once
julia --project=experiments -t auto experiments/contagion/planted.jl check     # what the design can detect
julia --project=experiments -t auto experiments/contagion/pilot.jl             # times and noise only
julia --project=experiments -t auto experiments/contagion/generate.jl          # committed code only; hours
julia --project=experiments -t auto experiments/contagion/analyse.jl experiments/contagion/results/<date>-main
```

| File | Contents |
|:--|:--|
| `networks.jl` | the four families, matched sets, the 11 measures, `log Zλ / n` |
| `sis.jl` | exact simulation of SIS, and the exact answer for tiny networks |
| `analysis.jl` | set-centred ridge regression and the decision rule |
| `planted.jl` | recovery of known effects |
| `data.jl`, `run.jl` | the main run: workload estimate, tables, two stages, resuming |
| `report.jl` | the protocol's comparisons |

An interrupted main run goes on with `generate.jl <date>-main`.

`explore_mechanism.jl` is exploratory: which cycle, spectral and approximate quantities absorb
the gain, on the training sets only. It informed the protocol of the next experiment,
`dev/plans/contagion-mechanism.md`.

## mechanism

What does `log Zλ` capture that the first contagion experiment's measures do not: longer cycles,
closed walks, spectral structure, or competition between cycles for vertices? And is its Bethe
approximation enough? The protocol is `dev/plans/contagion-mechanism.md`; the
result is `docs/src/experiments/mechanism.md`.

```
julia --project=experiments -t auto experiments/mechanism/test/runtests.jl     # known answers
julia --project=experiments -t auto experiments/mechanism/planted.jl           # what the design can detect
julia --project=experiments -t auto experiments/mechanism/pilot.jl             # times and noise only
julia --project=experiments -t auto experiments/mechanism/generate.jl          # committed code only; hours
julia --project=experiments -t auto experiments/mechanism/analyse.jl experiments/mechanism/results/<date>-main
```

Networks, simulation and bootstrap are those of `contagion/`.

| File | Contents |
|:--|:--|
| `features.jl` | cycle and overlap counts, traces, spectral shape, Bethe and signed values |
| `models.jl` | the five comparators, ridge with two penalties, the decisions, boosted trees |
| `planted.jl` | error rates of both decisions on known effects |
| `data.jl`, `run.jl` | the main run: tables, order, resuming |
| `report.jl` | the protocol's comparisons, controls first |

## clearing

Would cycle covers help to clear invoices between firms? A feasibility check on real invoices, with
a negative answer: almost all that can be settled is two firms cancelling mutual debts. See
`clearing/README.md`.

## assignment

When can approximate assignment probabilities be trusted? Does a score computed without the exact
answer tell when the Bethe approximation is wrong, on kinds of matrices it was not tuned on? The
protocol is `dev/plans/assignment-marginals.md`. **Result (30 December 2026): no.** The report is
`assignment/results/2026-12-30-main-report.txt`, and the write-up
`docs/src/experiments/assignment.md`.

```
julia --project=experiments -t auto experiments/assignment/test/runtests.jl    # known answers
julia --project=experiments -t auto experiments/assignment/pilot.jl            # time, failures and counts only
julia --project=experiments -t auto experiments/assignment/generate.jl         # committed code only; about an hour
julia --project=experiments -t auto experiments/assignment/analyse.jl experiments/assignment/results/<date>-main
```

| File | Contents |
|:--|:--|
| `families.jl` | the five kinds of matrices, at temperatures that cover the entropy range |
| `exact.jl` | exact marginals to 20 rows, and of matrices of 2 or 3 blocks at any size |
| `bethe.jl` | Bethe marginals by accelerated message passing, certified; `bethe_permanent` as fallback |
| `methods.jl` | Sinkhorn, the halfway method and corrected Sinkhorn |
| `scores.jl` | error measures, and the scores computed without the exact answer |
| `bose.jl` | snapshots of trapped bosons, whose average marginals are known at any size |
| `analysis.jl`, `report.jl` | the predictor, the three decisions, and the report, controls first |
| `explore.jl` | figures chosen after the results were seen; no verdict rests on them |

An interrupted main run goes on with `generate.jl <date>-main`.

## averaged

Is the average of Bethe and corrected Sinkhorn, or fractional belief propagation with γ = 0.9, a safer default than
Bethe for marginals? Tested on four new kinds of matrices. The protocol is `dev/plans/averaged-marginals.md`.
**Result (30 December 2026):** both are safer than Bethe at no price, and the average does not beat γ = 0.9,
so the protocol proposes γ = 0.9. The report is `averaged/results/2026-12-30-main-report.txt`, and the write-up
`docs/src/experiments/averaged.md`.

```
julia --project=experiments -t auto experiments/averaged/test/runtests.jl      # known answers
julia --project=experiments -t auto experiments/averaged/pilot.jl              # time, failures and Bethe's count only
julia --project=experiments -t auto experiments/averaged/generate.jl           # committed code only; under 10 minutes
julia --project=experiments experiments/averaged/analyse.jl experiments/averaged/results/<date>-main
```

| File | Contents |
|:--|:--|
| `families.jl` | networks, heavy tails, tracking and bands |
| `band.jl` | exact marginals of a banded matrix at any size |
| `data.jl` | the seven methods, and one row per matrix |
| `analysis.jl`, `report.jl` | the decisions, and the report, controls first |

Methods, exact marginals to 20 rows and error measures are those of `assignment/`.
