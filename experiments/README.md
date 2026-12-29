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
`dev/plans/contagion-mechanism.md`, which has not been run.

## clearing

Would cycle covers help to clear invoices between firms? A feasibility check on real invoices, with
a negative answer: almost all that can be settled is two firms cancelling mutual debts. See
`clearing/README.md`.
