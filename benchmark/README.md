# Benchmarks

`run.jl` times every method of `logpartition`, `marginals` and `matching_partition`
across matrix size, density and λ, and records the error against the exact value where
that can be computed (n ≤ 20; n ≤ 24 for matchings).

```
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark -t auto benchmark/run.jl          # full grid
julia --project=benchmark -t auto benchmark/run.jl quick    # n = 8, 12 only
```

Raw results go to `results/<date>-<host>.csv`, with the machine, Julia version, thread
count and package revisions in the `.txt` file of the same name. Each run is one call
after a warm-up (compilation excluded), so short times are noisy.
