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

The revisions are read before the run starts: for a package tracked by path, its commit
and whether the checkout was clean (a `DIRTY` run is not identified by its commit);
otherwise the version, its origin and its git tree hash. Commit first, then run, for
results that are to be kept.

`results/2026-12-14-ef6b1a4e` predates this and its recorded revisions are wrong or
incomplete: it ran on uncommitted code on top of `eb84f0e`, committed minutes later with
the results as `89e88f5`, and with an unrecorded development revision of
MatrixPermanents.jl, given only as `0.2.0`.

`results/2026-12-27-2f06bd6e` ran while other Julia processes were using about 2.5 of the
machine's 8 cores: its accuracy columns are sound, its times are not to be compared.
