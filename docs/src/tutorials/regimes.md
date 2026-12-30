# Regimes and uncertainty

Computing a permanent exactly takes time exponential in the size of the largest strongly
connected part of the network. Beyond that size the package estimates, and every result
says how it was obtained and how far to trust it. This tutorial explains how to read
that.

The example is a ring of 14 vertices, each with edges to the vertices 1, 2 and 5 steps
ahead. It is small enough to compare every method with the exact value.

```jldoctest regimes
julia> using PermanentalNetworks

julia> ring(n) = [mod(j - i, n) in (1, 2, 5) ? 1 : 0 for i in 1:n, j in 1:n];

julia> A = ring(14);
```

## Three regimes

| `regime` | When | What you get |
|:--|:--|:--|
| `:exact` | the work fits in `maxwork` | the value, up to rounding |
| `:dominant` | ``λ`` is small: ``μ ≥ 1.25`` | the walk estimator, whose error is controlled |
| `:general` | everything else | sampling or the Bethe approximation, with a certified bracket |

For a zero diagonal ``μ = 1/(λ r(A))``, with ``r(A)`` the smaller of the largest row sum
and the largest column sum. Every row and column of the ring sums to 3:

```jldoctest regimes
julia> regime(A; λ = 0.1)[1], regime(A; λ = 0.1)[2] ≈ 1 / 0.3
(:dominant, true)

julia> regime(A; λ = 1)[1]
:general
```

`regime` reports only dominance. With `method = :auto`, the default, a small network is
computed exactly whatever its dominance:

```jldoctest regimes
julia> exact = logpartition(A; λ = 1);

julia> exact.method, exact.regime
(:exact, :exact)
```

## Two kinds of error, never merged

An estimate carries two separate statements about its error:

* **`loglower` and `logupper`** are a certified bracket: the true ``\log Z_λ`` lies
  inside it, up to rounding. It can be wide.
* **`logstderr`** is a standard error from sampling. It is usually much tighter, but it
  is statistical, and it is only as good as the samples.

Sequential importance sampling (`:sis`) gives both:

```@example regimes
using PermanentalNetworks # hide
ring(n) = [mod(j - i, n) in (1, 2, 5) ? 1 : 0 for i in 1:n, j in 1:n] # hide
A = ring(14) # hide
s = logpartition(A; λ = 1, method = :sis, seed = 1, nsamples = 20_000)
```

```jldoctest regimes
julia> s = logpartition(A; λ = 1, method = :sis, seed = 1, nsamples = 20_000);

julia> s.loglower <= exact.logZ <= s.logupper       # guaranteed
true

julia> abs(s.logZ - exact.logZ) <= 4 * s.logstderr  # expected, not guaranteed
true
```

The Bethe approximation (`:bethe`) is deterministic. Its error is a bias, not noise, so
`logstderr` is `NaN` and only the bracket describes it:

```jldoctest regimes
julia> b = logpartition(A; λ = 1, method = :bethe);

julia> isnan(b.logstderr), b.loglower <= exact.logZ <= b.logupper
(true, true)
```

The walk estimator (`:walk`) needs dominance and refuses to run without it:

```jldoctest regimes
julia> w = logpartition(A; λ = 0.1, method = :walk, seed = 1, nsamples = 100_000);

julia> abs(w.logZ - logpartition(A; λ = 0.1).logZ) <= 4 * w.logstderr
true

julia> logpartition(A; λ = 1, method = :walk)
ERROR: ArgumentError: the walk estimator needs a permutationally dominant matrix
[...]
```

It returns no bracket (`-Inf` and `Inf`). Pass `rtol` to choose the sample count for a
bound on the relative error.

## Check `status`

`status` is `:ok` or names a problem:

* `:below_certified_lower_bound`: the sampled value contradicts the bracket, so the
  samples probably missed much of the weight. Increase `nsamples`, and don't use the standard
  error.
* `:degenerate_samples`: every sample was the same, so their spread says nothing. This
  is typical when ``Z_λ`` is very close to 1.
* `:not_converged`: an iteration stopped early.

## A larger network

With 40 vertices, and `maxwork` lowered so that nothing is computed exactly, `:auto`
picks the walk or sampling by dominance:

```@example regimes
B = ring(40)
logpartition(B; λ = 0.1, seed = 1, maxwork = 1e6, nsamples = 5_000)
```

The shortest cycle in this ring has 8 vertices, so at ``λ = 0.1`` every cycle weighs at
most ``10^{-8}`` and ``Z_λ`` is barely above 1. No sample found a cycle, and the status
says so. The value is close to right, but its standard error is not evidence of that.
Where cycles matter, there is something to sample:

```@example regimes
logpartition(B; λ = 1, seed = 1, maxwork = 1e6, nsamples = 5_000)
```

Pass a `seed`. The result then depends only on the inputs, the sample count and the
seed, not on the number of threads. A cheap check on the standard error is to compare
several seeds:

```@example regimes
[round(logpartition(B; λ = 1, seed, maxwork = 1e6, nsamples = 5_000).logZ; digits = 3)
 for seed in 1:4]
```

With `allow_random = false` nothing is sampled, and [`logpartition`](@ref) uses the Bethe
approximation where it can't be exact.

## Marginals

[`marginals`](@ref) follows the same rules. For `:sis`, `Pstderr` holds a standard error
for each entry, from the spread between independent runs, and `ess` the effective sample
size:

```jldoctest regimes
julia> P = marginals(A; λ = 1, method = :exact).P;

julia> q = marginals(A; λ = 1, method = :sis, seed = 1, nsamples = 2_000);

julia> q.exact, maximum(abs, q.P - P) < 0.03
(false, true)
```

Sampling is the more accurate choice, but slow on large networks. With
`method = :fractional` nothing is sampled: it is fractional belief propagation with ``γ = 0.9``, a compromise between
Sinkhorn scaling and the Bethe approximation. `:auto` uses it when `allow_random = false`:

```jldoctest regimes
julia> f = marginals(A; λ = 1, method = :fractional);

julia> f.exact, f.Pstderr === nothing
(false, true)

julia> marginals(A; λ = 1, maxwork = 1, allow_random = false).P == f.P
true
```

Its error is a bias, and nothing in the result says how large it is. A
[test on synthetic matrices](../experiments/averaged.md) found it safer than `:bethe`, with these limits:

* beyond 20 vertices, only banded matrices were tested;
* it can still be far off where two ways of closing nearly separate 4-cycles are almost equally likely;
* very small probabilities can be off by a large factor.

Everything derived from approximate marginals, such as [`vertex_deletion`](@ref) or
[`configuration_entropy`](@ref), inherits their error. Check `m.exact` before reporting a derived score
as exact.

## What to report

Give ``λ``, `method`, `regime`, the bracket, the standard error, `nsamples`, `seed` and
`status`. They are all fields of [`PartitionResult`](@ref).
