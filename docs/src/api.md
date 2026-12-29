# API

```@docs
PermanentalNetworks
```

## Input

```@docs
validate_adjacency
```

## Partition function

```@docs
logpartition
PartitionResult
regime
partition_polynomial
```

## Choosing λ

```@docs
lambda_grid
calibrate_lambda
small_lambda_terms
```

## Marginals and derived observables

```@docs
marginals
MarginalResult
occupancy
vertex_deletion
edge_deletion
configuration_entropy
free_energy_density
susceptibility
cycle_lengths
```

## Signed networks: feedback

```@docs
feedback_balance
feedback_by_order
```

## Undirected networks: matchings

```@docs
matching_partition
MatchingResult
validate_symmetric
```

## Multilayer networks

```@docs
LayeredNetwork
supra_adjacency
supra_index
coupling
CouplingResult
```

## Temporal networks

```@docs
ContactEvents
snapshot
window_sensitivity
```

## Null models

```@docs
reciprocal_null
ReciprocalNull
null_comparison
```

## Exchange pools

```@docs
ExchangePool
exchange_ensemble
unmatched_probability
capped_ensemble
CappedResult
relaxation_gap
clearing_comparison
```

With ExchangeClearing.jl loaded, `ExchangeClearing.optimal_clearing(pool; maxcycle)` and
`ExchangeClearing.maximum_clearings(pool; maxcycle)` also accept an `ExchangePool`.

## Graphs.jl

With Graphs.jl loaded, `logpartition(g; weight, λ, …)`, `marginals(g; weight, λ, …)` and
`coupling(gs, cross; weight, λ, …)` accept `Graphs.AbstractGraph`s. `weight(u, v)` must
be given: it is the weight of the edge `u → v` (for an unweighted graph,
`weight = (u, v) -> 1`); nothing is read from the graph type. `coupling` takes one
function or a vector of one per layer. An undirected graph is refused unless
`both_directions = true`, which uses each edge `{u, v}` as `u → v` and `v → u`.
