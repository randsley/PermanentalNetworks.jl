"""
    PermanentalNetworks

The cycle-cover partition function `Zλ(A) = per(I + λA)` of weighted directed networks,
its edge marginals and the observables derived from them. Every numerical kernel comes
from MatrixPermanents.jl; this package adds the network meaning.

Pre-release: the API will change.
"""
module PermanentalNetworks

using LinearAlgebra
using MatrixPermanents
using MatrixPermanents: permanent_estimate, logpermanent, permanent_minors, bethe_permanent,
                        permanental_polynomial, loop_hafnian
using Random
using SparseArrays

export validate_adjacency
export logpartition, PartitionResult, regime
export lambda_grid, calibrate_lambda, small_lambda_terms, partition_polynomial
export marginals, MarginalResult
export occupancy, vertex_deletion, edge_deletion, configuration_entropy, free_energy_density
export susceptibility, cycle_lengths
export feedback_balance, feedback_by_order
export matching_partition, MatchingResult, validate_symmetric
export LayeredNetwork, supra_adjacency, supra_index, coupling, CouplingResult
export ContactEvents, snapshot, window_sensitivity
export reciprocal_null, ReciprocalNull, null_comparison
export ExchangePool, exchange_ensemble, unmatched_probability, capped_ensemble, CappedResult
export relaxation_gap, clearing_comparison

include("core/validation.jl")
include("core/rng.jl")
include("partition/logpartition.jl")
include("partition/fractional.jl")
include("observables/marginals.jl")
include("observables/derived.jl")
include("observables/susceptibility.jl")
include("observables/cyclelengths.jl")
include("partition/lambda.jl")
include("partition/polynomial.jl")
include("observables/feedback.jl")
include("partition/matching.jl")
include("multilayer/layered.jl")
include("multilayer/coupling.jl")
include("temporal/events.jl")
include("observables/nulls.jl")
include("exchange/pool.jl")
include("exchange/capped.jl")

end # module PermanentalNetworks
