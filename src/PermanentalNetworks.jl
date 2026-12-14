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
                        permanental_polynomial
using Random
using SparseArrays

export validate_adjacency
export logpartition, PartitionResult, regime
export lambda_grid, calibrate_lambda, small_lambda_terms, partition_polynomial
export marginals, MarginalResult
export occupancy, vertex_deletion, edge_deletion, entropy, free_energy_density

include("core/validation.jl")
include("partition/logpartition.jl")
include("observables/marginals.jl")
include("observables/derived.jl")
include("partition/lambda.jl")
include("partition/polynomial.jl")

end # module PermanentalNetworks
