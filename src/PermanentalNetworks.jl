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
using Random
using SparseArrays

end # module PermanentalNetworks
