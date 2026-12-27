# From a synthetic pool to one row per pair: attributes, local structure, pᵢᵢ, outcome.

using PermanentalNetworks, ExchangeClearing, Random

# through[i, l]: the number of simple cycles of length l through pair i, for l ≤ maxlen.
function cycle_counts(compat, maxlen)
    through = zeros(Int, size(compat, 1), maxlen)
    for c in cycles(compat; maxcycle = maxlen), i in c
        through[i, length(c)] += 1
    end
    return through
end

# Which pairs an optimal clearing leaves unmatched, with the pairs in a random order drawn
# from `seed`, so that the solver's choice between tied optima does not follow their
# numbering. The result is in the original order.
function unmatched_relabelled(compat, cap; seed)
    order = randperm(Xoshiro(seed), size(compat, 1))
    c = optimal_clearing(compat[order, order]; maxcycle = cap)
    u = falses(length(order))
    u[order] = .!c.matched
    return u
end
relabel_seed(poolseed, rep) = poolseed + 1_000_000_000 * rep

mean_outdegree(compat) = count(!iszero, compat) / size(compat, 1)

# The uncapped pᵢᵢ at κ, with how it was computed.
function idle_probability(compat, κ; seed)
    d = mean_outdegree(compat)
    d > 0 || throw(ArgumentError("the pool has no compatibilities, so κ sets no λ"))
    λ = κ / d
    seconds = @elapsed m = marginals(compat; λ, maxwork = MAXWORK, nsamples = SIS_NSAMPLES,
                                     nruns = SIS_NRUNS, seed)
    n = size(compat, 1)
    se = m.Pstderr === nothing ? 0.0 : maximum(m.Pstderr[i, i] for i in 1:n)
    return (; p = unmatched_probability(m), λ, seconds, method = m.method,
            status = m.partition.status, maxstderr = se, ess = m.ess)
end
