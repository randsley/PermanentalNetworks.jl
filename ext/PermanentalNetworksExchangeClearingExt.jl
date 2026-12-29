module PermanentalNetworksExchangeClearingExt

# ExchangeClearing.jl adapters: its clearing solver and enumeration on an ExchangePool,
# and `clearing_comparison`.

using PermanentalNetworks
using PermanentalNetworks: ExchangePool
using ExchangeClearing

ExchangeClearing.optimal_clearing(pool::ExchangePool; kwargs...) =
    ExchangeClearing.optimal_clearing(pool.compat; kwargs...)

ExchangeClearing.maximum_clearings(pool::ExchangePool; kwargs...) =
    ExchangeClearing.maximum_clearings(pool.compat; kwargs...)

function PermanentalNetworks.clearing_comparison(pool::ExchangePool; λ::Real, maxcycle,
                                                 capped::Bool = false,
                                                 marginal_options::NamedTuple = (;), kwargs...)
    clearing = ExchangeClearing.optimal_clearing(pool.compat; maxcycle, kwargs...)
    ensemble = exchange_ensemble(pool; λ, marginal_options...)
    pu = unmatched_probability(ensemble)
    cap = nothing
    if capped
        maxcycle === nothing && throw(ArgumentError(
            "capped = true needs an integer maxcycle; the uncapped column is already there"))
        cap = capped_ensemble(pool; λ, maxcycle)
    end
    rows = [(; pair = i, pair_id = pool.pair_ids[i], unmatched_probability = pu[i],
             unmatched_probability_capped = cap === nothing ? NaN : cap.unmatched[i],
             matched = clearing.matched[i]) for i in eachindex(pu)]
    return (; rows, clearing, ensemble, capped = cap)
end

PermanentalNetworks.clearing_comparison(compat::AbstractMatrix; kwargs...) =
    PermanentalNetworks.clearing_comparison(ExchangePool(compat); kwargs...)

end # module PermanentalNetworksExchangeClearingExt
