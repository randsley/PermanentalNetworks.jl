module PermanentalNetworksGraphsExt

# Graphs.jl adapters: `logpartition`, `marginals` and `coupling` for graph inputs. The
# weight of every edge comes from an explicit function; nothing is inferred, not even
# unit weights, and an undirected graph is used only when the caller says how.

using PermanentalNetworks
using PermanentalNetworks: LayeredNetwork
using Graphs
using SparseArrays

function _weight_required()
    throw(ArgumentError("give weight = (u, v) -> w, the weight of the edge u → v (for " *
                        "example weight = (u, v) -> 1 for an unweighted graph): nothing is " *
                        "inferred from the graph"))
end

function _graph_matrix(g::Graphs.AbstractGraph, weight, both_directions::Bool)
    weight === nothing && _weight_required()
    if !Graphs.is_directed(g) && !both_directions
        throw(ArgumentError(
            "g is undirected: pass both_directions = true to use each edge {u, v} as the two " *
            "directed edges u → v and v → u (then a 2-cycle u → v → u has weight " *
            "w(u, v)·w(v, u) and longer cycles count in both orientations), or use " *
            "matching_partition on the symmetric weight matrix for matchings"))
    end
    n = Graphs.nv(g)
    I, J = Int[], Int[]
    V = Any[]
    for e in Graphs.edges(g)
        u, v = Graphs.src(e), Graphs.dst(e)
        push!(I, u); push!(J, v); push!(V, weight(u, v))
        if !Graphs.is_directed(g) && u != v
            push!(I, v); push!(J, u); push!(V, weight(v, u))
        end
    end
    for (k, w) in enumerate(V)
        w isa Real || throw(ArgumentError(
            "weight($(I[k]), $(J[k])) returned $(repr(w)); weights must be real numbers"))
    end
    T = isempty(V) ? Int : mapreduce(typeof, promote_type, V)
    return sparse(I, J, Vector{T}(V), n, n)
end

function PermanentalNetworks.logpartition(g::Graphs.AbstractGraph; weight = nothing,
                                          both_directions::Bool = false, kwargs...)
    return PermanentalNetworks.logpartition(_graph_matrix(g, weight, both_directions); kwargs...)
end

function PermanentalNetworks.marginals(g::Graphs.AbstractGraph; weight = nothing,
                                       both_directions::Bool = false, kwargs...)
    return PermanentalNetworks.marginals(_graph_matrix(g, weight, both_directions); kwargs...)
end

function PermanentalNetworks.coupling(gs::AbstractVector{<:Graphs.AbstractGraph},
                                      cross::AbstractDict = Dict{Tuple{Int, Int}, Matrix{Int}}();
                                      weight = nothing, both_directions::Bool = false,
                                      identity_links = nothing, identity_policy = nothing,
                                      identity_weight = nothing, kwargs...)
    weight === nothing && _weight_required()
    ws = weight isa AbstractVector ? weight : fill(weight, length(gs))
    length(ws) == length(gs) || throw(ArgumentError(
        "weight is a vector of $(length(ws)) functions for $(length(gs)) layers"))
    layers = [_graph_matrix(g, w, both_directions) for (g, w) in zip(gs, ws)]
    L = LayeredNetwork(layers, cross; identity_links, identity_policy, identity_weight)
    return PermanentalNetworks.coupling(L; kwargs...)
end

end # module PermanentalNetworksGraphsExt
