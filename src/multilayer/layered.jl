# Multilayer networks: layers, cross-layer edges and identity links.

"""
    LayeredNetwork(layers, cross = Dict(); identity_links = nothing,
                   identity_policy = nothing, identity_weight = nothing)

A network in several layers. `layers[l]` is the adjacency matrix of layer `l` (see
[`validate_adjacency`](@ref)); layers may differ in size. `cross[(l, m)]` (``l ≠ m``) is
an ``n_l × n_m`` matrix whose entry `[i, j]` is the weight of the edge from vertex `i`
of layer `l` to vertex `j` of layer `m`. Missing pairs of layers have no edges between
them.

`identity_links` records that two vertices in different layers are the same actor
(type `:same_actor`): a vector of pairs `(l, i) => (m, j)`. Whether a configuration may
use them must be stated, with `identity_policy`:

* `:forbid`: the links are recorded but are not edges; no configuration uses them.
* `:allow`: each link becomes an edge in both directions with weight
  `identity_weight > 0` (required), so a cycle may pass through an actor's copies.

Giving `identity_links` without `identity_policy`, an identity link where `cross`
already has an edge, or a link inside one layer throws an `ArgumentError`.

The vertices of the whole network are numbered layer by layer: vertex `i` of layer `l`
is [`supra_index`](@ref)`(L, l, i)`; [`supra_adjacency`](@ref) builds the matrix.

# Examples

```jldoctest
julia> L = LayeredNetwork([[0 1; 1 0], [0 1; 0 0]], Dict((1, 2) => [1 0; 0 0]));

julia> supra_adjacency(L)
4×4 Matrix{Int64}:
 0  1  1  0
 1  0  0  0
 0  0  0  1
 0  0  0  0

julia> LayeredNetwork([[0 1; 1 0], [0 1; 1 0]]; identity_links = [(1, 1) => (2, 1)])
ERROR: ArgumentError: identity_links given without identity_policy: say whether configurations may use them (:forbid or :allow with identity_weight)
[...]
```
"""
struct LayeredNetwork
    layers::Vector{AbstractMatrix{<:Real}}
    cross::Dict{Tuple{Int, Int}, AbstractMatrix{<:Real}}
    identity_links::Vector{Pair{Tuple{Int, Int}, Tuple{Int, Int}}}
    identity_policy::Symbol      # :none (no links), :forbid or :allow
    identity_weight::Float64     # NaN unless :allow
    offsets::Vector{Int}         # vertex i of layer l is offsets[l] + i

    function LayeredNetwork(layers::AbstractVector{<:AbstractMatrix{<:Real}},
                            cross::AbstractDict = Dict{Tuple{Int, Int}, Matrix{Int}}();
                            identity_links = nothing, identity_policy = nothing,
                            identity_weight = nothing)
        k = length(layers)
        k >= 1 || throw(ArgumentError("a LayeredNetwork needs at least one layer"))
        for (l, A) in enumerate(layers)
            try
                validate_adjacency(A)
            catch err
                err isa ArgumentError || rethrow()
                throw(ArgumentError("layer $l: $(err.msg)"))
            end
        end
        sizes = [size(A, 1) for A in layers]
        offsets = [0; cumsum(sizes)[1:(end - 1)]]
        cd = Dict{Tuple{Int, Int}, AbstractMatrix{<:Real}}()
        for (key, B) in cross
            (key isa Tuple{Integer, Integer}) || throw(ArgumentError(
                "cross keys must be pairs of layers (l, m); got $(repr(key))"))
            l, m = Int(key[1]), Int(key[2])
            (1 <= l <= k && 1 <= m <= k) || throw(ArgumentError(
                "cross key ($l, $m): layers are numbered 1 to $k"))
            l != m || throw(ArgumentError(
                "cross key ($l, $l): edges inside a layer belong in layers[$l], not in cross"))
            B isa AbstractMatrix{<:Real} || throw(ArgumentError(
                "cross[($l, $m)] must be a real matrix; got $(typeof(B))"))
            size(B) == (sizes[l], sizes[m]) || throw(ArgumentError(
                "cross[($l, $m)] must be $(sizes[l])×$(sizes[m]) (layer $l to layer $m); " *
                "got $(join(size(B), '×'))"))
            Base.require_one_based_indexing(B)
            for j in axes(B, 2), i in axes(B, 1)
                b = B[i, j]
                (isfinite(b) && b >= 0) || throw(ArgumentError(
                    "cross[($l, $m)][$i, $j] = $b: entries must be finite and non-negative"))
            end
            cd[(l, m)] = B
        end
        links = Pair{Tuple{Int, Int}, Tuple{Int, Int}}[]
        policy, w = :none, NaN
        if identity_links !== nothing && !isempty(identity_links)
            identity_policy === nothing && throw(ArgumentError(
                "identity_links given without identity_policy: say whether configurations may " *
                "use them (:forbid or :allow with identity_weight)"))
            identity_policy in (:forbid, :allow) || throw(ArgumentError(
                "identity_policy must be :forbid or :allow; got $(repr(identity_policy))"))
            policy = identity_policy
            if policy === :allow
                identity_weight isa Real && isfinite(identity_weight) && identity_weight > 0 ||
                    throw(ArgumentError("identity_policy = :allow needs identity_weight, a " *
                                        "finite positive number; got $(repr(identity_weight))"))
                w = Float64(identity_weight)
            else
                identity_weight === nothing || throw(ArgumentError(
                    "identity_weight is only used with identity_policy = :allow"))
            end
            for p in identity_links
                (p isa Pair && p.first isa Tuple{Integer, Integer} &&
                 p.second isa Tuple{Integer, Integer}) || throw(ArgumentError(
                    "identity links are pairs (l, i) => (m, j); got $(repr(p))"))
                (l, i), (m, j) = p.first, p.second
                for (ll, ii) in ((l, i), (m, j))
                    1 <= ll <= k || throw(ArgumentError("identity link $(repr(p)): no layer $ll"))
                    1 <= ii <= sizes[ll] || throw(ArgumentError(
                        "identity link $(repr(p)): layer $ll has no vertex $ii"))
                end
                l != m || throw(ArgumentError(
                    "identity link $(repr(p)) joins two vertices of layer $l: identity links " *
                    "join copies of one actor in different layers"))
                if policy === :allow
                    for (a, x, b, y) in ((l, i, m, j), (m, j, l, i))
                        B = get(cd, (a, b), nothing)
                        B !== nothing && !iszero(B[x, y]) && throw(ArgumentError(
                            "identity link $(repr(p)): cross[($a, $b)][$x, $y] is already an " *
                            "edge; an allowed identity link would add a second one"))
                    end
                end
                push!(links, (Int(l), Int(i)) => (Int(m), Int(j)))
            end
        elseif identity_policy !== nothing || identity_weight !== nothing
            throw(ArgumentError("identity_policy and identity_weight need identity_links"))
        end
        return new(Vector{AbstractMatrix{<:Real}}(layers), cd, links, policy, w, offsets)
    end
end

function Base.show(io::IO, L::LayeredNetwork)
    print(io, "LayeredNetwork(", length(L.layers), " layers, sizes ",
          [size(A, 1) for A in L.layers], ", ", length(L.cross), " cross-layer blocks")
    isempty(L.identity_links) ||
        print(io, ", ", length(L.identity_links), " identity links (:", L.identity_policy, ")")
    print(io, ")")
end

"""
    supra_index(L::LayeredNetwork, l, i) -> Int

The index in [`supra_adjacency`](@ref)`(L)` of vertex `i` of layer `l`.

```jldoctest
julia> L = LayeredNetwork([zeros(Int, 2, 2), zeros(Int, 3, 3)]);

julia> supra_index(L, 2, 1)
3
```
"""
function supra_index(L::LayeredNetwork, l::Integer, i::Integer)
    1 <= l <= length(L.layers) || throw(ArgumentError("no layer $l"))
    1 <= i <= size(L.layers[l], 1) || throw(ArgumentError("layer $l has no vertex $i"))
    return L.offsets[l] + i
end

_nvertices(L::LayeredNetwork) = L.offsets[end] + size(L.layers[end], 1)
_layer_range(L::LayeredNetwork, l) = (L.offsets[l] + 1):(L.offsets[l] + size(L.layers[l], 1))

"""
    supra_adjacency(L::LayeredNetwork) -> AbstractMatrix

The adjacency matrix of the whole network: the layers on the diagonal blocks, the
cross-layer edges off the diagonal, and, with `identity_policy = :allow`, each identity
link as an edge in both directions with weight `identity_weight`. Sparse if any input
is sparse, else dense.

```jldoctest
julia> L = LayeredNetwork([[0 1; 1 0], [0 1; 1 0]]; identity_links = [(1, 2) => (2, 1)],
                          identity_policy = :allow, identity_weight = 0.5);

julia> supra_adjacency(L)
4×4 Matrix{Float64}:
 0.0  1.0  0.0  0.0
 1.0  0.0  0.5  0.0
 0.0  0.5  0.0  1.0
 0.0  0.0  1.0  0.0
```
"""
function supra_adjacency(L::LayeredNetwork)
    T = mapreduce(eltype, promote_type, L.layers; init = Int)
    T = mapreduce(eltype, promote_type, values(L.cross); init = T)
    L.identity_policy === :allow && (T = promote_type(T, Float64))
    N = _nvertices(L)
    sparse_in = any(A -> A isa AbstractSparseMatrix, L.layers) ||
                any(B -> B isa AbstractSparseMatrix, values(L.cross))
    S = zeros(T, N, N)
    for (l, A) in enumerate(L.layers)
        r = _layer_range(L, l)
        S[r, r] .= A
    end
    for ((l, m), B) in L.cross
        S[_layer_range(L, l), _layer_range(L, m)] .= B
    end
    if L.identity_policy === :allow
        for ((l, i), (m, j)) in L.identity_links
            a, b = L.offsets[l] + i, L.offsets[m] + j
            S[a, b] = S[b, a] = L.identity_weight
        end
    end
    return sparse_in ? sparse(S) : S
end

# Whether the entry (a, b) of the supra-adjacency joins two different layers.
_layer_of(L::LayeredNetwork, a::Int) = searchsortedlast(L.offsets, a - 1)

# Strongly connected components of the support of S (Kosaraju, iterative): comp[v].
function _scc(S::AbstractMatrix)
    n = size(S, 1)
    out = [Int[] for _ in 1:n]
    inn = [Int[] for _ in 1:n]
    for j in 1:n, i in 1:n
        if i != j && !iszero(S[i, j])
            push!(out[i], j)
            push!(inn[j], i)
        end
    end
    seen = falses(n)
    order = Int[]
    for s in 1:n
        seen[s] && continue
        seen[s] = true
        stack = [(s, 1)]
        while !isempty(stack)
            v, k = stack[end]
            if k <= length(out[v])
                stack[end] = (v, k + 1)
                w = out[v][k]
                seen[w] || (seen[w] = true; push!(stack, (w, 1)))
            else
                pop!(stack)
                push!(order, v)
            end
        end
    end
    comp = zeros(Int, n)
    c = 0
    for s in Iterators.reverse(order)
        comp[s] == 0 || continue
        c += 1
        comp[s] = c
        stack = [s]
        while !isempty(stack)
            v = pop!(stack)
            for w in inn[v]
                comp[w] == 0 && (comp[w] = c; push!(stack, w))
            end
        end
    end
    return comp
end
