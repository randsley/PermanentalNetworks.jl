# Timestamped contacts and their aggregation into snapshots.

"""
    ContactEvents(src, dst, t; duration = nothing, layer = nothing, weight = nothing,
                  n = nothing, provenance = (;))

Directed, timestamped relations among vertices `1:n`. Event `k` is the relation
`src[k] → dst[k]`, starting at time `t[k]`, with weight `weight[k] > 0` (default 1)
and, optionally, a layer `layer[k]`.

**Timestamp convention.** Times are real numbers in a unit of the caller's choice (say
so in `provenance`). An event with `duration[k] = d > 0` is active on the half-open
interval ``[t_k, t_k + d)``; with `d = 0` (the default) it is instantaneous, active at
``t_k`` only. A window ``(t_0, t_1)`` is the half-open interval ``[t_0, t_1)``, and an
event is in it when its active time meets the window: ``t_k < t_1`` and
``t_k + d > t_0`` for ``d > 0``, ``t_0 ≤ t_k < t_1`` for ``d = 0``.

`n` defaults to the largest vertex named. `provenance` is a `NamedTuple` kept with the
events and copied into every row of [`window_sensitivity`](@ref); a [`snapshot`](@ref) is a
plain matrix, which cannot carry it. Record there the source, the
codes, the period, the extraction date, the licence and the time unit. Self-contacts
(`src[k] == dst[k]`), non-finite times, negative durations and non-positive weights
throw an `ArgumentError`.

# Examples

```jldoctest
julia> ev = ContactEvents([1, 2, 3], [2, 3, 1], [0.0, 1.0, 5.0];
                          provenance = (source = "synthetic", time_unit = "day"))
ContactEvents(3 events among 3 vertices, times 0.0 to 5.0)
```
"""
struct ContactEvents{T <: Real, W <: Real}
    src::Vector{Int}
    dst::Vector{Int}
    t::Vector{T}
    duration::Vector{T}
    layer::Union{Nothing, Vector{Int}}
    weight::Vector{W}
    n::Int
    provenance::NamedTuple

    function ContactEvents(src::AbstractVector{<:Integer}, dst::AbstractVector{<:Integer},
                           t::AbstractVector{<:Real}; duration = nothing, layer = nothing,
                           weight = nothing, n::Union{Nothing, Integer} = nothing,
                           provenance::NamedTuple = (;))
        K = length(src)
        length(dst) == K && length(t) == K || throw(ArgumentError(
            "src, dst and t must have the same length; got $K, $(length(dst)), $(length(t))"))
        for (name, v) in (("duration", duration), ("layer", layer), ("weight", weight))
            v === nothing || length(v) == K || throw(ArgumentError(
                "$name must have one entry per event ($K); got $(length(v))"))
        end
        if n === nothing
            K > 0 || throw(ArgumentError("no events: give n, the number of vertices"))
            n = max(maximum(src), maximum(dst))
        end
        n >= 1 || throw(ArgumentError("n must be at least 1; got $n"))
        d = duration === nothing ? zeros(eltype(t), K) : duration
        T = promote_type(eltype(t), eltype(d))
        w = weight === nothing ? ones(Int, K) : weight
        eltype(w) <: Real || throw(ArgumentError("weight must be real; got $(eltype(w))"))
        for k in 1:K
            (1 <= src[k] <= n && 1 <= dst[k] <= n) || throw(ArgumentError(
                "event $k: $(src[k]) → $(dst[k]) names a vertex outside 1:$n"))
            src[k] != dst[k] || throw(ArgumentError(
                "event $k is a self-contact at vertex $(src[k]); snapshots have no self-loops"))
            isfinite(t[k]) || throw(ArgumentError("event $k: time $(t[k]) is not finite"))
            (isfinite(d[k]) && d[k] >= 0) || throw(ArgumentError(
                "event $k: duration $(d[k]) must be finite and non-negative"))
            (isfinite(w[k]) && w[k] > 0) || throw(ArgumentError(
                "event $k: weight $(w[k]) must be finite and positive"))
        end
        lay = layer === nothing ? nothing : Vector{Int}(layer)
        return new{T, eltype(w)}(Vector{Int}(src), Vector{Int}(dst), Vector{T}(t),
                                   Vector{T}(d), lay, Vector(w), Int(n), provenance)
    end
end

Base.length(ev::ContactEvents) = length(ev.src)

function Base.show(io::IO, ev::ContactEvents)
    print(io, "ContactEvents(", length(ev), " events among ", ev.n, " vertices")
    isempty(ev.t) || print(io, ", times ", minimum(ev.t), " to ", maximum(ev.t))
    ev.layer === nothing || print(io, ", ", length(unique(ev.layer)), " layers")
    print(io, ")")
end

function _check_window(window)
    (window isa Tuple{Real, Real} || (window isa AbstractVector{<:Real} && length(window) == 2)) ||
        throw(ArgumentError("a window is a pair (t0, t1); got $(repr(window))"))
    t0, t1 = window[1], window[2]
    (isfinite(t0) && isfinite(t1) && t0 < t1) || throw(ArgumentError(
        "a window (t0, t1) needs finite t0 < t1; got ($t0, $t1)"))
    return t0, t1
end

_in_window(t, d, t0, t1) = iszero(d) ? (t0 <= t < t1) : (t < t1 && t + d > t0)

const _SEQUENTIAL_MSG =
    "semantics = :sequential is refused: a snapshot aggregates events over a window, and " *
    "a cycle in the aggregate need not respect time order (a → b at time 2, b → a at " *
    "time 1 is no closed chain of transmission). Cycle covers of a snapshot are only " *
    "meaningful for standing relations (obligations, compatibilities, ongoing ties): use " *
    "semantics = :standing if the relations persist through the window. For sequential " *
    "processes use time-respecting methods (time-respecting paths, arborescences of the " *
    "temporal event graph) instead."

function _check_semantics(semantics)
    semantics === :sequential && throw(ArgumentError(_SEQUENTIAL_MSG))
    semantics === :standing || throw(ArgumentError(
        "semantics must be :standing (or :sequential, which is refused); got $(repr(semantics))"))
    return semantics
end

function _event_mask(ev::ContactEvents, t0, t1, layer)
    if ev.layer !== nothing
        layer === nothing && throw(ArgumentError(
            "the events have layers: give layer = l for one layer, or layer = :all to " *
            "aggregate them all"))
    elseif layer !== nothing && layer !== :all
        throw(ArgumentError("the events have no layers; layer = $(repr(layer)) cannot apply"))
    end
    lay = ev.layer
    lay === nothing || layer === :all || layer in lay || throw(ArgumentError(
        "layer = $(repr(layer)) is not a layer of the events; they have layers " *
        "$(join(sort(unique(lay)), ", ")) (or give :all)"))
    return [_in_window(ev.t[k], ev.duration[k], t0, t1) &&
            (lay === nothing || layer === :all || lay[k] == layer) for k in 1:length(ev)]
end

"""
    snapshot(events, window; semantics, layer = nothing, aggregate = :sum)
        -> SparseMatrixCSC

The adjacency matrix (``n × n``, sparse) of the events in `window = (t0, t1)` (see
[`ContactEvents`](@ref) for when an event is in a window). Entry `[i, j]` combines the
weights of the events `i → j` in the window by `aggregate`: `:sum`, `:max` or `:count`.

`semantics` is required, because cycle covers of an aggregate mean something only for
relations that coexist:

* `:standing`: each event is a relation that persists through the window (obligations,
  compatibilities, ongoing ties), so the relations in the window coexist and their
  cycles are real cycles.
* `:sequential`: refused with an `ArgumentError` explaining that windowed cycles need
  not respect time order and pointing to time-respecting methods instead.

If the events have layers, `layer` is required: a layer number that occurs among the events,
or `:all` to aggregate across layers.

The result is a plain matrix, without the events' `provenance`: keep that beside it.

# Examples

```jldoctest
julia> ev = ContactEvents([1, 2, 3], [2, 3, 1], [0.0, 1.0, 5.0]);

julia> Matrix(snapshot(ev, (0, 2); semantics = :standing))
3×3 Matrix{Int64}:
 0  1  0
 0  0  1
 0  0  0

julia> snapshot(ev, (0, 6); semantics = :sequential)
ERROR: ArgumentError: semantics = :sequential is refused: a snapshot aggregates events over a window, and a cycle in the aggregate need not respect time order (a → b at time 2, b → a at time 1 is no closed chain of transmission). Cycle covers of a snapshot are only meaningful for standing relations (obligations, compatibilities, ongoing ties): use semantics = :standing if the relations persist through the window. For sequential processes use time-respecting methods (time-respecting paths, arborescences of the temporal event graph) instead.
[...]
```
"""
function snapshot(ev::ContactEvents, window; semantics::Symbol, layer = nothing,
                  aggregate::Symbol = :sum)
    _check_semantics(semantics)
    t0, t1 = _check_window(window)
    aggregate in (:sum, :max, :count) || throw(ArgumentError(
        "aggregate must be :sum, :max or :count; got :$aggregate"))
    keep = _event_mask(ev, t0, t1, layer)
    I, J = ev.src[keep], ev.dst[keep]
    if aggregate === :count
        return sparse(I, J, ones(Int, length(I)), ev.n, ev.n)
    end
    return sparse(I, J, ev.weight[keep], ev.n, ev.n, aggregate === :sum ? (+) : max)
end

"""
    window_sensitivity(events, windows; λ, semantics, layer = nothing,
                       aggregate = :sum, method = :auto, kwargs...) -> Vector{NamedTuple}

How ``\\log Z_λ`` and occupancy depend on the aggregation window. For each window
`(t0, t1)` in `windows`, the [`snapshot`](@ref) (with `semantics`, `layer` and
`aggregate`) is passed to [`marginals`](@ref) (with `method` and the other keywords),
giving one row

`(window, nevents, nedges, logZ, logstderr, occupancy, occupancy_fraction, method,
regime, exact, provenance)`

where `nevents` counts the events in the window, `nedges` the distinct edges, and
`occupancy` is the expected number of non-idle vertices (of `n`); `provenance` is that of the
events. For window lengths
from a common start, pass `[(t0, t0 + w) for w in widths]`.

# Examples

```jldoctest
julia> ev = ContactEvents([1, 2, 3, 2], [2, 1, 1, 3], [0.0, 1.0, 2.0, 3.0]);

julia> rows = window_sensitivity(ev, [(0, 1), (0, 2), (0, 4)]; λ = 1, semantics = :standing);

julia> [r.logZ for r in rows] ≈ [0, log(2), log(3)]   # 1↔2 at 2; 2→3→1→2 at 4
true
```
"""
function window_sensitivity(ev::ContactEvents, windows::AbstractVector; λ::Real,
                            semantics::Symbol, layer = nothing, aggregate::Symbol = :sum,
                            method::Symbol = :auto, kwargs...)
    _check_semantics(semantics)
    _check_lambda(λ)
    rows = map(windows) do w
        t0, t1 = _check_window(w)
        A = snapshot(ev, (t0, t1); semantics, layer, aggregate)
        m = marginals(A; λ, method, kwargs...)
        occ = _occupancy(m)
        (; window = (t0, t1), nevents = count(_event_mask(ev, t0, t1, layer)), nedges = nnz(A),
         logZ = m.logZ, logstderr = m.partition.logstderr, occupancy = occ,
         occupancy_fraction = occ / ev.n, method = m.method, regime = m.regime,
         exact = m.exact, ev.provenance)
    end
    return rows
end
