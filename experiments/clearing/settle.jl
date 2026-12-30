# How much of a network of obligations can be settled in cycles.
using HiGHS, JuMP, Statistics

const Edge = Tuple{Int, Int}            # debtor, creditor

"Strongly connected component of each vertex 1:n, and their number (Tarjan, iterative)."
function components(n, succ)
    index, low, comp = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    onstack, next = falses(n), ones(Int, n)
    stack, t, nc = Int[], 0, 0
    for r in 1:n
        index[r] == 0 || continue
        calls = [r]
        while !isempty(calls)
            v = calls[end]
            if index[v] == 0
                index[v] = low[v] = (t += 1)
                push!(stack, v)
                onstack[v] = true
            end
            if next[v] <= length(succ[v])
                w = succ[v][next[v]]
                next[v] += 1
                if index[w] == 0
                    push!(calls, w)
                elseif onstack[w]
                    low[v] = min(low[v], index[w])
                end
            else
                pop!(calls)
                isempty(calls) || (low[calls[end]] = min(low[calls[end]], low[v]))
                if low[v] == index[v]
                    nc += 1
                    while true
                        w = pop!(stack)
                        onstack[w] = false
                        comp[w] = nc
                        w == v && break
                    end
                end
            end
        end
    end
    return comp, nc
end

# Largest circulation: maximise Σ weight * x with inflow equal to outflow at every firm,
# 0 ≤ x ≤ cap, and at most `slots` of outflow per firm.
function circulation(E, cap, weight, n; slots = nothing)
    s = maximum(weight)
    m = Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m, "threads", 1)
    @variable(m, 0 <= x[k = eachindex(E)] <= cap[k])
    out, in = [AffExpr(0.0) for _ in 1:n], [AffExpr(0.0) for _ in 1:n]
    for (k, (a, b)) in enumerate(E)
        add_to_expression!(out[a], x[k])
        add_to_expression!(in[b], x[k])
    end
    @constraint(m, [v = 1:n], out[v] == in[v])
    slots === nothing || @constraint(m, [v = 1:n], out[v] <= slots)
    @objective(m, Max, sum(weight[k] / s * x[k] for k in eachindex(E)))
    optimize!(m)
    termination_status(m) == OPTIMAL || error("the linear program was not solved")
    return s * objective_value(m), value.(x)
end

"Largest value that can be settled when obligations `V` on edges `E` can be split."
function split_settlement(E, V, n)
    s = maximum(V)
    return s * circulation(E, V ./ s, ones(length(E)), n)[1]
end

# Value settled by disjoint cycles: each settles its length times its smallest obligation.
function settled(E, V, chosen, n)
    next, value = zeros(Int, n), zeros(n)
    for k in chosen
        next[E[k][1]], value[E[k][1]] = E[k][2], V[k]
    end
    seen, total = falses(n), 0.0
    for v in 1:n
        (seen[v] || next[v] == 0) && continue
        w, amounts = v, Float64[]
        while !seen[w]
            seen[w] = true
            push!(amounts, value[w])
            w = next[w]
        end
        total += length(amounts) * minimum(amounts)
    end
    return total
end

"""
Bounds `(lower, upper)` on the largest value settled when each firm is in at most one cycle.

A set of disjoint cycles settles ∫ (number of firms in cycles whose obligations all exceed s) ds.
So the value is at most ∫ N(s) ds, where N(s), the largest number of firms that disjoint
cycles of obligations above s can cover, falls as s grows and is an assignment problem. On a
grid, N is taken at the lower end of each interval. Every cover found gives a lower bound.
"""
function onecycle_bounds(E, V, n; grid = 40)
    cover(k, w) = circulation(E[k], ones(length(k)), w, n; slots = 1)
    total, x = cover(eachindex(E), V)
    lower = settled(E, V, findall(>(0.5), x), n)
    u = sort(unique(V))
    if length(u) > grid                 # else every amount, and the integral is exact
        top = u[end]
        g = exp.(range(log(max(u[1], 1e-5 * top)), log(top); length = grid - 1))
        u = [filter(<((1 - 1e-9) * top), g); top]
    end
    upper = previous = 0.0
    for t in u
        k = findall(>(previous), V)
        upper += (t - previous) * cover(k, ones(length(k)))[1]
        previous = t
        k = findall(>=((1 - 1e-12) * t), V)
        x = cover(k, min.(V[k], 2t))[2]
        lower = max(lower, settled(E, V, k[findall(>(0.5), x)], n))
    end
    return lower, min(upper, total)
end

"Totals for one window of obligations `(debtor, creditor, amount)`."
function window_totals(obligations)
    owed = Dict{Edge, Float64}()
    for (d, c, a) in obligations
        owed[(d, c)] = get(owed, (d, c), 0.0) + a
    end
    id = Dict{Int, Int}()
    for (d, c) in keys(owed)
        get!(id, d, length(id) + 1)
        get!(id, c, length(id) + 1)
    end
    n = length(id)
    succ = [Int[] for _ in 1:n]
    for (d, c) in keys(owed)
        push!(succ[id[d]], id[c])
    end
    comp, nc = components(n, succ)
    size = zeros(Int, nc)
    foreach(c -> size[c] += 1, comp)
    inside = [Tuple{Int, Int, Float64}[] for _ in 1:nc]
    links = zeros(Int, nc)              # pairs of firms joined in either direction
    for ((d, c), v) in owed
        q = comp[id[d]]
        q == comp[id[c]] || continue
        push!(inside[q], (id[d], id[c], v))
        (d < c || !haskey(owed, (c, d))) && (links[q] += 1)
    end
    split = lower = upper = 0.0
    for es in inside
        isempty(es) && continue
        loc = Dict{Int, Int}()
        E = [(get!(loc, a, length(loc) + 1), get!(loc, b, length(loc) + 1)) for (a, b, _) in es]
        V = [v for (_, _, v) in es]
        s = split_settlement(E, V, length(loc))
        l, u = onecycle_bounds(E, V, length(loc))
        split += s
        lower += l
        upper += min(u, s)
    end
    lower <= (1 + 1e-6) * upper && upper <= (1 + 1e-6) * split || error("the bounds cross")
    mid = [q for q in 1:nc if 5 <= size[q] <= 20]
    return (; firms = n, pairs = length(owed), gross = sum(values(owed); init = 0.0), split,
            twofirm = sum(min(v, get(owed, (c, d), 0.0)) for ((d, c), v) in owed; init = 0.0),
            onecycle_lower = lower, onecycle_upper = upper,
            components = count(>(1), size), largest = maximum(size; init = 0),
            size5to20 = length(mid), longcycle = count(q -> links[q] >= size[q], mid),
            severalcycles = count(q -> links[q] > size[q], mid))
end
