# Independent references for the tests: plain enumeration, no MatrixPermanents.jl.

# All permutations of 1:n (Heap's algorithm would do; recursion is clearer).
function all_perms(n::Int)
    n == 0 && return [Int[]]
    out = Vector{Vector{Int}}()
    for p in all_perms(n - 1), k in 1:n
        q = copy(p)
        insert!(q, k, n)
        push!(out, q)
    end
    return out
end

ref_perm(A::AbstractMatrix) =
    size(A, 1) == 0 ? one(eltype(A)) :
    sum(prod(A[i, p[i]] for i in axes(A, 1)) for p in all_perms(size(A, 1)))

# Zλ = Σ_S λ^|S| per(A[S]), by enumerating the subsets S.
function ref_Z(A::AbstractMatrix, λ)
    n = size(A, 1)
    Z = zero(promote_type(eltype(A), typeof(λ)))
    for mask in 0:(2^n - 1)
        S = [i for i in 1:n if (mask >> (i - 1)) & 1 == 1]
        Z += λ^length(S) * ref_perm(A[S, S])
    end
    return Z
end

# A random weighted digraph with integer weights in 1:wmax and a zero diagonal.
rand_digraph(rng, n; p = 0.4, wmax = 3) =
    [i != j && rand(rng) < p ? rand(rng, 1:wmax) : 0 for i in 1:n, j in 1:n]

rand_digraph_float(rng, n; p = 0.4) =
    [i != j && rand(rng) < p ? rand(rng) : 0.0 for i in 1:n, j in 1:n]

star(k) = [Int((i == 1) != (j == 1)) for i in 1:(k + 1), j in 1:(k + 1)]

function cycle_plus_isolated(k)
    A = zeros(Int, k + 1, k + 1)
    for i in 1:k
        j = mod1(i + 1, k)
        A[i, j] = A[j, i] = 1
    end
    return A
end

const PATH3 = [0 1 0; 1 0 1; 0 1 0]

# Σ over the matchings of the graph W of λ^|M| ∏ w_e, by recursion on the lowest
# unmatched vertex: it stays unmatched, or is matched to a later free neighbour.
function ref_matching_Z(W::AbstractMatrix, λ)
    n = size(W, 1)
    function rec(free::Vector{Int})
        isempty(free) && return one(λ) * one(eltype(W))
        u, rest = free[1], free[2:end]
        z = rec(rest)
        for v in rest
            iszero(W[u, v]) || (z += λ * W[u, v] * rec(filter(!=(v), rest)))
        end
        return z
    end
    return rec(collect(1:n))
end

function rand_graph(rng, n; p = 0.3, gen = rng -> rand(rng, 1:3))
    W = zeros(typeof(gen(rng)), n, n)
    for i in 1:n, j in (i + 1):n
        rand(rng) < p && (W[i, j] = W[j, i] = gen(rng))
    end
    return W
end

# Cycle lengths of a permutation (fixed points excluded).
function perm_cycle_lengths(σ)
    n = length(σ)
    seen = falses(n)
    out = Int[]
    for s in 1:n
        (seen[s] || σ[s] == s) && continue
        k, v = 0, s
        while !seen[v]
            seen[v] = true
            v = σ[v]
            k += 1
        end
        push!(out, k)
    end
    return out
end

# Capped Zλ and the probability each vertex is unmatched, by enumerating permutations.
function ref_capped(A, λ, cap)
    n = size(A, 1)
    Z = 0.0
    idle = zeros(n)
    for σ in all_perms(n)
        all(c -> c <= cap, perm_cycle_lengths(σ)) || continue
        w = prod((σ[i] == i ? 1.0 : λ * A[i, σ[i]] for i in 1:n); init = 1.0)
        w == 0 && continue
        Z += w
        for i in 1:n
            σ[i] == i && (idle[i] += w)
        end
    end
    return log(Z), idle ./ Z
end

# For 0/1 A: the share of maximum-cardinality clearings (cycles ≤ cap) leaving each
# vertex unmatched, by enumerating permutations.
function ref_maxclearing_share(A, cap)
    n = size(A, 1)
    best, idle, count = -1, zeros(Int, n), 0
    for σ in all_perms(n)
        all(i -> σ[i] == i || A[i, σ[i]] > 0, 1:n) || continue
        all(c -> c <= cap, perm_cycle_lengths(σ)) || continue
        k = sum(σ[i] != i for i in 1:n)
        if k > best
            best, idle, count = k, zeros(Int, n), 0
        end
        if k == best
            count += 1
            for i in 1:n
                σ[i] == i && (idle[i] += 1)
            end
        end
    end
    return idle ./ count
end
