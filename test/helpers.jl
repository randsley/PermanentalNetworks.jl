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
