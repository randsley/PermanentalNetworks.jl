# The four approximations, all of log weights L (-Inf for a zero that stays zero).

using LinearAlgebra, MatrixPermanents

_rowlse(X) = (m = maximum(X; dims = 2); vec(m .+ log.(sum(exp.(X .- m); dims = 2))))

"""
Sinkhorn scaling Q = exp(u + L + v) with unit row and column sums: sweeps, then Newton's method on the convex
dual, which does not stall on nearly separate groups. Every finite entry of L must lie on a permutation.
"""
function scale(L; u = zeros(size(L, 1)), v = zeros(size(L, 1)), tol = 1e-12, sweeps = 10, maxiter = 200)
    n = size(L, 1)
    u, v = copy(u), copy(v)
    sweep!() = (u .= .-_rowlse(L .+ v'); v .= .-_rowlse(L' .+ u'))
    value(u, v) = sum(exp, u .+ L .+ v') - sum(u) - sum(v)
    for _ in 1:sweeps
        sweep!()
    end
    Q = exp.(u .+ L .+ v')
    err = Inf
    gauge = [ones(n); -ones(n)]
    for it in 1:maxiter
        r, c = vec(sum(Q; dims = 2)), vec(sum(Q; dims = 1))
        err = max(maximum(x -> abs(x - 1), r), maximum(x -> abs(x - 1), c))
        err <= tol && return (; Q, u, v, ok = true)
        H = [Diagonal(r) Q; Q' Diagonal(c)] + gauge * gauge' / 2n
        F = cholesky(Symmetric(H + 1e-15I); check = false)
        moved = false
        if issuccess(F)
            d = F \ [1 .- r; 1 .- c]
            if all(isfinite, d)
                d .*= min(1, 10 / maximum(abs, d))
                old, slope = value(u, v), dot([r .- 1; c .- 1], d)
                step = 1.0
                for _ in 1:30
                    new = value(u .+ step .* view(d, 1:n), v .+ step .* view(d, n+1:2n))
                    if new <= old + 1e-4 * step * slope + 1e-14 * abs(old)
                        u .+= step .* view(d, 1:n)
                        v .+= step .* view(d, n+1:2n)
                        moved = true
                        break
                    end
                    step /= 2
                end
            end
        end
        (moved && it % 5 != 0) || sweep!()
        Q .= exp.(u .+ L .+ v')
    end
    return (; Q, u, v, ok = err <= 1e-9)
end

# 1 - Q, with the complement of an entry above 1/2 summed from the rest of its row.
function complement(Q)
    C = 1 .- Q
    for i in axes(Q, 1)
        j = argmax(view(Q, i, :))
        Q[i, j] > 0.5 && (C[i, j] = sum(Q[i, k] for k in axes(Q, 2) if k != j; init = 0.0))
    end
    return C
end

"""
Fractional beliefs β(1-β)^γ ∝ W: γ = 0 is Sinkhorn, γ = 1 Bethe. Maximises a concave function by scaling
W / (1-β)^γ again and again; the distance to the answer falls by a factor γ or so each time.
"""
function fractional(L; γ = 0.5, tol = 1e-10, maxiter = 300)
    0 <= γ < 1 || throw(ArgumentError("fractional needs 0 ≤ γ < 1, got $γ; use bethe_marginals for γ = 1"))
    s = scale(L)
    for _ in 1:maxiter
        s.ok || return (; P = s.Q, ok = false)
        X = L .- γ .* log.(max.(complement(s.Q), 1e-300))
        t = scale(X; s.u, s.v, sweeps = 2)
        maximum(abs, t.Q .- s.Q) <= tol && return (; P = t.Q, ok = t.ok)
        s = t
    end
    return (; P = s.Q, ok = false)
end

"""
McCullagh's formula log per(W) ≈ log n! - n log n - Σu - Σv - ½ log det(I + J - QᵀQ), J = 1/n, differentiated in
the log weights. The derivative is C = Q∘(1 + E), E = G + α_i + β_j, with G = Q(I - QᵀQ)⁻ and α, β such that
Q∘E has zero row and column sums. C can be negative; the positive form is Q∘exp(E), E clamped to ±30, rescaled.
Groups without any link are treated apart, as the permanent is then a product. `bits` is the precision used.
"""
function corrected(Q)
    n = size(Q, 1)
    C, E, bits = zeros(n, n), zeros(n, n), 53
    for (rows, cols) in _separate(Q)
        length(rows) == length(cols) || return (; C = fill(NaN, n, n), P = copy(Q), ok = false, bits)
        length(rows) == 1 && continue
        e, b = _correction(Q[rows, cols])
        e === nothing && return (; C = fill(NaN, n, n), P = copy(Q), ok = false, bits)
        E[rows, cols] = e
        bits = max(bits, b)
    end
    s = scale(log.(Q) .+ clamp.(E, -30, 30))
    @. C = Q * (1 + E)
    return (; C, P = s.Q, ok = s.ok, bits)
end

# Rows and columns of the connected parts of the graph with an edge at each entry above 0.
function _separate(Q)
    n = size(Q, 1)
    joined = falses(2n, 2n)
    joined[1:n, n+1:2n] = Q .> 0
    return [(filter(<=(n), g), filter(>(n), g) .- n) for g in _groups(joined)]
end

# E on a connected matrix. When groups exchange little, terms as large as the inverse of what they exchange must
# cancel; if the sums of Q∘E show that Float64 lost them, the same is done with more digits.
function _correction(Q)
    for bits in (53, 256, 1024, 2048)
        E = bits == 53 ? _correction_in(Q) : setprecision(() -> _correction_in(BigFloat.(Q)), BigFloat, bits)
        E === nothing && continue
        D = Q .* E
        worst = max(maximum(abs, sum(D; dims = 1)), maximum(abs, sum(D; dims = 2)))
        worst <= 1e-8 && return Float64.(E), bits
    end
    return nothing, 2048
end

function _correction_in(Q::Matrix{T}) where {T}
    n = size(Q, 1)
    r = vec(sum(Q; dims = 2))
    # I - QᵀQ as a graph Laplacian: its diagonal is summed from the rest. One vertex is grounded, which changes
    # G only by terms that α and β absorb. Dividing by r keeps this exact when row sums are 1 only to rounding.
    A = Q' * (Q ./ r)
    A[diagind(A)] .= 0
    Λ = -A
    Λ[diagind(Λ)] = vec(sum(A; dims = 2))
    k = n - 1
    all(>(0), view(Λ, diagind(Λ))) || return nothing
    d = sqrt.(diag(Λ)[1:k])
    F = cholesky(Symmetric(Λ[1:k, 1:k] ./ (d .* d')); check = false)
    issuccess(F) || return nothing
    ground(X) = [(F \ (X[1:k, :] ./ d)) ./ d; zeros(T, 1, size(X, 2))]
    G = Q * ground(Matrix{T}(I, n, n))
    B = Q .* G
    b, c = vec(sum(B; dims = 2)), vec(sum(B; dims = 1))
    β = vec(ground(reshape(Q' * (b ./ r) .- c, :, 1)))
    α = (.-b .- Q * β) ./ r
    E = G .+ α .+ β'
    return all(isfinite, E) ? E : nothing
end
