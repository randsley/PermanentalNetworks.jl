# Fractional belief propagation for the marginals of permanent-weighted permutations.
#
# On the doubly stochastic matrices supported on W the objective
#
#     F(β) = Σ β log W - β log β + γ (1 - β) log(1 - β)
#
# is γ times Bethe's plus 1 - γ times Sinkhorn's. Bethe's is concave there (Vontobel 2013), and Σ β log β is
# strongly convex with modulus 1, so F is strongly concave with modulus 1 - γ. Its only maximiser satisfies
# β (1 - β)^γ = x_i W_ij y_j.

# Chosen before, and tested in, dev/plans/averaged-marginals.md.
const _FRACTIONAL_GAMMA = 0.9

# Marginals of `W = exp.(L)` by the fractional method, each fully indecomposable block (`blocks` numbers them by row and
# column) on its own. Every entry is within `tol` of the maximiser, apart from rounding, or an error is thrown.
function _fractional_marginals(L::Matrix{Float64}, blocks; γ = _FRACTIONAL_GAMMA, tol = 1e-6, maxiter = 2_000)
    P = zeros(size(L))
    for c in unique(blocks)
        v = findall(==(c), blocks)
        P[v, v] = length(v) == 1 ? ones(1, 1) : _fractional_block(L[v, v], γ, tol, maxiter)
    end
    return P
end

# Scales W ./ (1 - β)^γ to a new β, again and again, until `_fractional_bound` is below `tol`.
function _fractional_block(L::Matrix{Float64}, γ, tol, maxiter)
    n = size(L, 1)
    u, v = zeros(n), zeros(n)
    β = _scale!(u, v, L)
    bound = Inf
    if β !== nothing
        rest = _log_complement(β)
        for _ in 1:maxiter
            β = _scale!(u, v, L .- γ .* rest)
            β === nothing && break
            new = _log_complement(β)
            bound = _fractional_bound(β, γ .* (new .- rest), γ)
            bound <= tol && return β
            rest = new
        end
    end
    why = β === nothing ? "the row and column scaling did not converge" :
          "after $maxiter iterations its entries are certified only to within $bound"
    throw(ArgumentError("the fractional method failed on a strongly connected part of $n vertices: $why; " *
                        "use method = :sis"))
end

# A bound on the Euclidean distance between β and the maximiser β*, given that log β + γ log(1 - β) - L is R plus row
# and column terms. Let δ = β - β*. Bethe's part being concave,
#
#     (1 - γ) Σ δ² / max(β, β*) ≤ (1 - γ) Σ δ (log β - log β*) ≤ Σ R δ.
#
# δ has zero row sums, so R may be shifted within a row: here to 0 at the row's largest entry. Then a = |R| is weighted
# by β, which keeps rounding on nearly separate groups harmless. With a |δ| ≤ (1-γ)/2 δ²/max + a² max/(2(1-γ)),
# max(β, β*) ≤ β + |δ| and a ≤ (1 - γ)/2 everywhere, Σ δ²/max ≤ 4 Σ a² β / (1 - γ)², and |δ|² is no larger.
function _fractional_bound(β, R, γ)
    total, worst = 0.0, 0.0
    for i in axes(β, 1)
        shift = R[i, argmax(view(β, i, :))]
        for j in axes(β, 2)
            β[i, j] > 0 || continue
            a = abs(R[i, j] - shift)
            worst = max(worst, a)
            total += a^2 * β[i, j]
        end
    end
    return worst <= (1 - γ) / 2 ? 2 * sqrt(total) / (1 - γ) : Inf
end

# log(1 - β). The complement of an entry above 1/2 is summed from the rest of its row, so nothing cancels.
function _log_complement(β::Matrix{Float64})
    C = log1p.(-min.(β, 0.5))
    for i in axes(β, 1)
        j = argmax(view(β, i, :))
        if β[i, j] > 0.5
            C[i, j] = log(max(sum(β[i, k] for k in axes(β, 2) if k != j), floatmin()))
        end
    end
    return C
end

# log Σ exp along each row, and along each column.
function _logsumexp_rows(X)
    m = maximum(X; dims = 2)
    return vec(m .+ log.(sum(exp.(X .- m); dims = 2)))
end
function _logsumexp_cols(X)
    m = maximum(X; dims = 1)
    return vec(m .+ log.(sum(exp.(X .- m); dims = 1)))
end

# Changes `u` and `v` so that `exp(u_i + X_ij + v_j)` has unit row and column sums, and returns that matrix, or `nothing`
# on failure. Sweeps, then Newton's method on the convex dual `Σ exp(u + X + v') - Σu - Σv`, which does not stall on
# nearly separate groups as sweeps do. Every finite entry of `X` must lie on a permutation.
function _scale!(u::Vector{Float64}, v::Vector{Float64}, X::Matrix{Float64}; tol = 1e-12, maxiter = 200)
    n = size(X, 1)
    function sweep!()
        u .= .-_logsumexp_rows(X .+ v')
        v .= .-_logsumexp_cols(X .+ u)
    end
    dual(a, b) = sum(exp, a .+ X .+ b') - sum(a) - sum(b)
    sweep!()
    sweep!()
    Q = exp.(u .+ X .+ v')
    gauge = [ones(n); -ones(n)]              # u + t, v - t changes nothing
    err = Inf
    for it in 1:maxiter
        r, c = vec(sum(Q; dims = 2)), vec(sum(Q; dims = 1))
        g = [r .- 1; c .- 1]
        err = maximum(abs, g)
        err <= tol && return Q
        H = [Diagonal(r) Q; Q' Diagonal(c)] .+ gauge .* gauge' ./ 2n + 1e-15I
        F = cholesky!(Symmetric(H); check = false)
        moved = false
        if issuccess(F)
            d = -(F \ g)
            if all(isfinite, d)
                d .*= min(1, 10 / maximum(abs, d))
                old, slope, step = dual(u, v), dot(g, d), 1.0
                while !moved && step > 1e-9
                    a, b = u .+ step .* view(d, 1:n), v .+ step .* view(d, n+1:2n)
                    if dual(a, b) <= old + 1e-4 * step * slope + 1e-14 * abs(old)
                        u .= a
                        v .= b
                        moved = true
                    end
                    step /= 2
                end
            end
        end
        (moved && it % 5 != 0) || sweep!()
        Q = exp.(u .+ X .+ v')
    end
    return err <= 1e-10 ? Q : nothing
end
