# Bethe marginals of a positive matrix M by message passing, fast enough for thousands of matrices
# with 150 rows. MatrixPermanents.bethe_permanent is the reference and the fallback.
#
#     a_ij = 1 / Σ_{k≠j} M_ik c_ik,   c_ij = 1 / Σ_{l≠i} M_lj a_lj,   β/(1-β) = M a c
#
# Plain sweeps stall when pairs are nearly separate and nearly balanced. Anderson acceleration, on log c,
# extrapolates from the last 40 sweeps. The steps are weighted by β(1-β), what a change of a message does to
# its belief. That weight vanishes at every permutation, right or wrong, so an accelerated solution is
# only a candidate: plain sweeps must leave it where it is, and the certificate must be small.

using LinearAlgebra, MatrixPermanents

const BETHE_CHANGE = 1e-7                    # of any belief, over at least 20 plain sweeps
const BETHE_SUMS = 1e-6                      # deviation of a row or column sum from 1
const BETHE_GAP = 1e-5                       # certified distance of log Bethe from its maximum
const FLOOR = 1e-250                         # smaller entries are raised to this

# out[k, l] = 1 / (sum of line k of V without entry l). The largest entry's own sum is added up
# separately, so nothing cancels.
function _exclusive!(out, V, ::Val{byrow}) where {byrow}
    n = size(V, 1)
    at(k, l) = byrow ? CartesianIndex(k, l) : CartesianIndex(l, k)
    @inbounds for k in 1:n
        rest, top, which = 0.0, V[at(k, 1)], 1
        for l in 2:n
            v = V[at(k, l)]
            v > top ? ((rest, top, which) = (rest + top, v, l)) : (rest += v)
        end
        for l in 1:n
            out[at(k, l)] = 1 / max(l == which ? rest : (rest - V[at(k, l)]) + top, 1e-150)
        end
    end
    return out
end

struct Messages
    a::Matrix{Float64}
    c::Matrix{Float64}
    W::Matrix{Float64}
end
Messages(n::Integer) = Messages(ones(n, n), ones(n, n), zeros(n, n))

# One sweep from x = log c; the new log c goes to y.
function _sweep!(y, s::Messages, M, x)
    @. s.c = exp(x)
    @. s.W = M * s.c
    _exclusive!(s.a, s.W, Val(true))
    @. s.W = M * s.a
    _exclusive!(s.c, s.W, Val(false))
    @. y = log(s.c)
    return y
end

_beliefs!(B, s::Messages, M) = (@. B = 1 / (1 + 1 / (M * s.a * s.c)))
sum_error(B) = max(maximum(r -> abs(r - 1), sum(B; dims = 2)), maximum(c -> abs(c - 1), sum(B; dims = 1)))

# Σ w x y, and max w|x|
function _dot3(w, x, y)
    t = 0.0
    @inbounds @simd for i in eachindex(w, x, y)
        t += w[i] * x[i] * y[i]
    end
    return t
end
_largest(w, x) = (m = 0.0; @inbounds @simd(for i in eachindex(w, x); m = max(m, w[i] * abs(x[i])); end); m)

# Accelerated sweeps from x, changed in place. Stops when one more sweep would move no belief by more than `tol`.
function _accelerate!(x, s::Messages, M; tol, maxiter, memory)
    n = size(M, 1)
    y, f, xold, fold, B, w = ntuple(_ -> zeros(n, n), 6)
    DX, DF = [zeros(n, n) for _ in 1:memory], [zeros(n, n) for _ in 1:memory]
    G = zeros(memory, memory)                # Σ w DF_u DF_v
    held, previous = 0, Inf
    for it in 1:maxiter
        _sweep!(y, s, M, x)
        _beliefs!(B, s, M)
        @. f = y - x
        @. w = B * (1 - B)
        if _largest(w, f) <= tol && sum_error(B) <= tol * 100
            copyto!(x, y)
            return it
        end
        size_f = sqrt(_dot3(w, f, f))
        if size_f > 3 * previous
            held = 0                         # the extrapolation misled: forget the history
        elseif it > 1
            held += 1
            j = mod1(held, memory)
            @. DX[j] = x - xold
            @. DF[j] = f - fold
        end
        previous = size_f
        copyto!(xold, x)
        copyto!(fold, f)
        copyto!(x, y)
        q = min(held, memory)
        q == 0 && continue
        for v in 1:q, u in 1:v
            G[u, v] = G[v, u] = _dot3(w, DF[u], DF[v])
        end
        h = [_dot3(w, DF[u], f) for u in 1:q]
        d = [sqrt(max(G[u, u], 1e-300)) for u in 1:q]
        γ = ((view(G, 1:q, 1:q) ./ (d .* d')) + 1e-10I) \ (h ./ d) ./ d
        all(isfinite, γ) || (held = 0; continue)
        for u in 1:q
            @. x -= γ[u] * (DX[u] + DF[u])
        end
        @. x = clamp(x, y - 20, y + 20)
    end
    return maxiter
end

# Bound on log Bethe(M) - F(B) from the concavity of F, as in MatrixPermanents: potentials λ_i + μ_j ≥ ∂F.
function bethe_gap(M, s::Messages)
    n = size(M, 1)
    B = _beliefs!(zeros(n, n), s, M)
    for _ in 1:500
        B ./= sum(B; dims = 2)
        B ./= sum(B; dims = 1)
        sum_error(B) < 1e-13 && break
    end
    logrest = log1p.(-min.(B, 0.5))
    for i in 1:n
        j = argmax(view(B, i, :))
        B[i, j] > 0.5 && (logrest[i, j] = log(max(sum(B[i, l] for l in 1:n if l != j; init = 0.0), 1e-300)))
    end
    g = @. log(M) - log(max(B, 1e-300)) - logrest - 2
    μ = [log(sum(M[i, j] * s.a[i, j] for i in 1:n)) for j in 1:n]
    λ = [maximum(g[i, j] - μ[j] for j in 1:n) for i in 1:n]
    return sum(B[i, j] * (λ[i] + μ[j] - g[i, j]) for i in 1:n, j in 1:n)
end

# One attempt: `warm` plain sweeps, acceleration, then plain sweeps until the result is accepted.
function _attempt(M; warm, memory, maxiter, settle, rounds)
    n = size(M, 1)
    x, y, s = zeros(n, n), zeros(n, n), Messages(n)
    plain!(k) = for _ in 1:k
        _sweep!(y, s, M, x)
        copyto!(x, y)
    end
    plain!(warm)
    used = warm + _accelerate!(x, s, M; tol = 1e-10, maxiter, memory)
    before, after = zeros(n, n), zeros(n, n)
    plain!(1)
    _beliefs!(before, s, M)
    for _ in 1:rounds
        plain!(settle)
        used += settle
        _beliefs!(after, s, M)
        if maximum(abs, after .- before) <= BETHE_CHANGE && sum_error(after) <= BETHE_SUMS
            gap = bethe_gap(M, s)
            gap <= BETHE_GAP && return (; ok = true, P = after, gap, used)
        end
        copyto!(before, after)
    end
    return (; ok = false, P = after, gap = NaN, used)
end

# Too much extrapolation at the start can leave tiny beliefs far off, or end at a wrong permutation. Later
# attempts start with more plain sweeps, which put the beliefs in order first.
const ATTEMPTS = ((warm = 0, memory = 40), (warm = 200, memory = 20), (warm = 1_000, memory = 10))

# Groups of rows and columns joined by a link of the graph on 1:n where i and j are linked if keep[i, j].
function _groups(keep)
    n = size(keep, 1)
    group = zeros(Int, n)
    g = 0
    for start in 1:n
        group[start] == 0 || continue
        g += 1
        group[start] = g
        stack = [start]
        while !isempty(stack)
            i = pop!(stack)
            for j in 1:n
                if group[j] == 0 && (keep[i, j] || keep[j, i])
                    group[j] = g
                    push!(stack, j)
                end
            end
        end
    end
    return [findall(==(k), group) for k in 1:g]
end

# Groups that exchange almost no belief leave their relative scale to rounding error, magnified by the
# inverse of what they exchange, and the certificate of the whole cannot be met. From an uncertified state
# B, solve each group apart. Accepted if every group is certified, the beliefs dropped between groups are
# below SPLIT_LEAK in every row and column, and the result is that of B: B can be a wrong permutation,
# which the separate solutions, started afresh, then contradict.
const SPLIT_LINK = 1e-9
const SPLIT_LEAK = 1e-7
const SPLIT_AGREE = 1e-3

function _split(M, B; kw...)
    all(isfinite, B) || return nothing
    groups = _groups(B .> SPLIT_LINK)
    length(groups) > 1 || return nothing
    P, leak, gap, used = zeros(size(M)), copy(B), 0.0, 0
    for g in groups
        leak[g, g] .= 0
        if length(g) == 1
            P[g, g] .= 1
            continue
        end
        r = nothing
        for how in ATTEMPTS
            r = _attempt(M[g, g]; how..., kw...)
            used += r.used
            r.ok && break
        end
        r.ok || return nothing
        P[g, g] .= r.P
        gap += r.gap
    end
    max(maximum(sum(leak; dims = 1)), maximum(sum(leak; dims = 2))) <= SPLIT_LEAK || return nothing
    maximum(abs, P .- B) <= SPLIT_AGREE || return nothing
    return (; P, gap, used)
end

"""
Bethe marginals of a square matrix with entries ≥ 0. Returns `(; P, status, gap, sweeps)`; `status` is
`:fast`, `:split` when solved in nearly separate groups, `:package` when only MatrixPermanents' solver converged, or `:failed`.
"""
function bethe_marginals(W; attempts = ATTEMPTS, maxiter = 2_000, settle = 40, rounds = 5, fallback = true)
    n = size(W, 1)
    size(W, 2) == n || throw(DimensionMismatch("bethe_marginals needs a square matrix, got $(size(W))"))
    all(w -> isfinite(w) && w >= 0, W) || throw(ArgumentError("bethe_marginals needs finite entries ≥ 0"))
    n == 1 && W[1] > 0 && return (; P = ones(1, 1), status = :fast, gap = 0.0, sweeps = 0)
    used = 0
    if all(>(0), W)                          # zeros need the package's treatment of the support
        M = max.(Matrix{Float64}(W) ./ maximum(W), FLOOR)
        for how in attempts
            r = _attempt(M; how..., maxiter, settle, rounds)
            used += r.used
            r.ok && return (; r.P, status = :fast, r.gap, sweeps = used)
            apart = _split(M, r.P; maxiter, settle, rounds)
            apart === nothing && continue
            return (; apart.P, status = :split, apart.gap, sweeps = used + apart.used)
        end
    end
    fallback || return (; P = fill(NaN, n, n), status = :failed, gap = NaN, sweeps = used)
    r = bethe_permanent(Matrix{Float64}(W))
    return (; P = Matrix(r.beliefs), status = r.converged ? :package : :failed, r.gap, sweeps = used)
end
