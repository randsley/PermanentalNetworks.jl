# The ideal Bose gas in a three-dimensional harmonic trap (amendment 1): snapshots of N positions, whose weights
# M_ij = exp(-|x_i - x_j|²/(2 sinh u)) have unknown marginals but known averages over snapshots.

const ZETA3 = 1.2020569031595942

struct Trap
    N::Int
    u::Float64
    q::Vector{Float64}                       # weight of a cycle of length k
    choose::Vector{Vector{Float64}}          # cumulative probabilities of the next cycle's length, m particles left
    rings::Vector{Matrix{Float64}}           # Cholesky factor of a ring's precision matrix
    fixed::Float64                           # exact mean share of particles in cycles of length 1 (tr P / N)
    ground::Float64                          # exact condensate fraction
end

function Trap(N::Integer, t::Real)
    u = cbrt(ZETA3 / N) / t
    q = [(-expm1(-k * u))^-3 for k in 1:N]
    logZ = zeros(N + 1)                      # Z_m = (1/m) Σ_k q_k Z_{m-k}
    choose = Vector{Float64}[]
    for m in 1:N
        l = [log(q[k]) + logZ[m - k + 1] for k in 1:m]
        top = maximum(l)
        p = exp.(l .- top)
        logZ[m + 1] = top + log(sum(p)) - log(m)
        push!(choose, cumsum(p ./ sum(p)))
    end
    rings = map(1:N) do k
        D = Matrix{Float64}(I, k, k)
        H = D - circshift(D, (1, 0))
        Matrix(cholesky(Symmetric(2tanh(u / 2) * D + H'H / sinh(u))).U)
    end
    ratio(k) = exp(logZ[N - k + 1] - logZ[N + 1])
    return Trap(N, u, q, choose, rings, q[1] * ratio(1) / N, sum(ratio, 1:N) / N)
end

"Positions of one snapshot, and its own shares from the cycles it was drawn with (unbiased for the exact ones)."
function snapshot(trap::Trap, rng)
    x, left, at = zeros(trap.N, 3), trap.N, 1
    ones_, ground = 0, 0.0
    while left > 0
        k = min(left, searchsortedfirst(trap.choose[left], rand(rng)))
        x[at:at+k-1, :] = UpperTriangular(trap.rings[k]) \ randn(rng, k, 3)
        k == 1 && (ones_ += 1)
        ground += k / trap.q[k]
        at += k
        left -= k
    end
    return (; x, fixed = ones_ / trap.N, ground = ground / trap.N)
end

bose_logweights(trap::Trap, x) =
    [max(-sum(abs2, view(x, i, :) .- view(x, j, :)) / (2sinh(trap.u)), log(FLOOR)) for i in 1:trap.N, j in 1:trap.N]

"Condensate share bᵀĜb / N with Ĝ = P̂ / M."
function condensate(trap::Trap, x, L, P)
    b = [(-expm1(-2trap.u))^0.75 * exp(-(1 - tanh(trap.u / 2)) * sum(abs2, view(x, i, :)) / 2) for i in 1:trap.N]
    return sum(P[i, j] > 0 ? b[i] * b[j] * exp(log(P[i, j]) - L[i, j]) : 0.0 for i in 1:trap.N, j in 1:trap.N) / trap.N
end
