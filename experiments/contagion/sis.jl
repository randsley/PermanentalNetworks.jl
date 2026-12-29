# Continuous-time SIS on a directed network: i → j lets i infect j at rate β; every infected
# vertex recovers at rate 1. Exact simulation, and the exact answer for tiny networks.

using LinearAlgebra, Random, Statistics

outneighbours(A) = [findall(!iszero, A[i, :]) for i in axes(A, 1)]

# One run from the infected set `start`. The integral of the infected fraction over
# [burnin, horizon] divided by its length, and whether the infection is alive at the end.
# Each infected vertex acts at rate 1 + β kmax; actions on absent edges or infected
# neighbours do nothing, which leaves the process unchanged.
function sis_run(out, β, start, burnin, horizon, rng)
    n = length(out)
    kmax = maximum(length, out)
    infected = collect(start)
    where = zeros(Int, n)
    for (k, i) in enumerate(infected)
        where[i] = k
    end
    rate = 1 + β * kmax
    t, area = 0.0, 0.0
    while !isempty(infected)
        m = length(infected)
        s = t + randexp(rng) / (m * rate)
        area += m * max(0.0, min(s, horizon) - max(t, burnin))
        s >= horizon && return area / (n * (horizon - burnin)), true
        t = s
        i = infected[rand(rng, 1:m)]
        if rand(rng) * rate < 1
            last = infected[end]
            infected[where[i]] = last
            where[last] = where[i]
            where[i] = 0
            pop!(infected)
        else
            e = rand(rng, 1:kmax)
            e <= length(out[i]) || continue
            j = out[i][e]
            if where[j] == 0
                push!(infected, j)
                where[j] = length(infected)
            end
        end
    end
    return area / (n * (horizon - burnin)), false
end

# `runs` independent runs, each with its own stream. Unconditional mean prevalence with its
# standard error, the share extinct by the horizon, and the mean over surviving runs.
function sis(A, β; runs = NRUNS, seed, burnin = BURNIN, horizon = HORIZON, share = 1.0)
    n = size(A, 1)
    out = outneighbours(A)
    x, alive = zeros(runs), falses(runs)
    for r in 1:runs
        rng = Xoshiro(seed * 10_000 + r)
        start = share == 1 ? (1:n) : randperm(rng, n)[1:round(Int, share * n)]
        x[r], alive[r] = sis_run(out, β, start, burnin, horizon, rng)
    end
    return (; prevalence = mean(x), stderr = std(x) / sqrt(runs), extinct = 1 - mean(alive),
            surviving = any(alive) ? mean(x[alive]) : NaN)
end

# The expected unconditional prevalence and extinction probability from the 2ⁿ-state master
# equation, starting with everyone infected.
function sis_exact(A, β; burnin = BURNIN, horizon = HORIZON)
    n = size(A, 1)
    n <= 7 || throw(ArgumentError("sis_exact is for at most 7 vertices"))
    N = 2^n
    Q = zeros(N, N)                                    # Q[new, old]
    for s in 0:(N - 1), j in 1:n
        bit = 1 << (j - 1)
        rate = s & bit != 0 ? 1.0 : β * sum(A[i, j] for i in 1:n if s & (1 << (i - 1)) != 0; init = 0)
        Q[(s ⊻ bit) + 1, s + 1] += rate
        Q[s + 1, s + 1] -= rate
    end
    f = [count_ones(s) / n for s in 0:(N - 1)]
    p = exp(Q * burnin)[:, end]
    # d/dt (p, ∫ f·p) is linear too.
    G = exp([Q zeros(N); f' 0.0] * (horizon - burnin))
    final = G * [p; 0.0]
    return (; prevalence = final[end] / (horizon - burnin), extinct = final[1])
end
