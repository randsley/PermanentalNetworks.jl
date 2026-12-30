# One row per matrix.

const PER_METHOD = (:T, :logloss, :logabs, :calibration, :zeros)

exact_new(family, Q) = family === :bands ? band_marginals(Q) : exact_marginals(Q)

const ZERO_LEAK = 1e-12                      # largest belief allowed on an entry that is 0

"""
Bethe marginals of a matrix with zeros (amendment 2): the accelerated solver on W with its zeros raised to 1e-250, kept
if it is certified and leaves next to nothing on them; otherwise `bethe_permanent` on W itself.
"""
function bethe_with_zeros(W)
    zero_ = W .== 0
    any(zero_) || return bethe_marginals(W)
    r = bethe_marginals(max.(W, FLOOR); fallback = false)
    (r.status === :failed || maximum(r.P[zero_]) > ZERO_LEAK) && return bethe_marginals(W)
    r.P[zero_] .= 0
    return r
end

"The seven approximations. `ok` tells which converged; the average needs both of its parts."
function all_methods(L)
    solve(γ) = fractional(L; γ, tol = FRACTIONAL_TOL, maxiter = FRACTIONAL_MAXITER)
    t0 = @elapsed s = scale(L)
    tb = @elapsed b = bethe_with_zeros(exp.(L .+ s.u .+ s.v'))
    tc = @elapsed c = corrected(s.Q)
    th = @elapsed h = solve(0.5)
    t75 = @elapsed g75 = solve(0.75)
    t90 = @elapsed g90 = solve(0.9)
    okb = b.status !== :failed
    P = (; sinkhorn = s.Q, halfway = h.P, g75 = g75.P, g90 = g90.P, bethe = b.P, corrected = c.P, average = (b.P .+ c.P) ./ 2)
    ok = (; sinkhorn = s.ok, halfway = h.ok, g75 = g75.ok, g90 = g90.ok, bethe = okb, corrected = c.ok, average = okb && c.ok)
    seconds = (; sinkhorn = t0, halfway = th, g75 = t75, g90 = t90, bethe = t0 + tb, corrected = t0 + tc, average = t0 + tb + tc)
    return (; P, ok, seconds, b.status)
end

function averaged_row(split, family, n, k)
    seed = averaged_seed(split, family, n, k)
    m = draw_new(family, n, seed)
    a = all_methods(m.L)
    sec_exact = @elapsed P = exact_new(family, a.P.sinkhorn)
    e = map(p -> errors(p, P), a.P)
    named(prefix, x) = (; (Symbol(prefix, "_", y) => x[y] for y in COMPARED)...)
    return merge((; split, family, n, seed, m.β, H = row_entropy(a.P.sinkhorn), Hexact = row_entropy(P), sums = sum_error(P)),
                 (; (Symbol(x, "_", y) => e[y][x] for y in COMPARED for x in PER_METHOD)...),
                 named("ok", a.ok), (; bethe_status = a.status, sec_exact), named("sec", a.seconds))
end

function averaged_rows(split, cells, m)
    jobs = [(f, n, k) for (f, n) in cells for k in 1:m]
    rows = Vector{Any}(undef, length(jobs))
    Threads.@threads :greedy for i in eachindex(jobs)
        rows[i] = averaged_row(split, jobs[i]...)
    end
    return identity.(rows)
end
