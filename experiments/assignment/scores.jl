# Errors of an estimate P̂ against the exact P, and the scores computed without P.

using Statistics

tv(A, B) = sum(abs, A .- B) / 2 / size(A, 1)              # total variation distance, averaged over rows
row_entropy(Q) = -sum(x -> x > 0 ? x * log(x) : 0.0, Q) / size(Q, 1)

"The protocol's error measures. `zeros` counts estimates of 0 (below 1e-300) where P > 0."
function errors(P̂, P)
    n = size(P, 1)
    on = findall(>(0), P)
    est = max.(P̂[on], LOG_FLOOR)
    bin = clamp.(floor.(Int, 10 .* P̂) .+ 1, 1, 10)
    return (; T = tv(P̂, P), logloss = -sum(P[on] .* log.(est ./ P[on])) / n,
            logabs = mean(abs, log.(est) .- log.(P[on])),
            calibration = sum(b -> abs(sum((P̂ .- P)[bin .== b])), 1:10) / n^2,
            zeros = count(<=(1e-300), P̂[on]))
end

"""
Chen & Liu's 4-cycle score, averaged over entries with weights Q. For entry (i, j) it is √G4, G4 the probability
that a walk without backtracking that leaves along (i, j) uses it again after four steps.
"""
function fourcycle_score(Q)
    n = size(Q, 1)
    C = complement(Q)                        # row sums without one entry; column sums are 1 too
    step(x, c) = c > 0 ? x / c : 0.0
    total = 0.0
    for i in 1:n, j in 1:n
        Q[i, j] > 0 || continue
        g = 0.0
        for k in 1:n, l in 1:n
            (k == i || l == j) && continue
            g += step(Q[k, j], C[i, j]) * step(Q[k, l], C[k, j]) * step(Q[i, l], C[k, l]) * step(Q[i, j], C[i, l])
        end
        total += Q[i, j] * sqrt(min(g, 1.0))
    end
    return total / n
end

"Every method on log weights L (finite entries on a permutation), with the scores."
function approximations(L; score4 = true)
    t1 = @elapsed s = scale(L)
    t2 = @elapsed b = bethe_marginals(exp.(L .+ s.u .+ s.v'))
    t3 = @elapsed h = fractional(L)
    t4 = @elapsed c = corrected(s.Q)
    ok = (sinkhorn = s.ok, bethe = b.status !== :failed, halfway = h.ok, corrected = c.ok)
    P = (sinkhorn = s.Q, bethe = b.P, halfway = h.P, corrected = c.P)
    scores = (; G = tv(b.P, c.P), SB = tv(s.Q, b.P), H = row_entropy(s.Q), top = maximum(s.Q),
              four = score4 ? fourcycle_score(s.Q) : NaN)
    return (; P, ok, scores, bethe_status = b.status, raw_negative = count(<(0), c.C), c.bits,
            seconds = (sinkhorn = t1, bethe = t2, halfway = t3, corrected = t4))
end
