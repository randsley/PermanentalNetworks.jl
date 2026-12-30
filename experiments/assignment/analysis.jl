# The predictor of log T and the three decisions.

using LinearAlgebra, Random, Statistics

# Terms of a predictor: log n, and a quadratic in the others. Two tuning sizes cannot fix a curvature in n.
# The baseline is as flexible as the test model, so that a gain is information and not flexibility.
_floorlog(x) = log(max(x, T_FLOOR))
baseline_inputs(d) = [d.H d.top _floorlog.(d.SB)]
test_inputs(d) = [baseline_inputs(d) _floorlog.(d.G)]
function design(d, inputs)
    Z = inputs(d)
    q = size(Z, 2)
    return hcat(log.(d.n), Z, [Z[:, a] .* Z[:, b] for a in 1:q for b in a:q]...)
end
outcome(d) = _floorlog.(d.T)

struct Ridge
    centre::Matrix{Float64}
    spread::Matrix{Float64}
    coef::Vector{Float64}
    level::Float64
    penalty::Float64
end
function fit_ridge(X, y, penalty)
    centre, spread = mean(X; dims = 1), std(X; dims = 1)
    spread[spread .< 1e-12] .= 1
    Z = (X .- centre) ./ spread
    coef = (Z'Z / length(y) + penalty * I) \ (Z' * (y .- mean(y)) / length(y))
    return Ridge(centre, spread, coef, mean(y), penalty)
end
predict(m::Ridge, X) = m.level .+ ((X .- m.centre) ./ m.spread) * m.coef

"Ridge with the penalty chosen by cross-validation; folds are drawn within the tuning matrices."
function tuned_ridge(X, y; seed = 1)
    fold = shuffle(Xoshiro(seed), [mod1(i, FOLDS) for i in eachindex(y)])
    loss(λ) = sum(1:FOLDS) do f
        out = fold .== f
        sum(abs2, y[out] .- predict(fit_ridge(X[.!out, :], y[.!out], λ), X[out, :]))
    end
    return fit_ridge(X, y, PENALTIES[argmin(loss.(PENALTIES))])
end

subset(d, w) = map(x -> x[w], d)             # d: a NamedTuple of columns
shuffled(d, rng) = merge(d, (; G = _shuffle_within(d.G, d.family, d.n, rng)))
function _shuffle_within(x, family, n, rng)
    y = copy(x)
    for g in unique(zip(family, n))
        w = findall(i -> (family[i], n[i]) == g, eachindex(x))
        y[w] = x[shuffle(rng, w)]
    end
    return y
end

"Decision 1: percent fall in mean squared error from adding G, the unseen families weighted equally."
function decision1(tuning, test; nboot = NBOOT, seed = 2)
    y = outcome(tuning)
    base, full = tuned_ridge(design(tuning, baseline_inputs), y), tuned_ridge(design(tuning, test_inputs), y)
    t = subset(test, findall(in(UNSEEN_FAMILIES), test.family))
    e0 = abs2.(outcome(t) .- predict(base, design(t, baseline_inputs)))
    e1 = abs2.(outcome(t) .- predict(full, design(t, test_inputs)))
    groups = [findall(==(f), t.family) for f in UNSEEN_FAMILIES]
    all(!isempty, groups) || error("decision 1 needs test matrices of every unseen family")
    gain(ws) = 100 * (1 - sum(w -> mean(view(e1, w)), ws) / sum(w -> mean(view(e0, w)), ws))
    rng = Xoshiro(seed)
    boot = [gain([rand(rng, w, length(w)) for w in groups]) for _ in 1:nboot]
    lo, hi = quantile(boot, (0.025, 0.975))
    Δ = gain(groups)
    return (; gain = Δ, lo, hi, verdict = Δ >= GAIN_MARK && lo > 0 ? :supported : :not_established,
            by_family = [f => gain([w]) for (f, w) in zip(UNSEEN_FAMILIES, groups)], base, full)
end

"Decision 2: the threshold on predicted log T that catches 95 % of the wrong tuning matrices, on each unseen family."
function decision2(model::Ridge, tuning, test)
    wrong = tuning.T .> ERROR_MARK
    any(wrong) || error("decision 2: no tuning matrix has T above $ERROR_MARK")
    p = sort(predict(model, design(tuning, test_inputs))[wrong])
    cut = p[length(p) - ceil(Int, CATCH_TUNING * length(p)) + 1]     # the highest that still catches 95 %
    families = map(UNSEEN_FAMILIES) do f
        t = subset(test, findall(==(f), test.family))
        flag, bad = predict(model, design(t, test_inputs)) .>= cut, t.T .> ERROR_MARK
        testable = min(count(bad), count(!, bad)) >= MIN_SIDE
        caught, false_alarm = mean(flag[bad]), mean(flag[.!bad])
        (; family = f, wrong = count(bad), right = count(!, bad), caught, false_alarm,
         verdict = !testable ? :not_testable : caught >= CATCH_TEST && false_alarm <= FLAG_LIMIT ? :usable : :not_usable)
    end
    overall = any(x -> x.verdict === :not_usable, families) ? :not_usable :
              any(x -> x.verdict === :not_testable, families) ? :not_testable : :usable
    return (; cut, families, verdict = overall)
end

# Upper quantile of the standard normal, by bisection on erfc's series-free form: enough digits for a bound.
function normal_quantile(p)
    cdf(x) = 0.5 + sum(k -> exp(-((x * (k - 0.5) / 2000)^2) / 2), 1:2000) * x / 2000 / sqrt(2π)
    lo, hi = 0.0, 10.0
    for _ in 1:60
        mid = (lo + hi) / 2
        cdf(mid) < p ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""
Decision 3, one cell: is Bethe's average bias larger than the average error the model predicts? `y` holds
tr P̂ / N, `c` the snapshot's own share (mean `f`), `predicted` the predicted T.
"""
function bias_against_warning(y, c, f, predicted; tests = 18)
    b = cov(y, c) / var(c)
    r = y .- b .* (c .- f) .- f
    z = normal_quantile(1 - 0.05 / tests)
    lower(s) = (d = s .* r .- predicted; mean(d) - z * std(d) / sqrt(length(d)))
    return (; bias = mean(r), se = std(r) / sqrt(length(r)), predicted = mean(predicted), over = lower(1), under = lower(-1),
            contradicted = max(lower(1), lower(-1)) > 0)
end

"Turns predicted log T into T: the mean of exp(residual) on the tuning matrices."
smearing(model::Ridge, tuning) = mean(exp.(outcome(tuning) .- predict(model, design(tuning, test_inputs))))
