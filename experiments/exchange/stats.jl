# The statistics of the exchange experiment: preprocessing, ridge logistic regression,
# cross-validation grouped by pool, paired bootstrap over pools, within-pool permutation.
# Nothing here knows about networks.

using LinearAlgebra, Random, Statistics

logit(p, clip) = (q = clamp(p, clip, 1 - clip); log(q / (1 - q)))
log1pexp(x) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))
# −y log s(η) − (1 − y) log(1 − s(η)), for y in [0, 1]
logloss(η, y) = log1pexp(η) - y * η

# Predictors: `D` indicators (used as they are), `C` continuous (standardised), `E` extra
# continuous (standardised, never expanded). With `nonlinear`, the squares and pairwise
# products of the standardised `C` are added, and standardised in turn.
struct Predictors
    D::Matrix{Float64}
    C::Matrix{Float64}
    E::Matrix{Float64}
    nonlinear::Bool
end
Predictors(D, C; E = zeros(size(D, 1), 0), nonlinear = false) = Predictors(D, C, E, nonlinear)

struct Scale
    μ::Matrix{Float64}
    σ::Matrix{Float64}
end
function Scale(X::AbstractMatrix)
    σ = std(X; dims = 1, corrected = false)
    σ[σ .<= 1e-12] .= 1.0                    # a constant column becomes zero
    return Scale(mean(X; dims = 1), σ)
end
(s::Scale)(X) = (X .- s.μ) ./ s.σ

_products(Z) = reduce(hcat, [Z[:, a] .* Z[:, b] for a in axes(Z, 2) for b in a:size(Z, 2)];
                      init = zeros(size(Z, 1), 0))

# The design matrix (intercept first) as a function of the rows, with every mean and
# standard deviation taken from the `train` rows of `F`.
function design(F::Predictors, train)
    sC, sE = Scale(F.C[train, :]), Scale(F.E[train, :])
    sQ = F.nonlinear ? Scale(_products(sC(F.C[train, :]))) : nothing
    return function (G::Predictors, rows)
        Z = sC(G.C[rows, :])
        Q = F.nonlinear ? sQ(_products(Z)) : zeros(length(rows), 0)
        return hcat(ones(length(rows)), G.D[rows, :], Z, Q, sE(G.E[rows, :]))
    end
end

# Minimise mean log loss + (α/2)‖β without the intercept‖² by Newton's method with step
# halving. Strictly convex for α > 0 once y is not constant.
function ridge_logistic(X, y, α; β = zeros(size(X, 2)), tol = 1e-9, maxiter = 100)
    α > 0 || throw(ArgumentError("α must be positive; got $α"))
    0 < mean(y) < 1 || throw(ArgumentError("every outcome is the same: nothing to fit"))
    n, k = size(X)
    R = Diagonal([0.0; fill(float(α), k - 1)])
    objective(b, η) = sum(logloss.(η, y)) / n + dot(b, R, b) / 2
    β = copy(β)
    η = X * β
    f = objective(β, η)
    for _ in 1:maxiter
        s = @. 1 / (1 + exp(-η))
        g = X' * (s .- y) ./ n .+ R * β
        norm(g, Inf) <= tol && return β
        H = Symmetric(X' * (X .* (s .* (1 .- s))) ./ n + R)
        step = cholesky(H + 1e-12I) \ g
        t = 1.0
        while true
            b = β .- t .* step
            ηb = X * b
            fb = objective(b, ηb)
            if fb <= f + 1e-14
                β, η, f = b, ηb, fb
                break
            end
            t /= 2
            t > 1e-10 || error("ridge_logistic: no descent (gradient $(norm(g, Inf)))")
        end
    end
    error("ridge_logistic did not converge in $maxiter iterations")
end

# fold[i] for every row; all rows of one pool share a fold.
function pool_folds(pool, k, seed)
    ids = shuffle(Xoshiro(seed), unique(pool))
    length(ids) >= k || throw(ArgumentError("$(length(ids)) pools cannot fill $k folds"))
    of = Dict(id => mod1(j, k) for (j, id) in enumerate(ids))
    return [of[p] for p in pool]
end

# Mean held-out log loss over the folds, for each α.
function cv_loss(F::Predictors, y, fold, alphas)
    total = zeros(length(alphas))
    for k in unique(fold)
        tr, te = findall(!=(k), fold), findall(==(k), fold)
        X = design(F, tr)
        Xtr, Xte = X(F, tr), X(F, te)
        β = zeros(size(Xtr, 2))
        for a in sortperm(collect(alphas); rev = true)     # warm start from more ridge
            β = ridge_logistic(Xtr, y[tr], alphas[a]; β)
            total[a] += sum(logloss.(Xte * β, y[te]))
        end
    end
    return total ./ length(y)
end

# Tune α on the training rows, refit on all of them, and return the test rows' losses.
function fit_and_score(Ftr, ytr, fold, Fte, yte, alphas)
    cv = cv_loss(Ftr, ytr, fold, alphas)
    α = alphas[argmin(cv)]
    X = design(Ftr, eachindex(ytr))
    β = ridge_logistic(X(Ftr, eachindex(ytr)), ytr, α)
    return (; loss = logloss.(X(Fte, eachindex(yte)) * β, yte), α, cv = minimum(cv), β)
end

gain(LB, LT) = 100 * (LB - LT) / LB

# Relative gain of test over base with a percentile interval from resampling whole pools.
# `equalpools` gives each pool the same weight instead of each pair.
function paired_bootstrap(lossB, lossT, pool, nboot, seed; equalpools = false, level = 0.95)
    ids = unique(pool)
    at = Dict(id => j for (j, id) in enumerate(ids))
    b, t, m = zeros(length(ids)), zeros(length(ids)), zeros(length(ids))
    for i in eachindex(pool)
        j = at[pool[i]]
        b[j] += lossB[i]; t[j] += lossT[i]; m[j] += 1
    end
    equalpools && (b ./= m; t ./= m)
    rng = Xoshiro(seed)
    Δ = map(1:nboot) do _
        sb = st = 0.0
        for _ in eachindex(ids)
            j = rand(rng, eachindex(ids))
            sb += b[j]; st += t[j]
        end
        gain(sb, st)
    end
    lo, hi = quantile(Δ, [(1 - level) / 2, (1 + level) / 2])
    return (; gain = gain(sum(b), sum(t)), lo, hi)
end

# x with its values shuffled among the rows of each pool.
function shuffle_within(x, pool, rng)
    z = copy(x)
    for id in unique(pool)
        rows = findall(==(id), pool)
        z[rows] = x[shuffle(rng, rows)]
    end
    return z
end

# The protocol's decision rule.
function verdict(r; mingain)
    r.hi < 0 && return :worse
    r.lo <= 0 && return :not_established
    r.gain < mingain && return :below_minimum
    return r.lo > mingain ? :strong : :supported
end
