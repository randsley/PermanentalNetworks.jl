# The protocol's comparisons: squared error of ridge linear models on quantities centred
# within matched sets. Folds, bootstrap and permutation by group come from the exchange
# experiment's stats.jl, where a "pool" is a matched set here.

include("../exchange/stats.jl")

function centre(X::AbstractVecOrMat, set)
    Z = float.(copy(X))
    for id in unique(set)
        r = findall(==(id), set)
        Z[r, :] .-= mean(Z[r, :]; dims = 1)
    end
    return Z
end

# Squares and pairwise products of the centred, standardised columns, centred again.
nonlinear_terms(X, set, σ) = centre(_products(X ./ σ), set)

struct Ridge
    σ::Vector{Float64}
    β::Vector{Float64}
end
predict(m::Ridge, X) = (X ./ m.σ') * m.β

# X and y are centred within sets, so there is no intercept.
function ridge(X, y, α)
    σ = vec(sqrt.(mean(abs2, X; dims = 1)))
    σ[σ .<= 1e-12] .= 1.0
    Z = X ./ σ'
    return Ridge(σ, (Symmetric(Z'Z ./ length(y)) + α * I) \ (Z'y ./ length(y)))
end

# Mean held-out squared error over folds, for each α.
function cv_error(X, y, fold; alphas = ALPHAS)
    total = zeros(length(alphas))
    for k in unique(fold)
        tr, te = fold .!= k, fold .== k
        for (a, α) in enumerate(alphas)
            total[a] += sum(abs2, y[te] .- predict(ridge(X[tr, :], y[tr], α), X[te, :]))
        end
    end
    return total ./ length(y)
end

function fit_linear(X, y, fold; alphas = ALPHAS)
    α = alphas[argmin(cv_error(X, y, fold; alphas))]
    return ridge(X, y, α), α
end

function verdict2(r)
    r.hi < 0 && return :worse
    r.lo <= 0 && return :not_established
    r.gain < MIN_GAIN && return :below_minimum
    return r.gain >= STRONG_GAIN && r.lo > MIN_GAIN ? :strong : :supported
end

rmse_gain(Δ) = 100 * (1 - sqrt(1 - Δ / 100))

# Share of pairs of networks in the same set that the prediction orders as the outcome does.
function ordering(ŷ, y, set)
    good = total = 0
    for id in unique(set)
        r = findall(==(id), set)
        for a in r, b in r
            (a < b && y[a] != y[b]) || continue
            total += 1
            good += (ŷ[a] - ŷ[b]) * (y[a] - y[b]) > 0
        end
    end
    return good / total
end

# The index of κ with the smallest cross-validated error of P₂, on training sets only.
# B, z and y must already be centred; z has one column per κ.
function choose_kappa(B, z, y, set)
    fold = pool_folds(set, NFOLDS, ANALYSIS_SEED)
    return argmin([minimum(cv_error(hcat(B, z[:, k]), y, fold)) for k in axes(z, 2)])
end

# Adding z to B. Everything is centred; `tr` and `te` hold B, z, y and set.
function compare(tr, te; nboot = NBOOT)
    fold = pool_folds(tr.set, NFOLDS, ANALYSIS_SEED)
    mB, αB = fit_linear(tr.B, tr.y, fold)
    mP, αP = fit_linear(hcat(tr.B, tr.z), tr.y, fold)
    ŷB, ŷP = predict(mB, te.B), predict(mP, hcat(te.B, te.z))
    r = paired_bootstrap(abs2.(te.y .- ŷB), abs2.(te.y .- ŷP), te.set, nboot, ANALYSIS_SEED)
    return (; r.gain, r.lo, r.hi, verdict = verdict2(r), rmse_gain = rmse_gain(r.gain),
            r2_base = 1 - sum(abs2, te.y .- ŷB) / sum(abs2, te.y), alpha_base = αB, alpha_test = αP,
            coef = mP.β[end], order_base = ordering(ŷB, te.y, te.set), order_test = ordering(ŷP, te.y, te.set))
end

# Shuffled control: z permuted within sets, in training and test alike.
function permutation_gains(tr, te; nperm = NPERM)
    rng = Xoshiro(ANALYSIS_SEED)
    fold = pool_folds(tr.set, NFOLDS, ANALYSIS_SEED)
    EB = sum(abs2, te.y .- predict(first(fit_linear(tr.B, tr.y, fold)), te.B))
    return map(1:nperm) do _
        a, b = shuffle_within(tr.z, tr.set, rng), shuffle_within(te.z, te.set, rng)
        m, _ = fit_linear(hcat(tr.B, a), tr.y, fold)
        gain(EB, sum(abs2, te.y .- predict(m, hcat(te.B, b))))
    end
end
control_flagged(g) = count(>(0), g) / length(g) > PERM_SHARE || median(g) > PERM_MEDIAN
