# The protocol's comparisons, from the table of pairs.

function nreps(t, cap)
    r = 1
    while haskey(t, "unmatched_$(cap)_$(r + 1)")
        r += 1
    end
    return r
end

# The analysed pairs of one split: those on a cycle within the cap.
function sample(t, split, cap)
    ncyc = [num(t, "cyc_$l") for l in 2:max(3, cap)]
    keep = findall((t["split"] .== split) .& (sum(ncyc[1:(cap - 1)]) .> 0))
    is(name, levels) = reduce(hcat, [Float64.(t[name][keep] .== l) for l in levels])
    D = hcat(is("patient_blood", ("A", "B", "AB")), is("donor_blood", ("A", "B", "AB")),
             is("pra", ("medium", "high")), num(t, "female")[keep], num(t, "spouse")[keep])
    C = log1p.(reduce(hcat, [x[keep] for x in [[num(t, "indeg"), num(t, "outdeg")]; ncyc]]))
    ys = reduce(hcat, [num(t, "unmatched_$(cap)_$r")[keep] for r in 1:nreps(t, cap)])
    P = reduce(hcat, [logit.(num(t, "p_$k")[keep], CLIP) for k in eachindex(KAPPAS)])
    top = cap == PRIMARY_CAP ? num(t, "ceiling_$cap")[keep] : fill(NaN, length(keep))
    return (; pool = t["pool"][keep], cyc = sum(ncyc[1:(cap - 1)])[keep], D, C, P, ys,
            y = ys[:, 1], top = logit.(top, CLIP))
end

col(x) = reshape(x, :, 1)
base_predictors(s, base; nonlinear = false) =
    Predictors(s.D, base === :A ? zeros(length(s.y), 0) : s.C; nonlinear)
with_p(F::Predictors, x) = Predictors(F.D, F.C, col(x), F.nonlinear)

# The index of κ with the smallest cross-validated loss of the test model, on the
# training pools at the primary cap.
function choose_kappa(train; nfolds = NFOLDS)
    fold = pool_folds(train.pool, nfolds, ANALYSIS_SEED)
    B = base_predictors(train, :B)
    return argmin([minimum(cv_loss(with_p(B, train.P[:, k]), train.y, fold, ALPHAS))
                   for k in eachindex(KAPPAS)])
end

# Adding logit pᵢᵢ at KAPPAS[k] to a baseline, scored on the test pools. `relabelled`
# averages the outcome over every relabelling; `ceiling` uses the capped ensemble's pᵢᵢ
# instead, as a reference.
function analyse(t, cap, k; base = :B, nonlinear = false, equalpools = false, relabelled = false,
                 ceiling = false, nfolds = NFOLDS, nboot = NBOOT)
    tr, te = sample(t, "train", cap), sample(t, "test", cap)
    y(s) = relabelled ? vec(mean(s.ys; dims = 2)) : s.y
    x(s) = ceiling ? s.top : s.P[:, k]
    fold = pool_folds(tr.pool, nfolds, ANALYSIS_SEED)
    Btr, Bte = base_predictors(tr, base; nonlinear), base_predictors(te, base; nonlinear)
    B = fit_and_score(Btr, y(tr), fold, Bte, y(te), ALPHAS)
    T = fit_and_score(with_p(Btr, x(tr)), y(tr), fold, with_p(Bte, x(te)), y(te), ALPHAS)
    r = paired_bootstrap(B.loss, T.loss, te.pool, nboot, ANALYSIS_SEED; equalpools)
    return (; r.gain, r.lo, r.hi, verdict = verdict(r; mingain = MIN_GAIN), loss_base = mean(B.loss),
            loss_test = mean(T.loss), alpha_base = B.α, alpha_test = T.α, coef = T.β[end],
            ntrain = length(tr.y), ntest = length(te.y))
end

# The gain when logit pᵢᵢ is shuffled within pools, in training and test alike, with every
# model tuned and fitted again.
function permutation_gains(t, cap, k; nperm = NPERM, nfolds = NFOLDS)
    tr, te = sample(t, "train", cap), sample(t, "test", cap)
    fold = pool_folds(tr.pool, nfolds, ANALYSIS_SEED)
    Btr, Bte = base_predictors(tr, :B), base_predictors(te, :B)
    LB = sum(fit_and_score(Btr, tr.y, fold, Bte, te.y, ALPHAS).loss)
    g = zeros(nperm)
    Threads.@threads for j in 1:nperm
        rng = Xoshiro(ANALYSIS_SEED + j)
        xtr = shuffle_within(tr.P[:, k], tr.pool, rng)
        xte = shuffle_within(te.P[:, k], te.pool, rng)
        g[j] = gain(LB, sum(fit_and_score(with_p(Btr, xtr), tr.y, fold, with_p(Bte, xte), te.y,
                                          ALPHAS).loss))
    end
    return g
end
control_flagged(g) = count(>(0), g) / length(g) > PERM_SHARE || median(g) > PERM_MEDIAN
