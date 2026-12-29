# Ridge regression with two penalties, tuned by cross-validation over matched sets, on
# quantities centred within sets. Everything is computed from sums over folds, so a grid of
# penalties costs little more than one fit.

include("../contagion/analysis.jl")

struct Sums
    XX::Matrix{Float64}
    Xy::Vector{Float64}
    yy::Float64
    n::Int
end
Sums(X, y) = Sums(X'X, X'y, sum(abs2, y), length(y))
Base.:-(a::Sums, b::Sums) = Sums(a.XX .- b.XX, a.Xy .- b.Xy, a.yy - b.yy, a.n - b.n)

# Coefficients minimising mean squared error + Σ α[group[j]] (σ_j b_j)², σ_j the root mean
# square of column j. A constant column gets none.
function ridge2(s::Sums, group, αs)
    v = diag(s.XX) ./ s.n
    σ = [x <= 1e-24 ? 1.0 : sqrt(x) for x in v]
    R = s.XX ./ s.n ./ (σ .* σ')
    for j in eachindex(group)
        R[j, j] += αs[group[j]]
    end
    return (cholesky!(Symmetric(R)) \ (s.Xy ./ s.n ./ σ)) ./ σ
end
squared_error(s::Sums, b) = s.yy - 2dot(b, s.Xy) + dot(b, s.XX, b)

# Tuned penalties (one per group), their cross-validated error, and the refitted coefficients.
function fit2(X, y, group, fold; alphas = ALPHAS)
    all_rows = Sums(X, y)
    held = [Sums(X[fold .== k, :], y[fold .== k]) for k in unique(fold)]
    kept = [all_rows - h for h in held]
    grid = vec([(a, b) for a in alphas, b in (2 in group ? alphas : alphas[1:1])])
    cv = [sum(squared_error(h, ridge2(t, group, αs)) for (h, t) in zip(held, kept)) / length(y) for αs in grid]
    best = argmin(cv)
    return (; b = ridge2(all_rows, group, grid[best]), alphas = grid[best], cv = cv[best])
end

# Columns with the penalty group of each: 1 for the 11 measures and the tested predictors, 2
# for every other comparator term; regime terms go with their column.
struct Block
    X::Matrix{Float64}
    group::Vector{Int}
end
Base.hcat(a::Block, b::Block...) = Block(hcat(a.X, (c.X for c in b)...), vcat(a.group, (c.group for c in b)...))
rows(b::Block, w) = Block(b.X[w, :], b.group)

# x centred within sets, and its products with quantities constant within a set.
function regime_block(x, group, d)
    c = centre(reshape(x, size(x, 1), :), d.set)
    return Block(hcat(c, c .* d.s, c .* d.λ, c .* d.β), fill(group, 4size(c, 2)))
end

const LADDER = (:C1, :C2, :C3, :C4, :C5)
# What each comparator adds to the one before. Counts enter as they are and as logarithms.
function steps(d)
    counts(names) = (x = d.F[:, [findfirst(==(f), FEATURES) for f in names]]; hcat(x, log1p.(x)))
    plain(names) = d.F[:, [findfirst(==(f), FEATURES) for f in names]]
    return (; C1 = regime_block(d.B, 1, d), C2 = regime_block(counts(CYCLES), 2, d),
            C3 = regime_block(counts(TRACES), 2, d), C4 = regime_block(plain(SPECTRAL), 2, d),
            C5 = regime_block(hcat(counts(SHARED), plain(UNEVEN)), 2, d))
end
ladder(d, upto = :C5) = (s = steps(d); hcat((s[c] for c in LADDER[1:findfirst(==(upto), LADDER)])...))

# Question 2. The whole interval decides, whatever the estimate.
function equivalence(r)
    below, above = r.hi < EQUIVALENCE, r.lo > MIN_GAIN
    return below && above ? :small_gain : below ? :equivalent : above ? :exact_adds : :inconclusive
end

# The tested columns less what the comparator predicts of them, by least squares on the training
# rows. The two together span the same models as before. But log Zλ is nearly a combination of
# the comparator's columns, and with it entered as it is, using the small remainder takes large
# coefficients that cancel, which ridge regression suppresses: true gains were halved.
function remainder(base, z, base_te, z_te)
    s = Sums(base.X, z.X[:, 1])
    v = sqrt.(max.(diag(s.XX) ./ s.n, 0))
    v[v .<= 1e-12] .= 1
    R = cholesky!(Symmetric(s.XX ./ s.n ./ (v .* v') + 1e-9I))
    coef = (R \ (base.X' * z.X ./ s.n ./ v)) ./ v
    return Block(z.X .- base.X * coef, z.group), Block(z_te.X .- base_te.X * coef, z_te.group)
end

# The gain of adding the block `z` to `base`, both given for training and test sets.
function nested(base, z, y, set, base_te, z_te, y_te, set_te; nboot = NBOOT, groups_te = nothing)
    fold = pool_folds(set, NFOLDS, ANALYSIS_SEED)
    z, z_te = remainder(base, z, base_te, z_te)
    f = fit2(base.X, y, base.group, fold)
    P = hcat(base, z)
    g = fit2(P.X, y, P.group, fold)
    eB, eP = abs2.(y_te .- base_te.X * f.b), abs2.(y_te .- hcat(base_te, z_te).X * g.b)
    score(w) = paired_bootstrap(eB[w], eP[w], set_te[w], nboot, ANALYSIS_SEED)
    r = score(eachindex(y_te))
    out = (; r.gain, r.lo, r.hi, q1 = verdict2(r), q2 = equivalence(r), r2_base = 1 - sum(eB) / sum(abs2, y_te),
           alpha1 = g.alphas[1], alpha2 = g.alphas[2])
    return groups_te === nothing ? out : (out, [score(findall(==(k), groups_te)) for k in sort(unique(groups_te))])
end

# Gradient-boosted regression trees on squared error: histograms of equal-count bins, trees of
# fixed depth, and the number of trees chosen on held-out folds.
struct Tree
    feature::Vector{Int}                 # node j splits into 2j and 2j + 1; 0: no split
    bin::Vector{Int}
    value::Vector{Float64}
end
const NBINS = 32
bin_edges(X) = [unique(quantile(x, (1:(NBINS - 1)) ./ NBINS)) for x in eachcol(X)]
binned(X, edges) = [UInt8(searchsortedfirst(edges[j], X[i, j])) for i in axes(X, 1), j in axes(X, 2)]

function grow_tree(Q, r; depth, minleaf)
    n, p = size(Q)
    t = Tree(zeros(Int, 2^(depth + 1) - 1), zeros(Int, 2^(depth + 1) - 1), zeros(2^(depth + 1) - 1))
    members = Dict(1 => collect(1:n))
    S, N = zeros(NBINS), zeros(Int, NBINS)
    for node in 1:(2^(depth + 1) - 1)
        w = pop!(members, node, nothing)
        w === nothing && continue
        total = sum(@view r[w])
        t.value[node] = total / length(w)
        node >= 2^depth && continue
        best = total^2 / length(w) + 1e-12
        for j in 1:p
            fill!(S, 0.0); fill!(N, 0)
            @inbounds for i in w
                b = Q[i, j]
                S[b] += r[i]; N[b] += 1
            end
            a, m = 0.0, 0
            for b in 1:(NBINS - 1)
                a += S[b]; m += N[b]
                (m >= minleaf && length(w) - m >= minleaf) || continue
                g = a^2 / m + (total - a)^2 / (length(w) - m)
                g > best && ((best, t.feature[node], t.bin[node]) = (g, j, b))
            end
        end
        j = t.feature[node]
        j == 0 && continue
        left = Q[w, j] .<= t.bin[node]
        members[2node], members[2node + 1] = w[left], w[.!left]
    end
    return t
end
function tree_value(t::Tree, Q, i)
    node = 1
    while t.feature[node] != 0
        node = 2node + (Q[i, t.feature[node]] > t.bin[node])
    end
    return t.value[node]
end

# Predictions for the rows of Qte after each tree.
function boost(Q, y, Qte; ntrees, depth = 4, rate = 0.05, minleaf = 20)
    f, g = zeros(length(y)), zeros(size(Qte, 1))
    path = zeros(size(Qte, 1), ntrees)
    for k in 1:ntrees
        t = grow_tree(Q, y .- f; depth, minleaf)
        f .+= rate .* [tree_value(t, Q, i) for i in axes(Q, 1)]
        g .+= rate .* [tree_value(t, Qte, i) for i in axes(Qte, 1)]
        path[:, k] = g
    end
    return path
end

# Test predictions, centred within sets, with the number of trees tuned on training sets.
function boosted(X, y, set, Xte, set_te; ntrees = 400)
    edges = bin_edges(X)
    Q, Qte = binned(X, edges), binned(Xte, edges)
    fold = pool_folds(set, 5, ANALYSIS_SEED)
    err = zeros(ntrees, 5)
    Threads.@threads for k in 1:5
        tr, te = fold .!= k, fold .== k
        P = centre(boost(Q[tr, :], y[tr], Q[te, :]; ntrees), set[te])
        err[:, k] = vec(sum(abs2, y[te] .- P; dims = 1))
    end
    m = argmin(vec(sum(err; dims = 2)))
    return centre(boost(Q, y, Qte; ntrees = m)[:, m], set_te), m
end
