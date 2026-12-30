# Exact marginals: P_ij = W_ij per(W without i, j) / per(W).

"""
By dynamic programming over column subsets, forward and backward, n ≤ 20. Sums of non-negative terms only, so
every P_ij is accurate relative to its own size. `W` should be roughly balanced (its Sinkhorn scaling is best).
"""
function exact_marginals(W)
    n = size(W, 1)
    size(W, 2) == n || throw(DimensionMismatch("exact_marginals needs a square matrix, got $(size(W))"))
    n <= 20 || throw(ArgumentError("exact_marginals stops at 20 rows, got $n"))
    full = (1 << n) - 1
    f, b = zeros(full + 1), zeros(full + 1)   # rows 1:|S| on columns S; the other rows on the other columns
    f[1] = b[full + 1] = 1.0
    @inbounds for S in 0:full
        f[S + 1] == 0 && continue
        i = count_ones(S) + 1
        i > n && continue
        for j in 1:n
            bit = 1 << (j - 1)
            S & bit == 0 && (f[(S | bit) + 1] += f[S + 1] * W[i, j])
        end
    end
    per = f[full + 1]
    per > 0 && isfinite(per) || throw(ArgumentError("exact_marginals: the permanent is $per"))
    P = zeros(n, n)
    @inbounds for S in full:-1:0
        i = count_ones(S) + 1
        i > n && continue
        t = 0.0
        for j in 1:n
            bit = 1 << (j - 1)
            S & bit == 0 || continue
            w = W[i, j] * b[(S | bit) + 1]
            t += w
            P[i, j] += f[S + 1] * w
        end
        b[S + 1] = t
    end
    return P ./ per
end

"""
Exact marginals of a matrix of 2 or 3 blocks: entry w[a, b] for a row of group a (of `rows[a]`) and a column of
group b (of `cols[b]`). Sums over the tables T of numbers of matches between groups, with weight Π w^T / T!.
Returns the marginal of one entry of each block.
"""
function block_marginals(w, rows, cols)
    K = length(rows)
    K in (2, 3) && length(cols) == K && size(w) == (K, K) || throw(ArgumentError("block_marginals needs 2 or 3 groups"))
    sum(rows) == sum(cols) || throw(ArgumentError("block_marginals: $(sum(rows)) rows and $(sum(cols)) columns"))
    n = sum(rows)
    lf = cumsum([0.0; log.(1:n)])
    lw = log.(w)
    if K == 2
        ts = max(0, rows[1] - cols[2]):min(rows[1], cols[1])
        l = map(ts) do t
            T = [t rows[1]-t; cols[1]-t rows[2]-cols[1]+t]
            sum(T[a, b] * lw[a, b] - lf[T[a, b] + 1] for a in 1:2, b in 1:2)
        end
        p = exp.(l .- maximum(l))
        m = sum(p .* ts) / sum(p)
        E = [m rows[1]-m; cols[1]-m rows[2]-cols[1]+m]
        return E ./ (rows .* cols')
    end
    # log weight of a row group whose matches are (s, t, r - s - t)
    part(a, s, t) = (q = rows[a] - s - t; s * lw[a, 1] + t * lw[a, 2] + q * lw[a, 3] - lf[s + 1] - lf[t + 1] - lf[q + 1])
    table(a) = [s + t <= rows[a] && s <= cols[1] && t <= cols[2] && rows[a] - s - t <= cols[3] ? part(a, s, t) : -Inf
                for s in 0:cols[1], t in 0:cols[2]]
    F = [(l = table(a); exp.(l .- maximum(l))) for a in 1:3]
    E, total = zeros(3, 3), 0.0
    for t1 in 0:cols[2], s1 in 0:cols[1]
        f1 = F[1][s1 + 1, t1 + 1]
        f1 == 0 && continue
        sub, subs, subt = 0.0, 0.0, 0.0
        @inbounds for t2 in 0:(cols[2] - t1), s2 in 0:(cols[1] - s1)
            p = F[2][s2 + 1, t2 + 1] * F[3][cols[1] - s1 - s2 + 1, cols[2] - t1 - t2 + 1]
            sub += p
            subs += p * s2
            subt += p * t2
        end
        total += f1 * sub
        E[1, 1] += f1 * sub * s1
        E[1, 2] += f1 * sub * t1
        E[2, 1] += f1 * subs
        E[2, 2] += f1 * subt
    end
    total > 0 || error("block_marginals: every table has weight 0; balance w first")
    E ./= total
    for a in 1:2
        E[a, 3] = rows[a] - E[a, 1] - E[a, 2]
    end
    for b in 1:3
        E[3, b] = cols[b] - E[1, b] - E[2, b]
    end
    return E ./ (rows .* cols')
end
