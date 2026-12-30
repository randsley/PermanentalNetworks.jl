# Exact marginals of a banded matrix at any size.

"""
P for `W` with zeros where |i - j| > w, by dynamic programming over the columns still open. Bit b of a state stands for
column i - w + b (b = 0, ..., 2w) and is set if a row before i took it; columns before 1 count as taken. Sums of
non-negative terms only. `W` should be roughly balanced.
"""
function band_marginals(W, w = BANDWIDTH)
    n = size(W, 1)
    size(W, 2) == n || throw(DimensionMismatch("band_marginals needs a square matrix, got $(size(W))"))
    0 <= w <= 8 || throw(ArgumentError("band_marginals needs a half-width of 0 to 8, got $w"))
    all(W[i, j] == 0 for i in 1:n, j in 1:n if abs(i - j) > w) || throw(ArgumentError("band_marginals: entries outside the band"))
    states = 1 << (2w + 1)
    start = (1 << w) - 1                     # w columns before the first open one; the same after the last row
    # Calls g(S, j, S′) for each way row i can take a column. The first column of the window closes with row i.
    function steps(g, i)
        for S in 0:states-1, b in 0:2w
            j = i - w + b
            (1 <= j <= n && S & (1 << b) == 0) || continue
            U = S | (1 << b)
            isodd(U) && g(S, j, U >> 1)
        end
    end
    f = zeros(states, n + 1)
    f[start + 1, 1] = 1
    for i in 1:n
        steps((S, j, U) -> f[U + 1, i + 1] += f[S + 1, i] * W[i, j], i)
        top = maximum(view(f, :, i + 1))
        top > 0 && isfinite(top) || throw(ArgumentError("band_marginals: the permanent is not a positive finite number"))
        f[:, i + 1] ./= top
    end
    f[start + 1, n + 1] > 0 || throw(ArgumentError("band_marginals: the permanent is 0"))
    b, P = zeros(states), zeros(n, n)
    b[start + 1] = 1
    for i in n:-1:1
        before = zeros(states)
        steps(i) do S, j, U
            t = W[i, j] * b[U + 1]
            before[S + 1] += t
            P[i, j] += f[S + 1, i] * t
        end
        P[i, :] ./= sum(view(P, i, :))       # every row has the same total, per(W), up to the factors taken out
        b = before ./ maximum(before)
    end
    return P
end
