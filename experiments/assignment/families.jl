# The five families of log weights, each at a temperature drawn so that Sinkhorn's mean row entropy is uniform
# over the range the matrix allows.

using Random

_groupsizes(rng, n) = (g = Int[]; while sum(g) < n; push!(g, min(rand(rng, 2:4), n - sum(g))); end; g)
_labels(rng, n) = (s = _groupsizes(rng, n); shuffle(rng, reduce(vcat, [fill(k, s[k]) for k in eachindex(s)])))

function base_logweights(family::Symbol, n, rng)
    if family === :gaussian
        return randn(rng, n, n)
    elseif family === :points                # noisy copies of n points in the unit square
        x = rand(rng, n, 2)
        y = x .+ rand(rng) * randn(rng, n, 2) ./ sqrt(n)
        return [-sum(abs2, x[i, :] .- y[j, :]) for i in 1:n, j in 1:n]
    elseif family === :clusters              # rows and columns in groups of 2 to 4 that are nearly copies
        r, c = _labels(rng, n), _labels(rng, n)
        centre = randn(rng, maximum(r), maximum(c))
        return centre[r, c] .+ 0.05 .* randn(rng, n, n)
    elseif family === :sparse                # zeros with probability 0.2 to 0.6, one permutation kept
        L = randn(rng, n, n)
        zero = rand(rng, n, n) .< 0.2 + 0.4rand(rng)
        for (i, j) in enumerate(randperm(rng, n))
            zero[i, j] = false
        end
        L[zero] .= -Inf
        return L
    elseif family === :fourcycles            # 2 × 2 blocks, weakly linked and nearly balanced
        iseven(n) || throw(ArgumentError("the four-cycle family needs an even n, got $n"))
        L = -(2 + 4rand(rng)) .+ 0.3 .* randn(rng, n, n)
        for k in 1:2:n
            L[k:k+1, k:k+1] .= 0.1 .* randn(rng, 2, 2)
        end
        return L
    end
    throw(ArgumentError("unknown family :$family"))
end

# Entries on no permutation have P = 0, and every method drops them.
function drop_unmatched(L)
    all(isfinite, L) && return L
    S = MatrixPermanents.sinkhorn(Float64.(isfinite.(L))).S
    return ifelse.(S .> 0, L, -Inf)
end

function draw_logweights(family::Symbol, n, seed)
    rng = Xoshiro(seed)
    return tempered(drop_unmatched(base_logweights(family, n, rng)), rng)
end

# Unit spread, then the temperature. Every finite entry must lie on a permutation.
function tempered(L, rng)
    on = isfinite.(L)
    L = (L .- mean(L[on])) ./ std(L[on])
    entropy(logβ) = row_entropy(scale(exp(logβ) .* L).Q)
    lo, hi = log.(BETA_RANGE)
    low, high = entropy(hi), entropy(lo)
    target = low + rand(rng) * (high - low)
    for _ in 1:40                            # entropy falls as β grows
        mid = (lo + hi) / 2
        entropy(mid) > target ? (lo = mid) : (hi = mid)
        hi - lo < 1e-4 && break
    end
    β = exp((lo + hi) / 2)
    return (; L = β .* L, β)
end
