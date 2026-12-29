# Synthetic directed networks, their matched sets, and the established measures (B).

using PermanentalNetworks, LinearAlgebra, Random, Statistics

# How strongly the pair {i, j} is favoured, before scaling to the wanted mean degree d.
function affinity(fam::Symbol, n, d, rng)
    W = ones(n, n)
    if fam === :heavy                                  # weights with tail exponent about 3.2
        w = rand(rng, n) .^ -0.45
        W = w * w'
    elseif fam === :community                          # 80 % of edges inside a block
        b = [mod1(i, NBLOCKS) for i in 1:n]
        inside = n / NBLOCKS - 1
        W = [b[i] == b[j] ? 0.8 / inside : 0.2 / (n - 1 - inside) for i in 1:n, j in 1:n]
    elseif fam === :smallworld                         # 90 % of edges to near ring neighbours
        k = ceil(Int, 0.75d)
        dist(i, j) = min(mod(i - j, n), mod(j - i, n))
        W = [dist(i, j) <= k ? 0.9 / 2k : 0.1 / (n - 1 - 2k) for i in 1:n, j in 1:n]
    elseif fam !== :even
        throw(ArgumentError("unknown family $fam"))
    end
    W[diagind(W)] .= 0
    return W
end

# Each direction of a pair is present with probability p = min(0.8, c W), c set so that the
# expected mean degree is d. Both are present with probability r p + (1 − r) p².
function base_network(fam::Symbol, n, d, r, rng)
    W = affinity(fam, n, d, rng)
    lo, hi = 0.0, 0.8 / minimum(W[W .> 0])
    for _ in 1:200
        c = (lo + hi) / 2
        sum(min.(0.8, c .* W)) / n < d ? (lo = c) : (hi = c)
    end
    p = min.(0.8, hi .* W)
    A = zeros(Int, n, n)
    for j in 1:n, i in 1:(j - 1)
        q = r * p[i, j] + (1 - r) * p[i, j]^2
        u = rand(rng)
        if u < q
            A[i, j] = A[j, i] = 1
        elseif u < p[i, j]
            A[i, j] = 1
        elseif u < 2p[i, j] - q
            A[j, i] = 1
        end
    end
    return A
end

spectral_radius(A) = maximum(abs, eigvals(Matrix{Float64}(A)))

# The base network of a seed and its SETSIZE null draws, with what they share.
function matched_set(n, k, seed)
    rng = Xoshiro(seed)
    d = DEGREE[1] + rand(rng) * (DEGREE[2] - DEGREE[1])
    r = RECIPROCITY[1] + rand(rng) * (RECIPROCITY[2] - RECIPROCITY[1])
    base = base_network(family(k), n, d, r, rng)
    ρ = spectral_radius(base)
    ρ > 0.5 || error("set $seed: the base network has no directed cycle, so β is undefined")
    draws = [Matrix{Int}(S) for S in reciprocal_null(base; nsamples = SETSIZE, seed).samples]
    return (; base, draws, degree = sum(base) / n, radius = ρ)
end

# Communities by recursive bisection with the leading eigenvector of the modularity matrix
# of the undirected support (Newman 2006), without refinement.
function communities(A)
    n = size(A, 1)
    U = Float64.((A .+ A') .> 0)
    k = vec(sum(U; dims = 2))
    m2 = sum(k)
    label = ones(Int, n)
    m2 == 0 && return label
    B = U .- k * k' ./ m2
    todo, next = [collect(1:n)], 1
    while !isempty(todo)
        g = pop!(todo)
        length(g) < 2 && continue
        Bg = B[g, g]
        Bg[diagind(Bg)] .-= vec(sum(Bg; dims = 2))
        v = eigen(Symmetric(Bg)).vectors[:, end]
        s = [x > 0 ? 1.0 : -1.0 for x in v]
        (dot(s, Bg, s) > 1e-9 && !all(==(s[1]), s)) || continue
        next += 1
        a, b = g[s .> 0], g[s .< 0]
        label[b] .= next
        push!(todo, a, b)
    end
    return label
end

# Newman's assortativity coefficient of the directed edges over a labelling.
function assortativity(A, label)
    L = maximum(label)
    e = zeros(L, L)
    for j in axes(A, 2), i in axes(A, 1)
        e[label[i], label[j]] += A[i, j]
    end
    sum(e) == 0 && return 0.0
    e ./= sum(e)
    ab = dot(vec(sum(e; dims = 2)), vec(sum(e; dims = 1)))
    return ab >= 1 - 1e-12 ? 0.0 : (tr(e) - ab) / (1 - ab)
end

# Global clustering of the undirected support: closed share of the paths of length 2.
function clustering(A)
    U = Int.((A .+ A') .> 0)
    k = sum(U; dims = 2)
    paths = sum(k .* (k .- 1))
    return paths == 0 ? 0.0 : sum((U * U) .* U) / paths
end

function largest_scc(A)
    comp = PermanentalNetworks._scc(A)
    return maximum(count(==(c), comp) for c in unique(comp))
end

const MEASURES = (:edges, :reciprocated, :triangles, :var_in, :var_out, :cov_inout, :dead_ends,
                  :clustering, :assortativity, :largest_scc, :radius)

function measures(A)
    kout, kin = vec(sum(A; dims = 2)), vec(sum(A; dims = 1))
    c = small_lambda_terms(A)
    return Float64[sum(A), c.c2, c.c3, var(kin), var(kout), cov(kin, kout),
                   count((kin .== 0) .| (kout .== 0)), clustering(A),
                   assortativity(A, communities(A)), largest_scc(A), spectral_radius(A)]
end

# log Zλ / n at each κ in `ks`, its standard error, method and status.
function cycle_density(A, degree, ks, seed; nsamples = NSAMPLES, maxwork = 1e10)
    n = size(A, 1)
    return map(ks) do κ
        r = logpartition(A; λ = κ / degree, seed, nsamples, maxwork)
        (; value = r.logZ / n, stderr = r.logstderr / n, r.method, r.status)
    end
end
