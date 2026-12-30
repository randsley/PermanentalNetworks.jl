# The comparators' statistics of one network beyond the 11 measures of the first experiment.

using LinearAlgebra, PermanentalNetworks

# Every directed cycle of length 2 to 6 as a set of vertices (a bit mask), by length. Each is
# found once, from its smallest vertex.
function short_cycles(A)
    n = size(A, 1)
    n <= 128 || throw(ArgumentError("at most 128 vertices; got $n"))
    out = [findall(!iszero, A[i, :]) for i in 1:n]
    found = [UInt128[] for _ in 1:6]
    function extend(start, v, mask, len)
        for w in out[v]
            if w == start && len >= 2
                push!(found[len], mask)
            elseif w > start && len < 6 && (mask >> (w - 1)) & 1 == 0
                extend(start, w, mask | (one(UInt128) << (w - 1)), len + 1)
            end
        end
    end
    for s in 1:n
        extend(s, s, one(UInt128) << (s - 1), 1)
    end
    return found
end

# Unordered pairs of distinct cycles that share a vertex.
sharing(C, D) = sum(count(d -> c & d != 0, D) for c in C; init = 0)
sharing(C) = (sharing(C, C) - length(C)) ÷ 2

# Squared coefficient of variation, over vertices, of the number of these cycles through each.
function unevenness(C, n)
    t = [count(c -> (c >> (v - 1)) & 1 == 1, C) for v in 1:n]
    m = sum(t) / n
    return m == 0 ? 0.0 : sum(abs2, t .- m) / n / m^2
end

# Second largest eigenvalue modulus; localisation Σv⁴ of the right and left leading
# eigenvectors (unit length); their overlap.
function spectral_shape(A)
    F = Matrix{Float64}(A)
    lead(M) = (e = eigen(M); v = abs.(e.vectors[:, argmax(real.(e.values))]); (e.values, v ./ norm(v)))
    vals, r = lead(F)
    _, l = lead(collect(F'))
    return [sort(abs.(vals); rev = true)[2], sum(r .^ 4), sum(l .^ 4), dot(r, l)]
end

const CYCLES = Tuple(Symbol(:c, k) for k in 2:6)
const TRACES = (:tr4, :tr5, :tr6)
const SPECTRAL = (:second, :local_right, :local_left, :overlap)
const SHARED = (:o22, :o23, :o24, :o33)
const UNEVEN = Tuple(Symbol(:uneven, k) for k in 2:6)
const FEATURES = (CYCLES..., TRACES..., SPECTRAL..., SHARED..., UNEVEN...)

function features(A)
    C = short_cycles(A)
    F = Matrix{Float64}(A)
    F2 = F * F
    F3 = F2 * F
    return Float64[length.(C[2:6]); dot(F2', F2); dot(F2', F3); dot(F3', F3); spectral_shape(A);
                   sharing(C[2]); sharing(C[2], C[3]); sharing(C[2], C[4]); sharing(C[3]);
                   [unevenness(C[k], size(A, 1)) for k in 2:6]]
end

# The Bethe value and log |det(I + λA)|, each per vertex.
function bethe_density(A, λ)
    r = logpartition(A; λ, method = :bethe)
    return (; value = r.logZ / size(A, 1), r.status)
end
# −Inf when the matrix is singular, as it can be exactly: −1 is a common eigenvalue of A, and
# λ = 1 when the mean degree is 3.
function signed_density(A, λ)
    σ = svdvals(I + λ * Matrix{Float64}(A))
    return σ[end] <= 1e-12 * σ[1] ? -Inf : sum(log, σ) / size(A, 1)
end
