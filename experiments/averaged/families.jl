# The four new kinds of matrices, as log weights (-Inf for a zero).

using Random

function draw_new(family::Symbol, n, seed)
    rng = Xoshiro(seed)
    if family === :networks                  # λ plays the part of the temperature
        A = random_network(n, rng)
        λ = exp(log(LAMBDA_RANGE[1]) + rand(rng) * log(LAMBDA_RANGE[2] / LAMBDA_RANGE[1]))
        return (; L = drop_unmatched(log.(I + λ .* A)), β = λ)
    elseif family === :heavytails            # Student's t, 3 degrees of freedom
        return tempered(randn(rng, n, n) ./ sqrt.(sum(_ -> randn(rng, n, n) .^ 2, 1:3) ./ 3), rng)
    elseif family === :tracking
        return tempered(log.(tracking_weights(n, rng).W), rng)
    elseif family === :bands
        return tempered([abs(i - j) <= BANDWIDTH ? randn(rng) : -Inf for i in 1:n, j in 1:n], rng)
    end
    throw(ArgumentError("unknown family :$family"))
end

"A directed network: mean degree 2 to 6, some of the links in both directions, half of the networks weighted."
function random_network(n, rng)
    links = round(Int, n * (2 + 4rand(rng)))
    pairs = shuffle(rng, [(i, j) for i in 1:n for j in i+1:n])
    links <= 2length(pairs) || throw(ArgumentError("random_network: $links links do not fit on $n nodes"))
    least = max(0.0, 2 * (1 - length(pairs) / links))          # links fit on the pairs only from this share on
    both = min(ceil(Int, links * (least + rand(rng) * (1 - least)) / 2), links ÷ 2)
    weighted = rand(rng, Bool)
    weight() = weighted ? exp(randn(rng)) : 1.0
    A = zeros(n, n)
    for (k, (i, j)) in enumerate(pairs[1:links-both])
        rand(rng, Bool) && ((i, j) = (j, i))
        A[i, j] = weight()
        k <= both && (A[j, i] = weight())
    end
    return A
end

"""
Targets against detections. Rows: m targets, then n - m rows of ones. Columns: n - m detections, then one "missed"
column for each target. The permanent is (n - m)! times the sum over all associations.
"""
function tracking_weights(n, rng)
    m = rand(rng, ceil(Int, 0.4n):floor(Int, 0.6n))
    d = n - m
    side, pd, σ = sqrt(m), 0.5 + 0.45rand(rng), 0.1 + 0.5rand(rng)
    clutter = exp(log(0.05) + rand(rng) * log(1 / 0.05))
    x = side .* rand(rng, m, 2)
    seen = shuffle(rng, findall(<(pd), rand(rng, m)))
    z = side .* rand(rng, d, 2)              # false alarms, unless replaced by a detected target
    for (j, i) in enumerate(first(seen, d))
        z[j, :] = x[i, :] .+ σ .* randn(rng, 2)
    end
    z = z[shuffle(rng, 1:d), :]
    W = ones(n, n)
    for i in 1:m, j in 1:d
        W[i, j] = max(pd * exp(-sum(abs2, x[i, :] .- z[j, :]) / 2σ^2) / (2π * σ^2) / clutter, 1e-300)
    end
    for i in 1:m, j in 1:m
        W[i, d+j] = i == j ? 1 - pd : 0.0
    end
    return (; W, targets = m)
end
