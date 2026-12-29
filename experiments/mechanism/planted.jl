# The planted-effect safeguard: both decisions on simulated outcomes whose true gain is known.
# No contagion is simulated on any network.
#
#     julia --project=experiments -t auto experiments/mechanism/planted.jl [decisive repeats] [others]
#
# Networks: matched sets of the first experiment (its training and test sets, then sets
# of its planted bank), with the log Zλ saved for them at κ = 3. A design with more sets than
# the 1,800 saved uses some twice, as different sets: only their predictors recur. The other
# predictors are computed here. Outcome of a repeat: random coefficients on every comparator term, plus g
# times the part of log Zλ / n that the comparator leaves unexplained, plus noise. The noise of
# a set is that of a random training set of the first experiment, at strength 2 or 4: what its
# 11 measures and log Zλ left unexplained, in random order and with a random sign. So sets
# differ in noise as they did there.

using Dates, MatrixPermanents, Printf
include("settings.jl")
include("../contagion/networks.jl")
include("../contagion/sis.jl")
include("features.jl")
include("models.jl")
include("data.jl")
include("../../benchmark/provenance.jl")

# Not the seed with which the number of sets was chosen (ANALYSIS_SEED).
const PLANTED_SEED = 20270101
const FIRST = joinpath(@__DIR__, "..", "contagion", "results")

function planted_networks(nsets = M_TRAIN + M_TEST)
    saved = [read_table(joinpath(FIRST, "2026-12-29-main-n50-$s.csv")) for s in ("train", "test")]
    seeds = reduce(vcat, [parse.(Int, t["set"]) for t in saved])
    z = reduce(vcat, [num(t, "z_2") for t in saved])
    edges = reduce(vcat, [num(t, "edges") for t in saved])
    bank = read_table(joinpath(FIRST, "planted-bank.csv"))
    append!(seeds, Int.(num(bank, "set"))); append!(z, num(bank, "z_3.0")); append!(edges, num(bank, "edges"))
    ids = unique(seeds)
    again = nsets - length(ids)
    again <= length(ids) || error("only $(length(ids)) sets are saved: too few for $nsets")
    nsets = min(nsets, length(ids))
    out = Vector{Any}(undef, nsets)
    Threads.@threads :greedy for q in 1:nsets
        local w = findall(==(ids[q]), seeds)
        k = ids[q] % 100_000
        m = matched_set(PRIMARY_N, k, ids[q])
        [sum(A) for A in m.draws] == edges[w] || error("set $(ids[q]) is not reproduced")
        s, λ = strength(ids[q]), KAPPA / m.degree
        b = [bethe_density(A, λ) for A in m.draws]
        all(x -> x.status === :ok, b) || error("the Bethe iteration failed in set $(ids[q])")
        out[q] = [(; set = ids[q], s, λ, β = s / m.radius, B = measures(A), F = features(A), z = z[w[j]],
                   bethe = b[j].value) for (j, A) in enumerate(m.draws)]
    end
    r = reduce(vcat, out)
    col(f) = [getfield(x, f) for x in r]
    d = (; set = col(:set), s = col(:s), λ = col(:λ), β = col(:β), B = collect(reduce(hcat, col(:B))'),
         F = collect(reduce(hcat, col(:F))'), z = col(:z), bethe = col(:bethe))
    again > 0 || return d
    reused = in.(d.set, Ref(Set(ids[1:again])))
    twice = map(x -> x isa AbstractMatrix ? x[reused, :] : x[reused], d)
    return map(vcat, d, merge(twice, (; set = twice.set .+ 10^9)))
end

# The unexplained outcome of each training set of the first experiment, a column per set.
function noise_sets()
    t = read_table(joinpath(FIRST, "2026-12-29-main-n50-train.csv"))
    return reduce(hcat, map(("prevalence_s2", "prevalence_s4")) do outcome
        c = centred(t, 2, outcome)
        X = hcat(c.B, c.z)
        m, _ = fit_linear(X, c.y, pool_folds(c.set, NFOLDS, ANALYSIS_SEED))
        r = centre(c.y .- predict(m, X), c.set)
        reduce(hcat, [r[c.set .== id] for id in unique(c.set)])
    end)
end

function planted_check(d, noise, decisive, others = decisive; seed = PLANTED_SEED, ntrain = M_TRAIN, gains = M_PLANTED)
    base1 = ladder(d)
    tested, bethe = regime_block(d.z, 1, d), regime_block(d.bethe, 1, d)
    base2 = hcat(base1, bethe)
    unit(v) = v ./ sqrt(mean(abs2, v))
    ids = unique(d.set)
    at = [findall(==(id), d.set) for id in ids]
    noise = noise ./ sqrt(mean(abs2, noise))
    lines = [join(["question", "true_gain", "repeats", "mean_gain", "sd_gain", "coverage", "above_zero", "supported_or_strong",
                   "equivalent", "small_gain", "exact_adds", "inconclusive"], ",")]
    for (q, base) in ((1, base1), (2, base2))
        X = base.X
        σ = sqrt.(vec(mean(abs2, X; dims = 1)))
        σ[σ .<= 1e-12] .= 1
        all_rows = Sums(X, tested.X[:, 1])
        e = tested.X[:, 1] .- X * ridge2(all_rows, ones(Int, size(X, 2)), (1e-9,))
        println("question ", q, ": ", size(X, 2), " comparator columns; share of the variance of log Zλ / n they leave: ",
                round(mean(abs2, e) / mean(abs2, tested.X[:, 1]); sigdigits = 2))
        for Δ in gains[q]
            repeats = (q, Δ) in M_DECISIVE ? decisive : others
            res = Vector{Any}(undef, repeats)
            Threads.@threads :greedy for r in 1:repeats
                rng = Xoshiro(seed + 1_000_000 * q + round(Int, 10_000 * Δ) + r)
                y = 2 .* unit(X * (randn(rng, size(X, 2)) ./ σ)) .+ sqrt(Δ / (100 - Δ)) .* unit(e)
                for w in at
                    y[w] .+= rand(rng, (-1, 1)) .* shuffle(rng, noise[:, rand(rng, axes(noise, 2))])
                end
                chosen = Set(shuffle(rng, ids)[1:ntrain])
                tr = in.(d.set, Ref(chosen))
                te = .!tr
                res[r] = nested(rows(base, tr), rows(tested, tr), y[tr], d.set[tr],
                                rows(base, te), rows(tested, te), y[te], d.set[te]; nboot = 2_000)
            end
            share(f) = mean(f, res)
            v(s) = share(x -> x.q2 === s)
            push!(lines, join([q; Δ; repeats; [@sprintf("%.3f", x) for x in
                (share(x -> x.gain), std([x.gain for x in res]), share(x -> x.lo <= Δ <= x.hi), share(x -> x.lo > 0),
                 share(x -> x.q1 in (:supported, :strong)), v(:equivalent), v(:small_gain), v(:exact_adds), v(:inconclusive))]], ","))
            println(lines[end]); flush(stdout)
        end
    end
    return lines
end

function main(args)
    BLAS.set_num_threads(1)
    decisive = length(args) >= 1 ? parse(Int, args[1]) : 1_000
    others = length(args) >= 2 ? parse(Int, args[2]) : 200
    t = @elapsed d = planted_networks()
    println("predictors of ", length(d.set), " networks: ", round(t; digits = 1), " s"); flush(stdout)
    lines = planted_check(d, noise_sets(), decisive, others)
    stem = joinpath(@__DIR__, "results", string(Dates.today(), "-planted"))
    write(stem * ".csv", join(lines, "\n") * "\n")
    open(stem * ".txt", "w") do io
        println(io, "Mechanism experiment, planted effects (no contagion simulated), ", Dates.now())
        println(io, "Protocol: dev/plans/contagion-mechanism.md; settings: experiments/mechanism/settings.jl")
        println(io, "Training sets ", M_TRAIN, ", test sets ", M_TEST)
        println(io, "Synthetic networks and saved values of log Zλ from experiments/contagion/results; no external data.")
        print_provenance(io, [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents)])
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
