# The planted-effect safeguard: the pipeline on simulated outcomes whose true gain is known.
#
#     julia --project=experiments -t auto experiments/contagion/planted.jl bank      # networks, once
#     julia --project=experiments -t auto experiments/contagion/planted.jl check [σz²]
#
# `bank` computes B and log Zλ / n for NBANK sets, on their own seeds. No
# contagion is simulated, and log Zλ is sampled more coarsely than in the experiment. `check` draws outcomes y = B b + g e + noise, where e is the part of
# log Zλ / n (at a κ drawn for each repeat) that B does not explain linearly, and g gives the
# wanted true gain. Each repeat splits the sets afresh, chooses κ, and applies the decision
# rule. The optional number is the share of the within-set variance of log Zλ / n that is
# sampling noise in the main run, added here to what the models see.

using Dates, MatrixPermanents, Printf
include("settings.jl")
include("networks.jl")
include("analysis.jl")
include("../../benchmark/provenance.jl")

const NBANK = 600                     # sets in the bank
const BANK = joinpath(@__DIR__, "results", "planted-bank.csv")

function bank()
    seeds = [set_seed(:planted, PRIMARY_N, k) for k in 1:NBANK]
    rows = Vector{Vector{String}}(undef, length(seeds))
    Threads.@threads :greedy for k in eachindex(seeds)
        s = matched_set(PRIMARY_N, k, seeds[k])
        rows[k] = map(enumerate(s.draws)) do (j, A)
            z = cycle_density(A, s.degree, KAPPAS, seeds[k] * 10 + j; nsamples = 1_000, maxwork = 1e6)
            all(x -> x.status === :ok, z) || error("set $(seeds[k]), network $j: $(z)")
            join([seeds[k]; j; measures(A); [x.value for x in z]; [x.stderr for x in z]], ",")
        end
        k % 50 == 0 && (println("set ", k); flush(stdout))
    end
    head = join(["set"; "network"; string.(MEASURES)...; ["z_$κ" for κ in KAPPAS]; ["se_$κ" for κ in KAPPAS]], ",")
    write(BANK, join([head; reduce(vcat, rows)], "\n") * "\n")
end

function check(noise)
    # A design with more sets than the bank repeats the bank's networks as new sets. Their
    # simulated outcomes are independent, so only the predictors recur.
    one = reduce(vcat, [parse.(Float64, split(l, ","))' for l in readlines(BANK)[2:end]])
    copies = cld(NTRAIN + NTEST, NBANK)
    M = repeat(one, copies)
    set = Int.(M[:, 1]) .+ 10^9 .* repeat(1:copies; inner = size(one, 1))
    m, q = length(MEASURES), length(KAPPAS)
    B, z = centre(M[:, 3:(m + 2)], set), centre(M[:, (m + 3):(m + 2 + q)], set)
    unit(v) = v ./ sqrt(mean(abs2, v))
    e = reduce(hcat, [unit(z[:, k] .- B * (B \ z[:, k])) for k in 1:q])
    println("share of the variance of log Zλ/n left unexplained by B, by κ: ",
            [round(mean(abs2, z[:, k] .- B * (B \ z[:, k])) / mean(abs2, z[:, k]); digits = 3) for k in 1:q])
    ids = unique(set)
    out = ["true_gain,repeats,mean_gain,sd_gain,coverage,above_zero,below_minimum,supported,strong,worse"]
    for (g, Δ) in enumerate(PLANTED)
        res = Vector{Any}(undef, NREPEATS)
        Threads.@threads for r in 1:NREPEATS
            rng = Xoshiro(ANALYSIS_SEED + 10_000 * g + r)
            κ = rand(rng, 1:q)
            y = unit(B * (randn(rng, m) ./ vec(std(B; dims = 1)))) .* 2 .+
                sqrt(Δ / (100 - Δ)) .* e[:, κ] .+ unit(centre(randn(rng, length(set)), set))
            y = centre(y, set)
            seen = z .+ centre(randn(rng, size(z)...), set) .* sqrt.(noise / (1 - noise) .* mean(abs2, z; dims = 1))
            order = shuffle(rng, ids)
            tr = in.(set, Ref(Set(order[1:NTRAIN])))
            te = in.(set, Ref(Set(order[(NTRAIN + 1):(NTRAIN + NTEST)])))
            k = choose_kappa(B[tr, :], seen[tr, :], y[tr], set[tr])
            part(w) = (B = B[w, :], z = seen[w, k], y = y[w], set = set[w])
            res[r] = compare(part(tr), part(te); nboot = 2_000)
        end
        share(f) = mean(f, res)
        v(s) = share(x -> x.verdict === s)
        push!(out, join([Δ; NREPEATS;
                         [@sprintf("%.3f", x) for x in (share(x -> x.gain), std([x.gain for x in res]),
                          share(x -> x.lo <= Δ <= x.hi), share(x -> x.lo > 0), v(:below_minimum),
                          v(:supported), v(:strong), v(:worse))]], ","))
        println(out[end])
    end
    return out
end

function main(args)
    mode = isempty(args) ? "" : args[1]
    mode == "bank" && return bank()
    mode == "check" || error("say which: bank or check")
    noise = length(args) > 1 ? parse(Float64, args[2]) : 0.0
    stem = joinpath(@__DIR__, "results", string(Dates.today(), "-planted", noise > 0 ? "-noise" : ""))
    out = check(noise)
    write(stem * ".csv", join(out, "\n") * "\n")
    open(stem * ".txt", "w") do io
        println(io, "Contagion experiment, planted effects (no contagion simulated), ", Dates.now())
        println(io, "Protocol: dev/plans/contagion-tests.md; settings: experiments/contagion/settings.jl")
        println(io, "Share of within-set variance of log Zλ/n that is added sampling noise: ", noise)
        print_provenance(io, [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents)])
    end
end

main(ARGS)
