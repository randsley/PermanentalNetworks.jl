# Exploratory: the cross-validated gain at each κ, on the primary training pools only.
#
#     julia --project=experiments experiments/exchange/analyse_kappa.jl <main stem> <follow-up stem>
#
# Uses a fixed ridge penalty, so that every κ is treated alike, and its own small fitting
# code, which also makes it a check on stats.jl.

using LinearAlgebra, Random, Statistics
include("settings.jl")
include("stats.jl")
include("data.jl")

const PENALTY = 1e-4

# Loss summed over each pool in `u`, each scored by a model fitted without its fold.
function pool_losses(X, y, pool, u, fold)
    X = hcat(ones(length(y)), X)
    loss = zeros(length(y))
    for k in unique(fold)
        fit, out = fold .!= k, fold .== k
        Xf, β = X[fit, :], zeros(size(X, 2))
        R = PENALTY * count(fit) * Diagonal([0; ones(length(β) - 1)])
        for _ in 1:40
            p = 1 ./ (1 .+ exp.(-Xf * β))
            β -= (Xf' * (p .* (1 .- p) .* Xf) + R) \ (Xf' * (p - y[fit]) + R * β)
        end
        p = 1 ./ (1 .+ exp.(-X[out, :] * β))
        loss[out] = -(y[out] .* log.(p) .+ (1 .- y[out]) .* log.(1 .- p))
    end
    return [sum(loss[pool .== x]) for x in u]
end

function main(stem, followup)
    t = read_table("$stem-n$PRIMARY_N-pairs.csv")
    w = (t["split"] .== "train") .& (num(t, "cyc_2") .+ num(t, "cyc_3") .> 0)
    col(c) = num(t, c)[w]
    z(v) = (v .- mean(v)) ./ std(v)
    dummies(c) = reduce(hcat, [Float64.(t[c][w] .== x) for x in sort(unique(t[c][w]))[2:end]])
    pool, pair, y = t["pool"][w], parse.(Int, t["pair"][w]), col("unmatched_$(PRIMARY_CAP)_1")
    B = hcat(dummies("patient_blood"), dummies("donor_blood"), dummies("pra"), col("female"), col("spouse"),
             [z(log1p.(col(c))) for c in ("indeg", "outdeg", "cyc_2", "cyc_3")]...)
    more = Dict{Tuple{String, Float64}, Vector{Float64}}()
    for l in readlines(followup * ".csv")[2:end]
        r = split(l, ",")
        more[(String(r[1]), parse(Float64, r[2]))] = parse.(Float64, split(chopsuffix(r[9], " |")))
    end
    u = unique(pool)
    Set(first.(keys(more))) == Set(u) || error("the two runs hold different training pools")
    κs = [KAPPAS...; sort(unique(last.(keys(more))))]
    P = [k <= length(KAPPAS) ? col("p_$k") : [more[(pool[i], κ)][pair[i]] for i in eachindex(y)]
         for (k, κ) in enumerate(κs)]
    rng = Xoshiro(2)
    draws = [rand(rng, eachindex(u), length(u)) for _ in 1:4000]
    println("clip,foldseed,kappa,gain,step,step_lo,step_hi")
    for (clip, seed) in ((CLIP, 5), (1e-3, 5), (1e-2, 5), (CLIP, 6), (CLIP, 7))
        fold = Dict(zip(shuffle(Xoshiro(seed), u), (i % NFOLDS for i in eachindex(u))))
        f = [fold[p] for p in pool]
        LB = pool_losses(B, y, pool, u, f)
        L = [pool_losses(hcat(B, z(logit.(p, clip))), y, pool, u, f) for p in P]
        for k in eachindex(κs)
            step(i) = k == 1 ? NaN : 100 * (sum(L[k-1][i]) - sum(L[k][i])) / sum(LB[i])
            lo, hi = k == 1 ? (NaN, NaN) : quantile(step.(draws), [0.025, 0.975])
            println(join([clip; seed; κs[k];
                          round.([gain(sum(LB), sum(L[k])), step(eachindex(u)), lo, hi]; digits = 2)], ","))
        end
    end
end

main(ARGS...)
