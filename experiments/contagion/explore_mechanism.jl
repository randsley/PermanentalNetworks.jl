# Exploratory, after the result of the contagion experiment and without bearing on it: which
# quantities absorb the gain of log Zλ? Training sets of 50 vertices only, cross-validated
# by set. It informed the design in dev/plans/contagion-mechanism.md.
#
#     julia --project=experiments -t auto experiments/contagion/explore_mechanism.jl

for f in ("settings","networks","sis","analysis","data"); include("$f.jl"); end
const PN = PermanentalNetworks
t = read_table(joinpath(@__DIR__, "results", "2026-12-29-main-n50-train.csv"))
set = parse.(Int, t["set"]); y = centre(num(t, "prevalence_s2"), set); deg = num(t, "degree"); ρ0 = num(t, "base_radius")
raw = reduce(hcat, [num(t, string(m)) for m in MEASURES]); B = centre(raw, set); z = centre(num(t, "z_2"), set)
fold = pool_folds(set, NFOLDS, ANALYSIS_SEED)
function counts(A, λ)                       # cycles by length up to 6, and disjoint pairs/triples
    n = size(A, 1); succ = [findall(!iszero, A[i, :]) for i in 1:n]; C = [UInt64[] for _ in 1:6]; path = Int[]
    function ext(s, v, m, len)
        for w in succ[v]
            w == s && len >= 2 && push!(C[len], m)
            w > s && len < 6 && (m >> (w - 1)) & 1 == 0 && ext(s, w, m | (UInt64(1) << (w - 1)), len + 1)
        end
    end
    for s in 1:n; ext(s, s, UInt64(1) << (s - 1), 1); end
    dis(a, b) = sum(count(q -> p & q == 0, b) for p in a; init = 0)
    d22 = dis(C[2], C[2]) ÷ 2; d23 = dis(C[2], C[3]); d24 = dis(C[2], C[4]); d33 = dis(C[3], C[3]) ÷ 2
    F = Float64.(A); P = F^3; tr4 = tr(P * F); tr5 = tr(P * F * F); tr6 = tr(P * P)
    e = eigen(F); k = argmax(abs.(e.values)); r = abs.(e.vectors[:, k]); r ./= norm(r); ab = sort(abs.(e.values); rev = true)
    l = eigen(collect(F')); lk = abs.(l.vectors[:, argmax(abs.(l.values))]); lk ./= norm(lk)
    be = bethe_permanent_log(F, λ)
    return [length.(C[2:6]); d22; d23; d24; d33; tr4; tr5; tr6; ab[2]; sum(r .^ 4); sum(lk .^ 4); sum(r .* lk); logabsdet(I + λ * F)[1]; be]
end
bethe_permanent_log(F, λ) = logpartition(F; λ, method = :bethe).logZ
ids = unique(set); X = Matrix{Float64}(undef, length(set), 18)
Threads.@threads :greedy for q in eachindex(ids)
    rows = findall(==(ids[q]), set); s = matched_set(50, q, ids[q])
    for (j, r) in enumerate(rows); X[r, :] = counts(s.draws[j], 3 / s.degree); end
end
all(raw[:, findfirst(==("triangles"), string.(MEASURES))] .== X[:, 2]) || error("networks not reproduced")
λ = 3 ./ deg; β = 2 ./ ρ0; lc(v) = centre(v, set)
sc(Xs) = lc(Xs)
c = X[:, 1:5]; d = X[:, 6:9]; T = X[:, 10:12]; sp = X[:, 13:16]; ldet = lc(X[:, 17]); bet = lc(X[:, 18])
best(M, v) = minimum(cv_error(M, v, fold)); V = mean(abs2, z)
reg = hcat(B, B .* λ, B .* β, B .* λ .* β)
sets = ["B2" => B, "B2 x regime (λ, β)" => reg,
 "+ cycles 4-6" => hcat(reg, lc(c[:, 3:5]), lc(c .* λ .^ (2:6)')),
 "+ log cycles" => hcat(reg, lc(log1p.(c)), lc(log1p.(c)) .* β),
 "+ traces 4-6" => hcat(reg, lc(T), lc(T .* λ .^ (4:6)'), lc(log1p.(T))),
 "+ spectral" => hcat(reg, lc(T), lc(log1p.(T)), lc(sp), lc(sp) .* β),
 "+ disjoint pairs" => hcat(reg, lc(c), lc(log1p.(c)), lc(c .* λ .^ (2:6)'), lc(log1p.(d)), lc(d .* λ .^ [4 5 6 6])),
 "+ log|det(I+λA)|" => hcat(reg, ldet), "+ Bethe" => hcat(reg, bet)]
sets = [sets; "+ everything but log Z" => hcat(last.(sets[2:8])...)]
println("comparator | columns | MSE rel. to B2 % | gain from adding log Z % | share of within-set var of log Z unexplained %")
E0 = best(B, y)
for (nm, M) in sets
    e = best(M, y); g = best(hcat(M, z), y); gr = best(hcat(M, z, z .* β), y)
    println(rpad(nm, 26), size(M, 2), "  ", round(100e / E0; digits = 1), "  ", round(100 * (1 - g / e); digits = 1), " (with β interaction ", round(100 * (1 - gr / e); digits = 1), ")  ", round(100best(M, z) / V; digits = 2))
end
println("mean counts c2..c6 ", round.(vec(mean(c; dims = 1)); digits = 1), "  mean λ ", mean(λ))
