# One row per matrix, in files that carry their settings; read back for the analysis.

const METHODS = (:sinkhorn, :bethe, :halfway, :corrected)
const MEASURES_T = (:T, :logloss, :logabs, :calibration, :zeros)

"All about matrix k of a family: exact errors of every method, and the scores."
function study_row(split, family::Symbol, n, k)
    seed = study_seed(split, findfirst(==(family), FAMILIES), n, k)
    m = draw_logweights(family, n, seed)
    a = approximations(m.L)
    sec = @elapsed P = exact_marginals(a.P.sinkhorn)
    e = map(p -> errors(p, P), a.P)
    return merge((; split, family, n, seed, m.β),
                 (; (Symbol(x, "_", y) => e[y][x] for y in METHODS for x in MEASURES_T)...),
                 a.scores, (; (Symbol("ok_", y) => a.ok[y] for y in METHODS)...),
                 (; a.bethe_status, a.raw_negative, a.bits, sec_exact = sec), (; (Symbol("sec_", y) => a.seconds[y] for y in METHODS)...))
end

"Rows for every (family, n) and k = 1:m, on all threads."
function study_rows(split, families, sizes, m)
    jobs = [(f, n, k) for f in families for n in sizes for k in 1:m]
    rows = Vector{Any}(undef, length(jobs))
    Threads.@threads :greedy for i in eachindex(jobs)
        rows[i] = study_row(split, jobs[i]...)
    end
    return identity.(rows)
end

columns(rows) = (; (c => [r[c] for r in rows] for c in keys(first(rows)))...)

"The table the decisions use: Bethe's error T and the scores, of the matrices where the needed methods converged."
function decision_table(rows)
    c = columns([r for r in rows if r.ok_sinkhorn && r.ok_bethe && r.ok_corrected])
    return (; c.family, c.n, T = c.T_bethe, c.H, c.top, c.SB, c.G, c.four)
end

"Snapshot k of a trap: traces, condensate shares and scores; exact marginals too if N ≤ 16."
function bose_row(trap::Trap, t, k; split = :bose)
    seed = study_seed(split, round(Int, 10t), trap.N, k)
    s = snapshot(trap, Xoshiro(seed))
    L = bose_logweights(trap, s.x)
    a = approximations(L; score4 = false)
    trace = map(P -> tr(P) / trap.N, a.P)
    ground = map(P -> condensate(trap, s.x, L, P), a.P)
    T, exact = NaN, NaN
    if trap.N <= 16
        P = exact_marginals(a.P.sinkhorn)
        T, exact = tv(a.P.bethe, P), tr(P) / trap.N
    end
    return merge((; N = trap.N, t, seed, own_fixed = s.fixed, own_ground = s.ground),
                 (; (Symbol("trace_", y) => trace[y] for y in METHODS)...), (; (Symbol("ground_", y) => ground[y] for y in METHODS)...),
                 (; trace_exact = exact, T_bethe = T), a.scores, (; (Symbol("ok_", y) => a.ok[y] for y in METHODS)...),
                 (; a.bethe_status, a.bits, seconds = sum(values(a.seconds))))
end

function write_rows(file, rows, header)
    open(file, "w") do io
        foreach(l -> println(io, "# ", l), header)
        println(io, join(keys(first(rows)), ","))
        foreach(r -> println(io, join(values(r), ",")), rows)
    end
end

"A matrix of 2 or 3 equal-sized blocks: exact error of every method for one entry pattern at size n."
function block_row(K, n, k; split = :blocks)
    seed = study_seed(split, K, n, k)
    rng = Xoshiro(seed)
    sizes = [n ÷ K + (g <= n % K) for g in 1:K]
    lw = (0.5 + 2.5rand(rng)) .* randn(rng, K, K)
    label = reduce(vcat, [fill(g, sizes[g]) for g in 1:K])
    a = approximations(lw[label, label]; score4 = false)
    first_ = [findfirst(==(g), label) for g in 1:K]
    w = a.P.sinkhorn[first_, first_] .* n             # balanced
    sec = @elapsed P = block_marginals(w, sizes, sizes)[label, label]
    return merge((; blocks = K, n, seed), (; (Symbol("T_", y) => tv(a.P[y], P) for y in METHODS)...), a.scores,
                 (; (Symbol("ok_", y) => a.ok[y] for y in METHODS)...), (; a.bethe_status, sec_exact = sec, seconds = sum(values(a.seconds))))
end

# Back from a file: numbers, true/false, or symbols, one type per column.
function read_rows(file)
    lines = filter(l -> !startswith(l, "#"), readlines(file))
    names = Tuple(Symbol.(Base.split(lines[1], ",")))
    cells = [Base.split(l, ",") for l in lines[2:end]]
    all(c -> length(c) == length(names), cells) || error("$file: a row does not have $(length(names)) columns")
    function convert_column(x)
        all(v -> tryparse(Int, v) !== nothing, x) && return parse.(Int, x)
        all(in(("true", "false")), x) && return x .== "true"
        all(v -> tryparse(Float64, v) !== nothing, x) && return parse.(Float64, x)
        return Symbol.(x)
    end
    cols = [convert_column([c[i] for c in cells]) for i in eachindex(names)]
    return [NamedTuple{names}(Tuple(c[r] for c in cols)) for r in eachindex(cells)]
end
