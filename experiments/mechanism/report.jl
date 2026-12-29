# Every comparison of the protocol, from the files of a main run. Controls come first.

subset(d, w) = map(x -> x isa AbstractMatrix ? x[w, :] : x[w], d)

# A quantity to be tested, with its regime terms.
tested(d, name = :z) = regime_block(getfield(d, name), 1, d)
outcome(d) = centre(d.prevalence, d.set)
comparator(d, question) = question == 1 ? ladder(d) : hcat(ladder(d), tested(d, :bethe))

add(f, a, b; kw...) = nested(f(a)[1], f(a)[2], outcome(a), a.set, f(b)[1], f(b)[2], outcome(b), b.set; kw...)

# Shuffled control: log Zλ permuted within sets, in training and test alike.
function shuffled(question, a, b; nperm)
    A, Z, Ate, Zte = comparator(a, question), tested(a), comparator(b, question), tested(b)
    g = zeros(nperm)
    Threads.@threads :greedy for p in 1:nperm
        rng = Xoshiro(ANALYSIS_SEED + p)
        u, v = [shuffle_within(collect(eachindex(d.set)), d.set, rng) for d in (a, b)]
        g[p] = nested(A, rows(Z, u), outcome(a), a.set, Ate, rows(Zte, v), outcome(b), b.set; nboot = 2).gain
    end
    return g
end

# One row per base network, with nothing centred within sets: the training mean is removed, and
# the strength, λ, β and the square of the strength are predictors too.
function absolute(a, b; nboot)
    raw(d) = (o = ones(length(d.s)); steps_ = hcat(d.B, d.F, log1p.(d.F[:, 1:length(CYCLES) + length(TRACES)]), d.s, d.λ, d.β, d.s .^ 2);
              hcat(steps_, steps_ .* d.s, steps_ .* d.λ, steps_ .* d.β))
    zs(d) = hcat(d.z, d.z .* d.s, d.z .* d.λ, d.z .* d.β)
    shift(x, y) = (μ = mean(x; dims = 1); (x .- μ, y .- μ))
    (X, Xt), (Z, Zt), (y, yt) = shift(raw(a), raw(b)), shift(zs(a), zs(b)), shift(a.prevalence, b.prevalence)
    block(M, g) = Block(M, fill(g, size(M, 2)))
    return nested(block(X, 1), block(Z, 1), y, a.set, block(Xt, 1), block(Zt, 1), yt, b.set; nboot)
end

# Boosted trees on the centred comparator, with and without log Zλ. Strength, λ and β are
# offered as they are, so that trees can split on them.
function trees(a, b; nboot, ntrees)
    main(d) = (s = steps(d); hcat((s[c].X[:, 1:(end ÷ 4)] for c in LADDER)..., d.s, d.λ, d.β))
    A, B = main(a), main(b)
    y, yt = outcome(a), outcome(b)
    f, m = boosted(A, y, a.set, B, b.set; ntrees)
    g, k = boosted(hcat(A, centre(a.z, a.set)), y, a.set, hcat(B, centre(b.z, b.set)), b.set; ntrees)
    r = paired_bootstrap(abs2.(yt .- f), abs2.(yt .- g), b.set, nboot, ANALYSIS_SEED)
    return (; r.gain, r.lo, r.hi, q1 = verdict2(r), q2 = equivalence(r), r2_base = 1 - sum(abs2, yt .- f) / sum(abs2, yt),
            alpha1 = float(m), alpha2 = float(k))                    # numbers of trees
end

function mech_report(stem; sizes = SIZES, nboot = NBOOT, nperm = NPERM, ntrees = 400)
    BLAS.set_num_threads(1)
    n = first(sizes)
    files(m) = [read_table("$stem-n$m-$s.csv") for s in ("train", "test")]
    tables = files(n)
    a, b = mech_data.(tables)
    lines = [join(["analysis", "gain", "lo", "hi", "question1", "question2", "r2_base", "alpha1", "alpha2"], ",")]
    function say(name, r)
        push!(lines, join([name; collect(values(r))], ","))
        println(rpad(name, 48), "gain ", round(r.gain; digits = 2), " % [", round(r.lo; digits = 2), ", ",
                round(r.hi; digits = 2), "]  ", get(r, :q1, ""), " / ", get(r, :q2, ""), "  R² of comparator ", round(r.r2_base; digits = 3))
        return r
    end
    flagged = map((1, 2)) do q
        g = shuffled(q, a, b; nperm)
        write("$stem-shuffled-q$q.csv", "gain\n" * join(g, "\n") * "\n")
        println("shuffled control, question $q: median gain ", round(median(g); digits = 3), " %, ", count(>(0), g), " of ", nperm,
                " positive", control_flagged(g) ? " — FLAGGED: investigate before interpreting" : "")
        control_flagged(g)
    end
    pair(q) = d -> (comparator(d, q), tested(d))
    third = [s < S_RANGE[1] + (S_RANGE[2] - S_RANGE[1]) / 3 ? 1 : s < S_RANGE[1] + 2(S_RANGE[2] - S_RANGE[1]) / 3 ? 2 : 3 for s in b.s]
    r1, thirds1 = add(pair(1), a, b; nboot, groups_te = third)
    say("DECISION 1: log Z added to C5", r1)
    r2, thirds2 = add(pair(2), a, b; nboot, groups_te = third)
    say("DECISION 2: log Z added to C5 and Bethe", r2)
    r1.q1 in (:supported, :strong) || println("Question 1 is not supported, so question 2 is not to be read as a decision.")
    for (q, r, th) in ((1, r1, thirds1), (2, r2, thirds2)), (k, x) in enumerate(th)
        say("question $q: third $k of the strengths", merge(r, (; x.gain, x.lo, x.hi, q1 = :descriptive, q2 = :descriptive)))
    end
    for c in LADDER[1:4]
        say("ladder: log Z added to $c", add(d -> (ladder(d, c), tested(d)), a, b; nboot))
    end
    for (lower, upper) in zip(LADDER, LADDER[2:end])
        say("ladder: $upper over $lower", step_gain(a, b, lower, upper; nboot))
    end
    for name in (:occupancy, :entropy, :bethe)
        say("$name added to C5", add(d -> (comparator(d, 1), tested(d, name)), a, b; nboot))
    end
    # Sets with a singular I + λA have no log |det| and are left out here only.
    defined(d) = (bad = Set(d.set[.!isfinite.(d.signed)]); subset(d, [!(s in bad) for s in d.set]))
    A, B = a, b
    a, b = defined(a), defined(b)
    println("singular I + λA: ", length(unique(A.set)) - length(unique(a.set)), " training and ",
            length(unique(B.set)) - length(unique(b.set)), " test sets left out of the two signed analyses")
    say("signed added to C5", add(d -> (comparator(d, 1), tested(d, :signed)), a, b; nboot))
    say("log Z added to C5 and signed", add(d -> (hcat(comparator(d, 1), tested(d, :signed)), tested(d)), a, b; nboot))
    a, b = A, B
    say("boosted trees (alphas: numbers of trees)", trees(a, b; nboot, ntrees))
    for m in sizes[2:end]
        u, v = mech_data.(files(m))
        for q in (1, 2)
            say("$m vertices: question $q", add(pair(q), u, v; nboot))
        end
    end
    say("absolute prevalence (base networks)", absolute((mech_data(t; base = true) for t in tables)...; nboot))
    write("$stem-summary.csv", join(lines, "\n") * "\n")
    return (; flagged, r1, r2)
end

# The gain of one comparator over the one before. Its new terms are many, so they keep their
# own penalty and enter as they are.
function step_gain(a, b, lower, upper; nboot)
    fold = pool_folds(a.set, NFOLDS, ANALYSIS_SEED)
    y, yt = outcome(a), outcome(b)
    e = map((lower, upper)) do c
        X = ladder(a, c)
        abs2.(yt .- ladder(b, c).X * fit2(X.X, y, X.group, fold).b)
    end
    r = paired_bootstrap(e[1], e[2], b.set, nboot, ANALYSIS_SEED)
    return (; r.gain, r.lo, r.hi, q1 = verdict2(r), q2 = equivalence(r), r2_base = 1 - sum(e[1]) / sum(abs2, yt),
            alpha1 = NaN, alpha2 = NaN)
end
