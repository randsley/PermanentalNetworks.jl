# The protocol's comparisons, controls first, from the files of a run.

_pct(x) = string(round(100x; digits = 1), " %")
_sig(x) = round(x; sigdigits = 3)

# Families (or cells) where a method needed for the decisions failed on more than 2 % of the matrices.
function too_many_failures(rows, key)
    bad = Any[]
    for g in unique(key.(rows))
        r = filter(x -> key(x) == g, rows)
        share = count(x -> !(x.ok_sinkhorn && x.ok_bethe && x.ok_corrected), r) / length(r)
        share > MAX_FAILED && push!(bad, g => share)
    end
    return bad
end

function report(stem; io = stdout, nboot = NBOOT, nshuffle = 20)
    say(x...) = println(io, x...)
    tuning_rows, test_rows = read_rows("$stem-tuning.csv"), read_rows("$stem-test.csv")
    tuning, test = decision_table(tuning_rows), decision_table(test_rows)
    failed = [too_many_failures(tuning_rows, r -> r.family); too_many_failures(test_rows, r -> r.family)]
    say("Matrices: tuning ", length(tuning.T), " of ", length(tuning_rows), ", test ", length(test.T), " of ", length(test_rows))
    isempty(failed) || say("NO VERDICT for families with over 2 % failures: ", failed)

    say("\n== Control: G shuffled within family and size; it must give no gain")
    rng = Xoshiro(7)
    gains = [decision1(shuffled(tuning, rng), shuffled(test, rng); nboot = 2).gain for _ in 1:nshuffle]
    say("median gain ", _sig(median(gains)), " %, largest ", _sig(maximum(gains)), " %, of ", nshuffle)

    say("\n== Decision 1: does G add to the baseline, on the unseen families?")
    d1 = decision1(tuning, test; nboot)
    say("gain ", _sig(d1.gain), " % [", _sig(d1.lo), ", ", _sig(d1.hi), "]: ", d1.verdict)
    foreach(p -> say("  ", p[1], ": ", _sig(p[2]), " %"), d1.by_family)

    say("\n== Decision 2: is the warning usable, on every unseen family?")
    d2 = decision2(d1.full, tuning, test)
    for f in d2.families
        say("  ", rpad(f.family, 11), " wrong ", f.wrong, ", right ", f.right, " | caught ", _pct(f.caught), ", false alarms ", _pct(f.false_alarm), ": ", f.verdict)
    end
    say("overall: ", d2.verdict, "; threshold on predicted T ", _sig(exp(d2.cut)))

    say("\n== Decision 3: is the warning contradicted at large N?")
    factor = smearing(d1.full, tuning)
    results = Any[]
    for N in BOSE_SIZES, t in BOSE_T
        rows = read_rows("$stem-bose-$N-$t.csv")
        unsolved = count(r -> !(r.ok_sinkhorn && r.ok_bethe && r.ok_corrected), rows) / length(rows)
        c = columns(filter(r -> r.ok_sinkhorn && r.ok_bethe && r.ok_corrected, rows))
        predicted = factor .* exp.(predict(d1.full, design((; n = c.N, c.H, c.top, c.SB, c.G), test_inputs)))
        r = bias_against_warning(c.trace_bethe, c.own_fixed, Trap(N, t).fixed, predicted)
        push!(results, (; N, t, unsolved, r...))
        say("  N = ", rpad(N, 3), " t = ", t, " | bias of Bethe ", _sig(r.bias), " (standard error ", _sig(r.se), "), predicted T ", _sig(r.predicted),
            unsolved > MAX_FAILED ? " | NO VERDICT: unsolved $(_pct(unsolved))" : r.contradicted ? " | CONTRADICTED" : "")
    end
    judged = filter(r -> r.unsolved <= MAX_FAILED, results)
    verdict = any(r -> r.contradicted, judged) ? :contradicted : length(judged) < length(results) ? :no_verdict : :not_contradicted
    say("overall: ", verdict, "; predicted log T is turned into T with a factor ", _sig(factor))

    say("\n== N = 12, where T is known: Bethe's bias, its mean T, and the mean predicted T")
    for t in BOSE_T
        c = columns(read_rows("$stem-bose-12-$t.csv"))
        p = factor .* exp.(predict(d1.full, design((; n = c.N, c.H, c.top, c.SB, c.G), test_inputs)))
        say("  t = ", t, ": ", _sig(mean(c.trace_bethe .- c.trace_exact)), ", ", _sig(mean(c.T_bethe)), ", ", _sig(mean(p)))
    end

    say("\n== Secondary, no verdict: mean errors by method on the test matrices")
    for f in FAMILIES
        c = columns(filter(r -> r.family === f, test_rows))
        for x in (:T, :logloss, :logabs, :calibration)
            v = [mean(filter(isfinite, c[Symbol(x, "_", y)])) for y in METHODS]
            say("  ", rpad(f, 11), rpad(x, 12), join([string(y, " ", _sig(e)) for (y, e) in zip(METHODS, v)], ", "), " | best: ", METHODS[argmin(v)])
        end
    end
    say("\nEstimates of 0 where P > 0: ", join([string(y, " ", sum(r[Symbol("zeros_", y)] for r in test_rows)) for y in METHODS], ", "),
        "; matrices where the raw corrected form is negative somewhere: ", _pct(mean(r -> r.raw_negative > 0, test_rows)))
    ranks(x) = invperm(sortperm(x))
    say("Rank correlation with Bethe's T on the unseen families:")
    for f in UNSEEN_FAMILIES
        s = subset(test, findall(==(f), test.family))
        say("  ", rpad(f, 11), join([string(q, " ", _sig(cor(ranks(s[q]), ranks(s.T)))) for q in (:G, :SB, :H, :four)], ", "))
    end
    say("\n== Large blocks: mean T by method")
    blocks = read_rows("$stem-blocks.csv")
    for K in (2, 3), n in BLOCK_SIZES
        r = filter(x -> x.blocks == K && x.n == n, blocks)
        say("  ", K, " blocks, n = ", rpad(n, 3), " ", join([string(y, " ", _sig(mean(x -> x[Symbol("T_", y)], r))) for y in METHODS], ", "))
    end
    say("\n== Large N: bias of each method against N (tr P̂ / N), and of Bethe's condensate share")
    for t in BOSE_T, N in (12, BOSE_SIZES...)
        c, trap = columns(read_rows("$stem-bose-$N-$t.csv")), Trap(N, t)
        bias(y, own, f) = _sig(mean(y) - cov(y, own) / var(own) * (mean(own) - f) - f)
        say("  t = ", t, ", N = ", rpad(N, 3), " ", join([string(y, " ", bias(c[Symbol("trace_", y)], c.own_fixed, trap.fixed)) for y in METHODS], ", "),
            " | condensate ", bias(c.ground_bethe, c.own_ground, trap.ground), " of ", _sig(trap.ground))
    end
    return (; d1, d2, results, verdict3 = verdict, gains)
end
