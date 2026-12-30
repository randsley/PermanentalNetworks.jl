# The report of a run: controls and failures first, then the decisions, then what carries no verdict.

using Printf

_p(x) = @sprintf("%.1f %%", 100x)
_f(x) = @sprintf("%.4f", x)
_name(c) = "$(c[1]), n = $(c[2])"

function averaged_report(rows; io = stdout, nboot = NBOOT)
    say(x...) = println(io, x...)
    tables = Dict(error_table(rows))
    deciding, large = [tables[c] for c in DECIDING], tables[LARGE]
    say("== Matrices, and failures")
    for c in CELLS
        r = cell(rows, c)
        say(rpad(_name(c), 22), length(usable(r)), " of ", length(r), " used | failed: ",
            join(["$(NAMES[y]) $(count(x -> !x[Symbol("ok_", y)], r))" for y in COMPARED if y !== :average], ", "),
            " | largest error of a row or column sum of P ", @sprintf("%.1e", maximum(x -> x.sums, r)))
    end
    say("\n== Control: labels swapped at random within matrices. Decision 1 must not pass; mean difference under ", NEAR_ZERO)
    for y in CANDIDATES
        s = swapped(deciding, y, Xoshiro(11))
        d, Δ = safer(s, y; nboot), mean(mean(t[y] .- t.bethe) for t in s)
        say(rpad(NAMES[y], 10), "decision 1: ", d.verdict, ", mean difference ", _f(Δ), ": ", d.verdict !== :pass && abs(Δ) < NEAR_ZERO ? "as it should be" : "CONTROL FAILED")
    end
    verdicts = map(CANDIDATES) do y
        small, big = too_many(rows, y, DECIDING), too_many(rows, y, (LARGE,))
        d1, d2 = safer(deciding, y; failed = small, nboot), no_price(deciding, y; failed = small, nboot)
        d3 = still_so(large, y; failed = big, nboot)
        say("\n== Candidate: ", NAMES[y])
        say("1. Safer? share with T > ", LARGE_ERROR, ": ", _p(d1.share), " against Bethe's ", _p(d1.bethe), " (", d1.count, " matrices); difference ",
            _p(d1.estimate), " [", _p(d1.lo), ", ", _p(d1.hi), "]: ", d1.verdict)
        say("2. No price? ", d2.verdict)
        for (c, m, b) in zip(DECIDING, d2.means, d2.bounds)
            say("     ", rpad(_name(c), 22), "mean difference ", _f(m), ", upper bound ", _f(b))
        end
        say("3. At n = 100? mean difference ", _f(d3.mean), ", upper bound ", _f(d3.bound), "; share with T > ", LARGE_ERROR, ": ", _p(d3.share),
            " against ", _p(d3.bethe), ": ", d3.verdict)
        (d1.verdict, d2.verdict, d3.verdict)
    end
    v = rivals(deciding; nboot)
    say("\n== Average against γ = 0.9: mean difference ", _f(v.estimate), " [", _f(v.lo), ", ", _f(v.hi), "]; the average ", v.wins ? "beats it" : "does not beat it")
    say("\n== Outcome: ", outcome_of(verdicts..., v.wins))

    say("\n== No verdict from here on. Mean over the matrices used; time in ms, all, on one thread")
    for c in CELLS
        r = usable(cell(rows, c))
        say("\n", _name(c))
        say("  ", rpad("", 20), lpad("T", 8), lpad("T > 0.1", 10), lpad("log loss", 10), lpad("log error", 11), lpad("calibr.", 9), lpad("zeros", 7), lpad("ms", 9))
        for y in COMPARED
            m(x) = mean(z -> z[Symbol(x, "_", y)], r)
            say("  ", rpad(NAMES[y], 20), lpad(_f(m("T")), 8), lpad(_p(mean(z -> z[Symbol("T_", y)] > LARGE_ERROR, r)), 10), lpad(_f(m("logloss")), 10),
                lpad(_f(m("logabs")), 11), lpad(_f(m("calibration")), 9), lpad(sum(z -> z[Symbol("zeros_", y)], r), 7), lpad(@sprintf("%.2f", 1000m("sec")), 9))
        end
        cuts = quantile([z.H for z in r], (1 / 3, 2 / 3))
        third(z) = 1 + (z.H > cuts[1]) + (z.H > cuts[2])
        for q in 1:3
            w = filter(z -> third(z) == q, r)
            isempty(w) && continue
            say("  entropy third ", q, ", mean T: ", join(["$(NAMES[y]) $(_f(mean(z -> z[Symbol("T_", y)], w)))" for y in COMPARED], ", "))
        end
    end
end
