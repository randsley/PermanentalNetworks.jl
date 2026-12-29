# Every comparison of the protocol, from the files of a main run.

function original_excess(draws, base, k)
    set = parse.(Int, draws["set"])
    ids = parse.(Int, base["set"])
    ex(name) = [num(base, name)[i] - mean(num(draws, name)[set .== s]) for (i, s) in enumerate(ids)]
    return (; B = reduce(hcat, [ex(string(m)) for m in MEASURES]), z = ex("z_$k"), y = ex("prevalence_s2"), set = ids)
end

function report(stem; sizes = SIZES, nboot = NBOOT, nperm = NPERM)
    n = first(sizes)
    k = Int(num(read_table("$stem-kappa.csv"), "index")[1])
    tr, te = read_table("$stem-n$n-train.csv"), read_table("$stem-n$n-test.csv")
    a, b = centred(tr, k), centred(te, k)
    # The control comes first: if it is flagged, nothing below may be interpreted.
    g = permutation_gains(a, b; nperm)
    write("$stem-permutations.csv", "gain\n" * join(g, "\n") * "\n")
    println("κ = ", KAPPAS[k], "\nshuffled control: median gain ", round(median(g); digits = 3), " %, ", count(>(0), g),
            " of ", length(g), " positive", control_flagged(g) ? " — FLAGGED: investigate before interpreting" : "")
    lines = String[]
    function say(name, x, y)
        if length(unique(x.set)) < NFOLDS || isempty(y.set)
            println(rpad(name, 32), "not computed: too few sets with a defined outcome")
            return
        end
        r = compare(x, y; nboot)
        isempty(lines) && push!(lines, join(["analysis"; "kappa"; string.(keys(r))...; "ntrain"; "ntest"], ","))
        push!(lines, join([name; KAPPAS[k]; collect(values(r)); length(x.y); length(y.y)], ","))
        println(rpad(name, 32), "gain ", round(r.gain; digits = 2), " % [", round(r.lo; digits = 2), ", ", round(r.hi; digits = 2),
                "]  ", r.verdict, "  (RMSE ", round(r.rmse_gain; digits = 2), " %)  R² of B ", round(r.r2_base; digits = 3),
                "  ordering ", round(r.order_base; digits = 4), " → ", round(r.order_test; digits = 4))
    end
    say("primary (P2 against B2)", a, b)
    drop(x) = merge(x, (; B = x.B[:, 1:(end - 1)]))         # the spectral radius is the last measure
    say("ablation (P1 against B1)", drop(a), drop(b))
    σ = sqrt.(mean(abs2, a.B; dims = 1))
    σ[σ .<= 1e-12] .= 1.0
    bend(x) = merge(x, (; B = hcat(x.B, nonlinear_terms(x.B, x.set, σ))))
    say("nonlinear B2", bend(a), bend(b))
    for (name, col) in (("strength 1.25", "prevalence_s125"), ("strength 4", "prevalence_s4"),
                        ("10% infected at the start", "prevalence_start10"), ("share of runs extinct", "extinct_s2"),
                        ("prevalence in surviving runs", "surviving_s2"))
        say(name, centred(tr, k, col), centred(te, k, col))
    end
    for N in sizes[2:end]
        say("$N vertices", centred(read_table("$stem-n$N-train.csv"), k), centred(read_table("$stem-n$N-test.csv"), k))
    end
    # One row per set: the mean over training sets is removed, since nothing is centred here.
    u, v = [original_excess(t, read_table("$stem-n$n-$s-base.csv"), k) for (t, s) in ((tr, "train"), (te, "test"))]
    μB, μz, μy = mean(u.B; dims = 1), mean(u.z), mean(u.y)
    shift(x) = (; B = x.B .- μB, z = x.z .- μz, y = x.y .- μy, x.set)
    say("original networks", shift(u), shift(v))
    only_family(x, f) = (w = x.family .== f; (; B = x.B[w, :], z = x.z[w], y = x.y[w], set = x.set[w]))
    for f in string.(FAMILIES)                               # models fitted on every family
        say("family: $f (descriptive)", a, only_family(b, f))
    end
    write("$stem-summary.csv", join(lines, "\n") * "\n")
    noise(t, x, se) = (set = parse.(Int, t["set"]); mean(abs2, num(t, se)) /
                       (sum(abs2, centre(num(t, x), set)) / (length(set) - length(unique(set)))))
    open("$stem-noise-cost.txt", "w") do io
        for (N, t) in [n => te; [N => read_table("$stem-n$N-test.csv") for N in sizes[2:end]]]
            println(io, N, " vertices, test sets: noise share of within-set variance: prevalence ",
                    round(noise(t, "prevalence_s2", "stderr_s2"); sigdigits = 3), ", log Zλ / n ",
                    round(noise(t, "z_$k", "zse_$k"); sigdigits = 3), "; seconds per network: log Zλ ",
                    round(mean(num(t, "sec_z")); sigdigits = 3), ", B ", round(mean(num(t, "sec_measures")); sigdigits = 3))
            for m in unique(t["method_$k"])
                w = t["method_$k"] .== m
                println(io, "  ", m, ": ", count(w), " networks, largest standard error of log Zλ / n ",
                        round(maximum(num(t, "zse_$k")[w]); sigdigits = 3))
            end
        end
    end
    print(read("$stem-noise-cost.txt", String))
end
