# Every comparison of the protocol, from the files of a main run.
#
#     julia --project=experiments -t auto experiments/exchange/analyse.jl results/<date>-main

include("settings.jl")
include("stats.jl")
include("data.jl")
include("analysis.jl")

function main(stem)
    tables = Dict(n => read_table("$stem-n$n-pairs.csv") for n in SIZES)
    t = tables[PRIMARY_N]
    k = choose_kappa(sample(t, "train", PRIMARY_CAP))
    k == Int(num(read_table("$stem-kappa.csv"), "index")[1]) || error("κ differs from the one the run chose")
    lines = ["analysis,n,cap,kappa,gain,lo,hi,verdict,loss_base,loss_test,alpha_base,alpha_test,coef,ntrain,ntest"]
    function report(name, n, cap; kw...)
        r = analyse(tables[n], cap, k; kw...)
        push!(lines, join([name; n; cap; KAPPAS[k]; collect(values(r))], ","))
        println(rpad(name, 28), "n = ", rpad(n, 5), "cap ", cap, "  gain ", round(r.gain; digits = 2), " % [",
                round(r.lo; digits = 2), ", ", round(r.hi; digits = 2), "]  ", r.verdict)
    end
    # The control comes first: if it is flagged, nothing below may be interpreted.
    g = permutation_gains(t, PRIMARY_CAP, k)
    write("$stem-permutations.csv", "gain\n" * join(g, "\n") * "\n")
    println("shuffled control: median gain ", round(median(g); digits = 3), " %, ", count(>(0), g), " of ",
            length(g), " positive", control_flagged(g) ? " — FLAGGED: investigate before interpreting" : "")
    report("primary", PRIMARY_N, PRIMARY_CAP)
    report("over A (descriptive)", PRIMARY_N, PRIMARY_CAP; base = :A)
    report("nonlinear B", PRIMARY_N, PRIMARY_CAP; nonlinear = true)
    report("equal weight per pool", PRIMARY_N, PRIMARY_CAP; equalpools = true)
    report("outcome over relabellings", PRIMARY_N, PRIMARY_CAP; relabelled = true)
    for cap in CAPS[PRIMARY_N]
        cap == PRIMARY_CAP || report("other cap", PRIMARY_N, cap)
    end
    for n in SIZES
        n == PRIMARY_N || report("other size", n, PRIMARY_CAP)
    end
    report("ceiling (not evidence)", 25, PRIMARY_CAP; ceiling = true)
    write("$stem-summary.csv", join(lines, "\n") * "\n")
end

main(only(ARGS))
