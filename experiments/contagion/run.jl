# The two stages of the main run. The numbers are arguments so that the tests can rehearse
# it on small networks with other seeds.

function write_header(file, title, revs)
    open(file, "w") do io
        println(io, title, ", ", Dates.now())
        println(io, "Protocol: dev/plans/contagion-tests.md; settings: experiments/contagion/settings.jl")
        println(io, "Synthetic networks and simulated contagion only; no external data.")
        print_provenance(io, revs)
    end
end

function main_run(stem, revs; ntrain = NTRAIN, ntest = NTEST, sizes = SIZES, nruns = NRUNS)
    n = first(sizes)
    train = "$stem-n$n-train.csv"
    if isfile(stem * ".txt")
        if !all(r -> "$(r.first): $(r.second)" in readlines(stem * ".txt"), revs)
            same = reproduces(train, n, :train; nruns)
            isempty(same) && error("$stem was started with other revisions, which these do not reproduce: " *
                                   "finish it with those, or start a new run")
            open(stem * ".txt", "a") do io
                println(io, "\nContinued ", Dates.now(), " with the revisions below, which reproduce exactly the saved sets ",
                        join(same, ", "))
                foreach(r -> println(io, r.first, ": ", r.second), revs)
            end
        end
    else
        write_header(stem * ".txt", "Contagion experiment, main run", revs)
    end
    if !isfile("$stem-workload.csv")
        t = @elapsed w = workload("$stem-workload.csv", ntrain, ntest, sizes)
        println("workload of $(length(w)) networks estimated in ", round(t; digits = 1), " s; largest exact work ",
                maximum(r.exact_work for r in w))
        flush(stdout)
    end
    # Stage 1: every κ on the training sets, and the choice of κ from them alone.
    append_sets(train, n, :train, ntrain; nruns)
    t = read_table(train)
    c = [centred(t, k) for k in eachindex(KAPPAS)]
    k = choose_kappa(c[1].B, reduce(hcat, [x.z for x in c]), c[1].y, c[1].set)
    write("$stem-kappa.csv", "index,kappa\n$k,$(KAPPAS[k])\n")
    println("chosen κ = ", KAPPAS[k])
    # Stage 2: that κ only.
    append_sets("$stem-n$n-test.csv", n, :test, ntest; ks = k, nruns)
    for (split, m) in ((:train, ntrain), (:test, ntest))
        append_sets("$stem-n$n-$split-base.csv", n, split, m; ks = k, nruns, networks = 0:0, contagion = ("s2",))
    end
    for N in sizes[2:end], (split, m) in ((:train, ntrain), (:test, ntest))
        append_sets("$stem-n$N-$split.csv", N, split, m; ks = k, nruns, contagion = ("s2",))
    end
    println("finished ", stem)
end
