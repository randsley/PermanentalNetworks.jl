# The main run: training sets, then test sets, then 100 vertices. Resumable. The numbers are
# arguments so that the tests can rehearse it on small networks.

function mech_run(stem, revs; sizes = SIZES, ntrain = (M_TRAIN, M_TRAIN_LARGE), ntest = (M_TEST, M_TEST_LARGE), kw...)
    if isfile(stem * ".txt")
        all(r -> "$(r.first): $(r.second)" in readlines(stem * ".txt"), revs) ||
            error("$stem was started with other revisions: finish it with those, or start a new run")
    else
        open(stem * ".txt", "w") do io
            println(io, "Mechanism experiment, main run, ", Dates.now())
            println(io, "Protocol: dev/plans/contagion-mechanism.md; settings: experiments/mechanism/settings.jl")
            println(io, "Synthetic networks and simulated contagion only; no external data.")
            print_provenance(io, revs)
        end
    end
    for (i, n) in enumerate(sizes), (split, m) in ((:train, ntrain[i]), (:test, ntest[i]))
        # Base networks and marginals serve secondary analyses at the first size only.
        append_mech("$stem-n$n-$split.csv", n, split, m; kw..., margin = i == 1, networks = i == 1 ? (0:SETSIZE) : (1:SETSIZE))
    end
    println("finished ", stem)
end
