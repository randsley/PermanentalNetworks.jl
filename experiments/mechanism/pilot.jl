# The pilot: run time and noise only, on 20 sets of 50 vertices and 4 of 100. Prevalence is
# never compared with, printed with or saved beside any predictor.
#
#     julia --project=experiments -t auto experiments/mechanism/pilot.jl

include("include.jl")

function mech_pilot(io, n, nsets; margin)
    say(x...) = (println(io, x...); println(x...); flush(stdout))
    sig(x) = round(x; sigdigits = 3)
    file = joinpath(mktempdir(), "pilot.csv")
    redirect_stdout(() -> append_mech(file, n, :pilot, nsets; margin, networks = 1:SETSIZE), devnull)
    t = read_table(file)
    set = parse.(Int, t["set"])
    within(x) = sum(abs2, centre(x, set)) / (length(x) - length(unique(set)))
    say("\n== ", n, " vertices, ", nsets, " sets, ", length(set), " networks")
    for c in M_TIMES
        say(c, ": ", sig(mean(num(t, c))), " s per network")
    end
    p = num(t, "prevalence")
    say("prevalence: ", sig(minimum(p)), " to ", sig(maximum(p)), "; noise share of the within-set variance ",
        sig(mean(abs2, num(t, "stderr")) / within(p)), "; extinct runs, mean ", sig(mean(num(t, "extinct"))))
    say("log Zλ / n: noise share ", sig(mean(abs2, num(t, "zse")) / within(num(t, "z"))))
    for c in ("z_status", "z_method", "bethe_status", "marginal_status")
        say(c, ": ", join(["$x $(count(==(x), t[c]))" for x in unique(t[c])], ", "))
    end
    margin || return
    # The noise of occupancy and entropy, from a second seed.
    again = map(1:length(set)) do i
        k = set[i] - mech_seed(:pilot, n, 0)
        A = matched_set(n, k, set[i]).draws[parse(Int, t["network"][i])]
        r = marginals(A; λ = num(t, "lambda")[i], seed = i, nsamples = MARGINAL_SAMPLES, maxwork = MARGINAL_WORK)
        (occupancy(r) / n, configuration_entropy(r) / n)
    end
    for (j, c) in enumerate(("occupancy", "entropy"))
        x = num(t, c)
        say(c, " / n: noise share ", sig(mean(abs2, x .- getindex.(again, j)) / 2 / within(x)))
    end
end

function main()
    open(joinpath(@__DIR__, "results", string(Dates.today(), "-pilot.txt")), "w") do io
        println(io, "Mechanism experiment, pilot: run times and noise only, ", Dates.now())
        println(io, "Protocol: dev/plans/contagion-mechanism.md; settings: experiments/mechanism/settings.jl")
        print_provenance(io, [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents)])
        mech_rows(50, :pilot, M_PILOT + 1; nruns = 10)                   # compile first
        mech_pilot(io, 50, M_PILOT; margin = true)
        mech_pilot(io, 100, 4; margin = false)
    end
end

main()
