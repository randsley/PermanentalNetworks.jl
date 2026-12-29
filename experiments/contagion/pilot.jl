# The pilot: run time and noise only.
#
#     julia --project=experiments -t auto experiments/contagion/pilot.jl
#
# Prevalence and log Zλ / n are never compared, printed together or saved per network: only
# summaries of each on its own are written.

using Dates, MatrixPermanents, SHA
include("settings.jl")
include("networks.jl")
include("sis.jl")
include("analysis.jl")
include("../../benchmark/provenance.jl")

const PILOT_SETS = Dict(50 => NPILOT, 100 => 4)          # 5 and 1 per family
sig(x) = round(x; sigdigits = 3)

# Share of the within-set variance of the estimates that is noise with these standard errors.
noise_share(x, se, set) = mean(abs2, se) / (sum(abs2, centre(x, set)) / (length(x) - length(unique(set))))

function pilot(io, n)
    seeds = [set_seed(:pilot, n, k) for k in 1:PILOT_SETS[n]]
    sets = [matched_set(n, k, s) for (k, s) in enumerate(seeds)]
    nets = [(A, s.degree, s.radius, seed * 10 + j, seed) for (s, seed) in zip(sets, seeds) for (j, A) in enumerate(s.draws)]
    set = last.(nets)
    say(x...) = (println(io, x...); println(x...); flush(stdout); flush(io))
    say("\n== ", n, " vertices, ", length(sets), " sets, ", length(nets), " networks")
    say("measures: ", sig(@elapsed([measures(x[1]) for x in nets]) / length(nets)), " s per network")
    for (name, c, share) in (("strength 1.25", 1.25, 1.0), ("strength 2", 2.0, 1.0), ("strength 4", 4.0, 1.0),
                             ("strength 2, 10% infected at the start", 2.0, 0.1))
        r = Vector{Any}(undef, length(nets))
        t = @elapsed Threads.@threads for i in eachindex(nets)
            A, _, ρ, seed, _ = nets[i]
            r[i] = sis(A, c / ρ; seed, share)
        end
        x, se = [a.prevalence for a in r], [a.stderr for a in r]
        say("SIS, ", name, ", ", NRUNS, " runs: ", sig(t / length(nets)), " s per network (all threads); prevalence ",
            sig(minimum(x)), " to ", sig(maximum(x)), ", mean ", sig(mean(x)), "; largest standard error ", sig(maximum(se)),
            "; noise share of the within-set variance ", sig(noise_share(x, se, set)),
            "; extinct runs, mean ", sig(mean(a.extinct for a in r)), ", largest ", sig(maximum(a.extinct for a in r)))
    end
    for κ in KAPPAS
        z, sec = Any[], Float64[]
        for (A, d, _, seed, _) in nets
            push!(sec, @elapsed push!(z, only(cycle_density(A, d, (κ,), seed))))
        end
        x, se = [a.value for a in z], [a.stderr for a in z]
        methods, statuses = [a.method for a in z], [a.status for a in z]
        say("log Zλ / n, κ = ", κ, ": ", sig(mean(sec)), " s per network, largest ", sig(maximum(sec)), "; largest standard error ",
            sig(maximum(se)), "; noise share of the within-set variance ", sig(noise_share(x, se, set)), "; ",
            join(["$m $(count(==(m), methods))" for m in unique(methods)], ", "), "; status ", join(unique(statuses), ", "))
    end
end

function main()
    # Compile first, on a network of no experiment.
    s = matched_set(50, 1, 999_000_001)
    measures(s.draws[1]); sis(s.draws[1], 2 / s.radius; seed = 1); cycle_density(s.draws[1], s.degree, (1.0,), 1)
    open(joinpath(@__DIR__, "results", string(Dates.today(), "-pilot.txt")), "w") do io
        println(io, "Contagion experiment, pilot: run times and noise only, ", Dates.now())
        println(io, "Protocol: dev/plans/contagion-tests.md; settings: experiments/contagion/settings.jl")
        println(io, "Script SHA-256: ", bytes2hex(sha256(read(@__FILE__))))
        print_provenance(io, [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents)])
        foreach(n -> pilot(io, n), SIZES)
    end
end

main()
