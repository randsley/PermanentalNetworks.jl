# Draw the pools and compute everything the analysis needs.
#
#     julia --project=experiments -t auto experiments/exchange/generate.jl pilot
#     julia --project=experiments -t auto experiments/exchange/generate.jl main [<date>-main]
#
# `pilot` writes run times and sampling errors only: no outcome or pᵢᵢ is saved or shown.
# `main` writes one row per pair and one per pool for each size, and refuses to start from
# uncommitted code. It computes every κ on the primary training pools only, chooses κ, and
# uses that one everywhere else. It saves after every pool; naming an interrupted run goes
# on with it. With other revisions it does so only if they reproduce saved pools exactly,
# and records them. Pools run one after another, so that the times
# mean something.

using Dates, MatrixPermanents
include("settings.jl")
include("pools.jl")
include("stats.jl")
include("data.jl")
include("analysis.jl")
include("../../benchmark/provenance.jl")

const RESULTS = joinpath(@__DIR__, "results")

function write_provenance(file, title, revisions)
    open(file, "w") do io
        println(io, title, ", ", Dates.now())
        println(io, "Protocol: dev/plans/exchange-experiment.md; settings: experiments/exchange/settings.jl")
        println(io, "Pools: ExchangeClearing.saidman_pool with SAIDMAN_2006. ", SAIDMAN_2006.source)
        println(io, "Parameters: ", Base.structdiff(SAIDMAN_2006, NamedTuple{(:source,)}))
        print_provenance(io, revisions)
    end
end

revisions() = [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents, ExchangeClearing)]

function pilot()
    stem = joinpath(RESULTS, string(Dates.today(), "-pilot"))
    write_provenance(stem * ".txt", "Exchange experiment, pilot run", revisions())
    for n in SIZES
        info = map(1:NPILOT) do k
            pool_rows(n, :pilot, pool_seed(:pilot, n, k); caps = CAPS[n], nrelabel = NRELABEL[n],
                      ceiling = n <= 25)[2]
        end
        write("$stem-n$n-pools.csv", join([POOL_HEADER; info], "\n") * "\n")
    end
    println("wrote ", stem, "*")
end

function main_run(stem)
    revs = revisions()
    any(r -> occursin("DIRTY", r.second), revs) && error("the main run must start from committed code")
    if isfile(stem * ".txt")
        text = readlines(stem * ".txt")
        if !all(r -> "$(r.first): $(r.second)" in text, revs)
            same = reproduces("$stem-n$PRIMARY_N", PRIMARY_N, :train; caps = CAPS[PRIMARY_N],
                              nrelabel = NRELABEL[PRIMARY_N], ceiling = PRIMARY_N <= 25,
                              ks = eachindex(KAPPAS))
            isempty(same) && error("$stem was started with other revisions, which these do not " *
                                   "reproduce: finish it with those, or start a new run")
            open(stem * ".txt", "a") do io
                println(io, "\nContinued ", Dates.now(), " with the revisions below, which reproduce ",
                        "exactly the saved pools ", join(same, ", "))
                foreach(r -> println(io, r.first, ": ", r.second), revs)
            end
        end
    else
        write_provenance(stem * ".txt", "Exchange experiment, main run", revs)
    end
    go(n, split, m, ks) = append_pools(stem, n, split, [pool_seed(split, n, k) for k in 1:m]; ks,
                                       caps = CAPS[n], nrelabel = NRELABEL[n], ceiling = n <= 25)
    # Stage 1: every κ on the primary training pools, and the choice of κ from them alone.
    go(PRIMARY_N, :train, NTRAIN, eachindex(KAPPAS))
    train = sample(read_table("$stem-n$PRIMARY_N-pairs.csv"), "train", PRIMARY_CAP)
    k = choose_kappa(train)
    write("$stem-kappa.csv", "index,kappa\n$k,$(KAPPAS[k])\n")
    println("chosen κ = ", KAPPAS[k])
    # Stage 2: that κ everywhere else, the primary test pools first.
    go(PRIMARY_N, :test, NTEST, k)
    for n in SIZES
        n == PRIMARY_N && continue
        go(n, :train, NTRAIN, k)
        go(n, :test, NTEST, k)
    end
    println("finished ", stem)
end

function main(args)
    mode = isempty(args) ? "" : args[1]
    mode in ("pilot", "main") || error("say which run: pilot or main")
    mkpath(RESULTS)
    pool_rows(12, :pilot, 1; caps = (2, 3, 4), nrelabel = 1, ceiling = true)     # compile
    idle_probability(saidman_pool(40; seed = 1).compat, 1.0; seed = 1)
    mode == "pilot" && return pilot()
    return main_run(joinpath(RESULTS, length(args) > 1 ? args[2] : string(Dates.today(), "-main")))
end

main(ARGS)
