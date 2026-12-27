# Draw the pools and compute everything the analysis needs.
#
#     julia --project=experiments -t auto experiments/exchange/generate.jl pilot
#     julia --project=experiments -t auto experiments/exchange/generate.jl main
#
# `pilot` writes run times and sampling errors only: no outcome or pᵢᵢ is saved or shown.
# `main` writes one row per pair and one per pool for each size, and refuses to start from
# uncommitted code. Pools run one after another, so that the times mean something.

using Dates, MatrixPermanents
include("settings.jl")
include("pools.jl")
include("data.jl")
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

function main(mode)
    mode in ("pilot", "main") || error("say which run: pilot or main")
    revisions = [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents, ExchangeClearing)]
    mode == "main" && any(r -> occursin("DIRTY", r.second), revisions) &&
        error("the main run must start from committed code")
    mkpath(RESULTS)
    pool_rows(12, :pilot, 1; caps = (2, 3, 4), nrelabel = 1, ceiling = true)     # compile
    idle_probability(saidman_pool(40; seed = 1).compat, 1.0; seed = 1)
    stem = joinpath(RESULTS, string(Dates.today(), "-", mode))
    write_provenance(stem * ".txt", "Exchange experiment, $mode run", revisions)
    for n in SIZES
        caps, nrelabel = CAPS[n], NRELABEL[n]
        splits = mode == "pilot" ? ((:pilot, NPILOT),) : ((:train, NTRAIN), (:test, NTEST))
        pairs, pools = [pair_header(caps, nrelabel)], [POOL_HEADER]
        for (split, m) in splits, k in 1:m
            t = @elapsed (rows, info) = pool_rows(n, split, pool_seed(split, n, k); caps, nrelabel,
                                                  ceiling = n <= 25)
            append!(pairs, rows)
            push!(pools, info)
            (mode == "pilot" || k % 10 == 0) && println(stderr, "n = $n, $split $k: ", round(t; digits = 1), " s")
        end
        write("$stem-n$n-pools.csv", join(pools, "\n") * "\n")
        mode == "main" && write("$stem-n$n-pairs.csv", join(pairs, "\n") * "\n")
    end
    println("wrote ", stem, "*")
end

main(isempty(ARGS) ? "" : ARGS[1])
