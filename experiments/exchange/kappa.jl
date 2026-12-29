# Exploratory follow-up to the exchange experiment: pᵢᵢ at larger κ, on the primary
# training pools only. No test pool is computed or read. Run from the repository root with
#     julia --project=experiments -t auto kappa.jl <output stem>
# It saves after every pool, and goes on where it stopped.
using Dates, SHA, Printf, MatrixPermanents
const ROOT = pwd()
for f in ("settings", "pools") include(joinpath(ROOT, "experiments/exchange/$f.jl")) end
include(joinpath(ROOT, "benchmark/provenance.jl"))
const MORE = (100.0, 300.0, 1000.0)
function main(stem)
    revs = [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents, ExchangeClearing)]
    any(r -> occursin("DIRTY", r.second), revs) && error("start from committed code")
    if isfile(stem * ".txt")
        text = readlines(stem * ".txt")
        all(r -> "$(r.first): $(r.second)" in text, revs) || error("started with other revisions")
    else
        open(stem * ".txt", "w") do io
            println(io, "Exchange experiment, exploratory κ follow-up (training pools only), ", Dates.now())
            println(io, "κ = ", join(MORE, ", "), "; other settings: experiments/exchange/settings.jl")
            println(io, "Pools: ExchangeClearing.saidman_pool with SAIDMAN_2006. ", SAIDMAN_2006.source)
            println(io, "Script SHA-256: ", bytes2hex(sha256(read(@__FILE__))))
            print_provenance(io, revs)
        end
        write(stem * ".csv", "pool,kappa,lambda,method,status,sec,maxstderr,ess,p\n")
    end
    lines = filter(l -> count(==(','), l) == 8 && endswith(l, "|"), readlines(stem * ".csv")[2:end])
    n = Dict{String, Int}()
    for l in lines; s = split(l, ",")[1]; n[s] = get(n, s, 0) + 1; end
    lines = filter(l -> n[split(l, ",")[1]] == length(MORE), lines)
    write(stem * ".csv", join(["pool,kappa,lambda,method,status,sec,maxstderr,ess,p"; lines], "\n") * "\n")
    for k in 1:NTRAIN
        seed = pool_seed(:train, PRIMARY_N, k)
        get(n, string(seed), 0) == length(MORE) && continue
        A = saidman_pool(PRIMARY_N; seed).compat
        out = map(MORE) do κ
            r = idle_probability(A, κ; seed)
            join([seed; κ; r.λ; r.method; r.status; r.seconds; r.maxstderr; r.ess;
                  join([@sprintf("%.10g", x) for x in r.p], " ") * " |"], ",")
        end
        open(io -> println(io, join(out, "\n")), stem * ".csv", "a")
        println("pool $k of $NTRAIN"); flush(stdout)
    end
    println("finished")
end
main(only(ARGS))
