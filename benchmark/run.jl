# Time and accuracy of every method across n, density and λ.
#
#     julia --project=benchmark -t auto benchmark/run.jl [quick]
#
# Writes benchmark/results/<date>-<host-hash>.csv (one row per method and case) and a
# matching .txt with the machine and package versions. Matrices are random directed
# graphs with uniform(0, 1) weights on a fraction `density` of the off-diagonal entries
# (seeded); λ is a multiple of 1/r(A), r(A) the smaller of the largest row and column
# sums, so `lambda_r = λ r(A)` is comparable across sizes (the walk applies below 0.8).
# Errors are against the exact value where n is small enough to compute it.

using PermanentalNetworks, MatrixPermanents, LinearAlgebra, Random, Printf, Dates
using InteractiveUtils: versioninfo

const QUICK = "quick" in ARGS
const NS = QUICK ? [8, 12] : [8, 12, 16, 20, 30, 50]
const DENSITIES = [0.1, 0.3]
const LAMBDA_R = [0.3, 1.0, 3.0]
const EXACT_MAX = 20
const SIS_SAMPLES = 2000
const SEED = 1

randgraph(rng, n, p) = [i != j && rand(rng) < p ? rand(rng) : 0.0 for i in 1:n, j in 1:n]
radius(A) = min(maximum(sum(A; dims = 2)), maximum(sum(A; dims = 1)))

function timed(f)
    t = @elapsed r = try
        f()
    catch e
        e isa ArgumentError ? e : rethrow()
    end
    return r, t
end

function main()
    rows = String[]
    push!(rows, "kind,n,density,lambda_r,requested,method,seconds,logZ,abs_err_logZ,loglower,logupper," *
                "logstderr,max_abs_err_P,status")
    fmt(x) = x isa Nothing ? "" : x isa Real ? (isfinite(x) ? @sprintf("%.10g", x) : string(x)) : string(x)
    # warm-up (compilation)
    W0 = randgraph(Xoshiro(0), 6, 0.5)
    for m in (:exact, :sis, :bethe)
        logpartition(W0; λ = 0.5, method = m, seed = 1, nsamples = 10)
        marginals(W0; λ = 0.5, method = m, seed = 1, nsamples = 10)
    end
    logpartition(W0 ./ 10; λ = 0.1, method = :walk, seed = 1, nsamples = 10)
    S0 = W0 + W0'
    matching_partition(S0; λ = 1.0, method = :exact)
    matching_partition(S0; λ = 1.0, method = :glauber, seed = 1, nsweeps = 2)

    for n in NS, d in DENSITIES, lr in LAMBDA_R
        rng = Xoshiro(hash((SEED, n, d)) % UInt64)
        A = randgraph(rng, n, d)
        r = radius(A)
        r > 0 || continue
        λ = lr / r
        exact = n <= EXACT_MAX ? logpartition(A; λ, method = :exact).logZ : nothing
        Pex = n <= EXACT_MAX ? marginals(A; λ, method = :exact).P : nothing
        for m in (:exact, :walk, :sis, :bethe, :auto)
            m === :exact && n > EXACT_MAX && continue
            res, t = timed(() -> logpartition(A; λ, method = m, seed = SEED, nsamples = SIS_SAMPLES))
            if res isa ArgumentError
                push!(rows, join(["logpartition", n, d, lr, m, "", fmt(t), "", "", "", "", "", "",
                                  "refused"], ","))
                continue
            end
            err = exact === nothing ? nothing : abs(res.logZ - exact)
            push!(rows, join(["logpartition", n, d, lr, m, res.method, fmt(t), fmt(res.logZ), fmt(err),
                              fmt(res.loglower), fmt(res.logupper), fmt(res.logstderr), "",
                              res.status], ","))
        end
        for m in (:exact, :sis, :bethe)
            m === :exact && n > EXACT_MAX && continue
            res, t = timed(() -> marginals(A; λ, method = m, seed = SEED, nsamples = SIS_SAMPLES,
                                           allow_random = false))
            perr = Pex === nothing ? nothing : maximum(abs.(res.P .- Pex))
            push!(rows, join(["marginals", n, d, lr, m, res.method, fmt(t), fmt(res.logZ), "", "", "",
                              "", fmt(perr), res.partition.status], ","))
        end
        # matching partition function on the symmetrised graph, λ per edge
        S = A + A'
        λm = lr / maximum(sum(S; dims = 2))
        mex = n <= 24 ? matching_partition(S; λ = λm, method = :exact) : nothing
        for m in (:exact, :glauber)
            m === :exact && mex === nothing && continue
            res, t = timed(() -> matching_partition(S; λ = λm, method = m, seed = SEED))
            err = mex === nothing ? nothing : abs(res.logZ - mex.logZ)
            perr = mex === nothing ? nothing : maximum(abs.(res.P .- mex.P))
            push!(rows, join(["matching", n, d, lr, m, res.method, fmt(t), fmt(res.logZ), fmt(err),
                              "", "", fmt(res.logstderr), fmt(perr), "ok"], ","))
        end
        println(stderr, "done n = $n, density = $d, λr = $lr")
    end

    host = string(hash(gethostname()) % UInt32; base = 16)
    stem = joinpath(@__DIR__, "results", string(Dates.today(), "-", host, QUICK ? "-quick" : ""))
    write(stem * ".csv", join(rows, "\n") * "\n")
    open(stem * ".txt", "w") do io
        println(io, "Benchmark run ", Dates.now(), QUICK ? " (quick)" : "")
        println(io, "CPU: ", Sys.cpu_info()[1].model, " (", Sys.CPU_THREADS, " logical cores)")
        println(io, "Memory: ", round(Sys.total_memory() / 2^30; digits = 1), " GiB")
        println(io, "OS: ", Sys.KERNEL, " ", Sys.MACHINE)
        println(io, "Julia threads: ", Threads.nthreads())
        println(io, "SIS samples per run: ", SIS_SAMPLES, "; seed: ", SEED)
        println(io)
        versioninfo(io)
        println(io)
        for (name, mod) in (("PermanentalNetworks", PermanentalNetworks),
                            ("MatrixPermanents", MatrixPermanents))
            dir = pkgdir(mod)
            rev = try
                readchomp(`git -C $dir rev-parse HEAD`)
            catch
                string(pkgversion(mod))
            end
            println(io, name, ": ", rev)
        end
    end
    println("wrote ", stem, ".csv and .txt")
end

main()
