# The pilot: time, failures and the counts on each side of T = 0.05, on seeds of its own. No error is compared
# with, printed with or saved beside any score.
#
#     julia --project=experiments -t auto experiments/assignment/pilot.jl

using Dates, PermanentalNetworks
include("include.jl")

function pilot(io)
    say(x...) = (println(io, x...); println(x...); flush(stdout))
    sig(x) = round(x; sigdigits = 3)
    failures(rows) = join(["$y $(count(r -> !r[Symbol("ok_", y)], rows))" for y in METHODS], ", ")
    study_rows(:pilot, FAMILIES, (8,), 1)                                        # compile first
    say("== The families, ", N_PILOT, " matrices each. Counts are of matrices by Bethe's error T.")
    for f in FAMILIES, n in TEST_SIZES
        rows = study_rows(:pilot, (f,), (n,), N_PILOT)
        T = [r.T_bethe for r in rows]
        say(rpad(f, 11), " n = ", rpad(n, 3), " T > 0.05: ", lpad(count(>(ERROR_MARK), T), 2), ", at most: ", lpad(count(<=(ERROR_MARK), T), 2),
            " | T below ", T_FLOOR, ": ", lpad(count(<(T_FLOOR), T), 2), " | failed: ", failures(rows), " | Bethe by package ",
            count(r -> r.bethe_status === :package, rows), " | s per matrix: methods ",
            sig(mean(r -> sum(r[Symbol("sec_", y)] for y in METHODS), rows)), ", exact ", sig(mean(r -> r.sec_exact, rows)),
            " | at the ends of the temperature range ", count(r -> r.β < 1.05BETA_RANGE[1] || r.β > BETA_RANGE[2] / 1.05, rows))
    end
    say("\n== Large blocks, 4 matrices each")
    for K in (2, 3), n in BLOCK_SIZES
        rows = [block_row(K, n, k; split = :pilot) for k in 1:4]
        say(K, " blocks, n = ", rpad(n, 3), " | failed: ", failures(rows), " | s: methods ", sig(mean(r -> r.seconds, rows)), ", exact ", sig(mean(r -> r.sec_exact, rows)))
    end
    say("\n== Trapped bosons, 80 snapshots each. No average is compared with its exact value.")
    for N in (12, BOSE_SIZES...), t in BOSE_T
        trap = Trap(N, t)
        rows = Vector{Any}(undef, 80)
        wall = @elapsed Threads.@threads :greedy for k in eachindex(rows)
            rows[k] = bose_row(trap, t, k; split = :bosepilot)
        end
        say("N = ", rpad(N, 3), " t = ", t, " | failed: ", failures(rows), " | Bethe: ",
            join(["$s $(count(r -> r.bethe_status === s, rows))" for s in (:fast, :split, :package, :failed)], ", "),
            " | extra digits ", count(r -> r.bits > 53, rows), " | s per snapshot ", sig(mean(r -> r.seconds, rows)), ", on all threads ", sig(wall / 80))
    end
end

BLAS.set_num_threads(1)
mkpath(joinpath(@__DIR__, "results"))
open(joinpath(@__DIR__, "results", string(Dates.today(), "-pilot.txt")), "w") do io
    println(io, "Assignment study, pilot: time, failures and counts only, ", Dates.now())
    println(io, "Protocol: dev/plans/assignment-marginals.md; settings: experiments/assignment/settings.jl")
    println(io, "Synthetic matrices only; no external data.")
    print_provenance(io, ["MatrixPermanents" => revision(MatrixPermanents), "PermanentalNetworks" => revision(PermanentalNetworks)])
    pilot(io)
end
