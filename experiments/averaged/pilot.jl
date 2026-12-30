# The pilot: time, failures and Bethe's count of T > 0.1, on seeds of its own. No error of another method is
# printed or saved.
#
#     julia --project=experiments -t auto experiments/averaged/pilot.jl

using Dates, PermanentalNetworks
include("include.jl")

function averaged_pilot(io)
    say(x...) = (println(io, x...); println(x...); flush(stdout))
    sig(x) = round(x; sigdigits = 3)
    foreach(c -> averaged_row(:test, c..., 1), CELLS)                             # compile first
    total = 0
    for c in CELLS
        wall = @elapsed rows = averaged_rows(:pilot, (c,), N_TRIAL)
        large = count(r -> r.ok_bethe && r.T_bethe > LARGE_ERROR, rows)
        c in DECIDING && (total += large)
        say(rpad(_name(c), 22), "Bethe's T > 0.1: ", lpad(large, 2), " of ", N_TRIAL, " | failed: ",
            join(["$(NAMES[y]) $(count(r -> !r[Symbol("ok_", y)], rows))" for y in COMPARED if y !== :average], ", "), " | Bethe: ",
            join(["$s $(count(r -> r.bethe_status === s, rows))" for s in (:fast, :split, :package, :failed)], ", "))
        say("    ms per matrix: ", join(["$(NAMES[y]) $(sig(1000mean(r -> r[Symbol("sec_", y)], rows)))" for y in COMPARED if y !== :average], ", "),
            ", exact ", sig(1000mean(r -> r.sec_exact, rows)), " | ", N_MAIN, " matrices on ", Threads.nthreads(), " threads: about ", sig(wall / N_TRIAL * N_MAIN / 60), " min")
    end
    say("\nIn the four deciding cells: ", total, " of ", 4N_TRIAL, ", so about ", round(Int, total / N_TRIAL * N_MAIN), " expected in the main run; decision 1 needs ", MIN_LARGE)
end

BLAS.set_num_threads(1)
mkpath(joinpath(@__DIR__, "results"))
open(joinpath(@__DIR__, "results", string(Dates.today(), "-pilot.txt")), "w") do io
    println(io, "Averaged marginals, pilot: time, failures and Bethe's count only, ", Dates.now())
    println(io, "Protocol: dev/plans/averaged-marginals.md with amendments 1 and 2; settings: experiments/averaged/settings.jl")
    println(io, "Synthetic matrices only; no external data.")
    print_provenance(io, ["MatrixPermanents" => revision(MatrixPermanents), "PermanentalNetworks" => revision(PermanentalNetworks)])
    averaged_pilot(io)
end
