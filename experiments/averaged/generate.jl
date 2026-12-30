# The main run, committed code only. A finished cell is kept, so an interrupted run goes on with
#
#     julia --project=experiments -t auto experiments/averaged/generate.jl [<date>-main]

using Dates, PermanentalNetworks
include("include.jl")

function generate_averaged(stem; split = :main, m = N_MAIN)
    header = ["Averaged marginals; protocol dev/plans/averaged-marginals.md with amendments 1 and 2; synthetic matrices, no external data",
              "Written $(Dates.now()) by $(revision(PermanentalNetworks)); MatrixPermanents $(revision(MatrixPermanents))"]
    for (f, n) in CELLS
        file = "$stem-$f-$n.csv"
        isfile(file) && (println(basename(file), " is there already"); continue)
        t = @elapsed rows = averaged_rows(split, ((f, n),), m)
        write_rows(file * ".tmp", rows, header)
        mv(file * ".tmp", file)
        println(basename(file), ": ", length(rows), " rows, ", round(t; digits = 1), " s")
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    occursin("DIRTY", revision(PermanentalNetworks)) && error("the main run needs committed code")
    name = isempty(ARGS) ? string(Dates.today(), "-main") : ARGS[1]
    stem = joinpath(@__DIR__, "results", name)
    isfile("$stem.txt") || open("$stem.txt", "w") do io
        println(io, "Averaged marginals, main run, ", Dates.now())
        println(io, "Protocol: dev/plans/averaged-marginals.md with amendments 1 and 2; settings: experiments/averaged/settings.jl")
        print_provenance(io, ["MatrixPermanents" => revision(MatrixPermanents), "PermanentalNetworks" => revision(PermanentalNetworks)])
    end
    generate_averaged(stem)
    println("finished ", stem)
end
