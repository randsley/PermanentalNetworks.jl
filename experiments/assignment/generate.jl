# The main run: every matrix, snapshot and block, about an hour. Committed code only. A finished part is kept, so
# an interrupted run goes on with
#
#     julia --project=experiments -t auto experiments/assignment/generate.jl [<date>-main]

using Dates, PermanentalNetworks
include("include.jl")

# `shrink` divides every number of matrices, for a trial.
function generate(stem; split = nothing, shrink = 1)
    m(x) = max(2, x ÷ shrink)
    use(s) = something(split, s)
    header = ["Assignment study; protocol dev/plans/assignment-marginals.md; synthetic matrices, no external data",
              "Written $(Dates.now()) by $(revision(PermanentalNetworks)); MatrixPermanents $(revision(MatrixPermanents))"]
    function part(make, name)
        file = "$stem-$name.csv"
        isfile(file) && return println(basename(file), " is there already")
        t = @elapsed rows = make()
        write_rows(file * ".tmp", rows, header)
        mv(file * ".tmp", file)
        println(basename(file), ": ", length(rows), " rows, ", round(t; digits = 1), " s")
        flush(stdout)
    end
    part(() -> study_rows(use(:tuning), TUNING_FAMILIES, TUNING_SIZES, m(N_TUNING)), "tuning")
    part(() -> study_rows(use(:test), FAMILIES, TEST_SIZES, m(N_TEST)), "test")
    part(() -> [block_row(K, n, k; split = use(:blocks)) for K in (2, 3) for n in BLOCK_SIZES for k in 1:m(N_BLOCKS)], "blocks")
    for (N, count_) in ((12, N_BOSE_SMALL), ((N, N_BOSE) for N in BOSE_SIZES)...), t in BOSE_T
        part("bose-$N-$t") do
            trap = Trap(N, t)
            rows = Vector{Any}(undef, m(count_))
            Threads.@threads :greedy for k in eachindex(rows)
                rows[k] = bose_row(trap, t, k; split = split === nothing ? :bose : :bosepilot)
            end
            identity.(rows)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    occursin("DIRTY", revision(PermanentalNetworks)) && error("the main run needs committed code")
    name = isempty(ARGS) ? string(Dates.today(), "-main") : ARGS[1]
    stem = joinpath(@__DIR__, "results", name)
    isfile("$stem.txt") || open("$stem.txt", "w") do io
        println(io, "Assignment study, main run, ", Dates.now())
        println(io, "Protocol: dev/plans/assignment-marginals.md; settings: experiments/assignment/settings.jl")
        print_provenance(io, ["MatrixPermanents" => revision(MatrixPermanents), "PermanentalNetworks" => revision(PermanentalNetworks)])
    end
    generate(stem)
    println("finished ", stem)
end
