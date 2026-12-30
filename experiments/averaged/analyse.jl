#     julia --project=experiments experiments/averaged/analyse.jl experiments/averaged/results/<date>-main

include("include.jl")
length(ARGS) == 1 || error("give the run: experiments/averaged/results/<date>-main")
let rows = reduce(vcat, [read_rows("$(ARGS[1])-$f-$n.csv") for (f, n) in CELLS])
    all(c -> length(cell(rows, c)) == N_MAIN, CELLS) || error("a cell does not have $N_MAIN matrices")
    open(io -> averaged_report(rows; io), "$(ARGS[1])-report.txt", "w")
end
print(read("$(ARGS[1])-report.txt", String))
