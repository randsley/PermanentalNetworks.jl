#     julia --project=experiments -t auto experiments/assignment/analyse.jl experiments/assignment/results/<date>-main

include("include.jl")
length(ARGS) == 1 || error("give the run: experiments/assignment/results/<date>-main")
open(io -> report(ARGS[1]; io), "$(ARGS[1])-report.txt", "w")
print(read("$(ARGS[1])-report.txt", String))
