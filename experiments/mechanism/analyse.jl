# julia --project=experiments -t auto experiments/mechanism/analyse.jl experiments/mechanism/results/<date>-main

include("include.jl")
mech_report(only(ARGS))
