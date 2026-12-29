# julia --project=experiments -t auto experiments/contagion/analyse.jl experiments/contagion/results/<date>-main

include("settings.jl")
include("networks.jl")
include("sis.jl")
include("analysis.jl")
include("data.jl")
include("report.jl")

report(only(ARGS))
