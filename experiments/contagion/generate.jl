# The main run.
#
#     julia --project=experiments -t auto experiments/contagion/generate.jl [<date>-main]
#
# Refuses to start from uncommitted code. It saves after every matched set; naming an
# interrupted run goes on with it, and with other revisions only if they reproduce saved
# sets exactly. It prints no comparison of models.

using Dates, MatrixPermanents
include("settings.jl")
include("networks.jl")
include("sis.jl")
include("analysis.jl")
include("data.jl")
include("run.jl")
include("../../benchmark/provenance.jl")

function main(args)
    revs = [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents)]
    any(r -> occursin("DIRTY", r.second), revs) && error("the main run must start from committed code")
    main_run(joinpath(@__DIR__, "results", isempty(args) ? string(Dates.today(), "-main") : only(args)), revs)
end

main(ARGS)
