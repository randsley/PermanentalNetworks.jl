# The main run. Refuses to start from uncommitted code. It saves after every matched set;
# naming an interrupted run goes on with it. It prints no comparison of models.
#
#     julia --project=experiments -t auto experiments/mechanism/generate.jl [<date>-main]

include("include.jl")
let revs = [string(m) => revision(m) for m in (PermanentalNetworks, MatrixPermanents)]
    any(r -> occursin("DIRTY", r.second), revs) && error("the main run must start from committed code")
    mech_run(joinpath(@__DIR__, "results", isempty(ARGS) ? string(Dates.today(), "-main") : only(ARGS)), revs)
end
