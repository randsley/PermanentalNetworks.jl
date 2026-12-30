# Everything but the scripts.
using Dates, MatrixPermanents
include("settings.jl")
include("../contagion/networks.jl")
include("../contagion/sis.jl")
include("features.jl")
include("models.jl")
include("data.jl")
include("run.jl")
include("report.jl")
include("../../benchmark/provenance.jl")
