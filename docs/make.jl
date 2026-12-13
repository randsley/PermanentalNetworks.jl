using PermanentalNetworks
using Documenter

DocMeta.setdocmeta!(PermanentalNetworks, :DocTestSetup, :(using PermanentalNetworks); recursive=true)

makedocs(;
    modules=[PermanentalNetworks],
    authors="Nigel Randsley",
    sitename="PermanentalNetworks.jl",
    repo=Remotes.GitHub("randsley", "PermanentalNetworks.jl"),
    format=Documenter.HTML(;
        canonical="https://randsley.github.io/PermanentalNetworks.jl",
        edit_link="master",
    ),
    pages=[
        "Home" => "index.md",
        "Theory" => "theory.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/randsley/PermanentalNetworks.jl",
    devbranch="master",
)
