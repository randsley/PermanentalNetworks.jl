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
        edit_link="main",
    ),
    pages=[
        "Home" => "index.md",
        "Tutorials" => [
            "Getting started" => "tutorials/getting_started.md",
            "Regimes and uncertainty" => "tutorials/regimes.md",
            "Exchange pools" => "tutorials/exchange.md",
            "Multilayer coupling" => "tutorials/multilayer.md",
            "Feedback in a food web" => "tutorials/feedback.md",
            "Exchange cycles in a Bose gas" => "tutorials/bosegas.md",
        ],
        "Experiments" => [
            "Unmatched pairs" => "experiments/exchange.md",
            "Contagion" => "experiments/contagion.md",
            "Contagion: what log Zλ captures" => "experiments/mechanism.md",
            "Assignment probabilities" => "experiments/assignment.md",
            "A safer default for marginals?" => "experiments/averaged.md",
        ],
        "Theory" => "theory.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/randsley/PermanentalNetworks.jl",
    devbranch="main",
)
