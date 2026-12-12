using Documenter: Documenter, DocMeta, deploydocs, makedocs

using QuantumSatelliteTools

DocMeta.setdocmeta!(
    QuantumSatelliteTools, :DocTestSetup, :(using QuantumSatelliteTools); recursive=true
)

makedocs(;
    modules=[QuantumSatelliteTools],
    checkdocs=:exports,
    authors="Albert Williams <albertbpwilliams@gmail.com> and contributors",
    sitename="QuantumSatelliteTools.jl",
    format=Documenter.HTML(;
        canonical="https://quantumsatellitetools.github.io/QuantumSatelliteTools.jl/stable/",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Physics" => [
            "Geometry" => "Physics/AstronomyGeometry.md",
            "Channels" => "Physics/FreespaceChannels.md",
            "Losses" => "Physics/LossCalculation.md",
        ],
        "Inputs" => [
            "Ground stations" => "Inputs/GroundStations.md",
            "Satellites" => "Inputs/Satellites.md",
            "Satellite catalog" => "Inputs/SatelliteCatalog.md",
        ],
        "Network" => [
            "Nodes and links" => "Network/Network.md",
            "Simulation" => "Network/Simulator.md",
        ],
    ],
)

deploydocs(;
    repo="github.com/QuantumSatelliteTools/QuantumSatelliteTools.jl", devbranch="main"
)
