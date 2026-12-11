# QuantumSatelliteTools

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://quantumsatellitetools.github.io/QuantumSatelliteTools.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://quantumsatellitetools.github.io/QuantumSatelliteTools.jl/dev/)
[![Build Status](https://github.com/QuantumSatelliteTools/QuantumSatelliteTools.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/QuantumSatelliteTools/QuantumSatelliteTools.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/QuantumSatelliteTools/QuantumSatelliteTools.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/QuantumSatelliteTools/QuantumSatelliteTools.jl)

**QuantumSatelliteTools.jl** provides geometry, optical channel models, and network
simulation tools for studying satellite quantum communication links. It builds on
[SatelliteToolbox.jl](https://github.com/JuliaSpace/SatelliteToolbox.jl) for orbital
propagation and coordinate transformations.

## Features

- Coordinate conversions, Earth obstruction checks, and solar illumination.
- Ground-station generation and synthetic satellite constellations.
- Free-space optical loss estimates and time-stepped network evaluation.

See the [documentation](https://quantumsatellitetools.github.io/QuantumSatelliteTools.jl/dev/)
for usage guides and API details.

## Installation

Julia 1.12 or later is required. Install the package from its repository:

```julia
using Pkg
Pkg.add(url="https://github.com/QuantumSatelliteTools/QuantumSatelliteTools.jl")
```

## Quick start

See [scripts/demo.jl](scripts/demo.jl) for a comparison of two synthetic
constellations using coverage and link-transmission metrics.

Optional map plotting uses PyPlot; see the [plotting setup](docs/src/index.md#optional-plotting).

## AI Usage

All code is written by hand, or written with the help of OpenAI GPT-6.1 Sol and GPT-6.2 Sol or Anthropic Claude 5.2 Fable and reviewed carefully by hand.
