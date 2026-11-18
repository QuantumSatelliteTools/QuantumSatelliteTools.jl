# DrWatson research workflow

Use DrWatson for parameter sweeps, result naming/caching, and Git-tagged outputs
in an experiment environment separate from the package's runtime dependencies.

## Setup

From the repository root, run in Julia:

```julia
using Pkg
Pkg.activate("experiments")
Pkg.develop(path=pwd())
Pkg.add(["DrWatson", "JLD2"])
```

- Put research drivers in `experiments/scripts/`; update their root-project
  activation to use the experiment environment.
- Use `datadir`, `savename`, `tagsave`, and `produce_or_load` where useful.
  JLD2 supplies a storage backend.
- Save parameters, seeds, evaluation/element epochs, and orbital-data provenance.
- Commit the experiment `Project.toml`/`Manifest.toml`; ignore generated results.
  Current root-only manifest ignore rules permit an experiment manifest.
- No template regeneration is needed. Setup and driver migration remain future
  work; no dependencies were installed for this note.

Run a migrated driver from the repository root:

```sh
julia --project=experiments experiments/scripts/simulate.jl
```

[Project setup](https://juliadynamics.github.io/DrWatson.jl/stable/project/) ·
[Saving and caching](https://juliadynamics.github.io/DrWatson.jl/stable/save/)
