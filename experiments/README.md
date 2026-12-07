# Ground-station placement

This separate [DrWatson](https://juliadynamics.github.io/DrWatson.jl/stable/) environment uses the package checkout at `..`. Julia 1.12
is required. Keep both `Project.toml` and `Manifest.toml` under version control.

From the repository root:

```sh
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments experiments/scripts/ground_station_placement.jl
```

The default run uses 1,000 satellites, 100 population centers, 200/400/800 km grids,
and one day sampled every 300 seconds. It displays selection maps and can take
substantial time. The driver reports dependency-loading stages, setup timings,
node/pair/sample counts, per-sample visible links and evaluation timings, and
scenario completion. A long pause after a loading message can be Julia compilation.
PyCall's Python environment must provide Matplotlib and Cartopy;
Cartopy features and geographic masks may download data on first use.

For a small computation-only smoke run:

```sh
julia --project=experiments -e 'include("experiments/scripts/ground_station_placement.jl"); main(; duration_s=0, orbits=1, population_centers=2, grid_spacings_km=(20000,), plot=false)'
```

Including the driver defines functions without running the experiment. DrWatson
checks the project name and resolves included scripts independently of the working
directory. For calls from another directory, use absolute project/script paths.
The city catalog remains in the package's `data/worldcities.csv`.

`data/`, `plots/`, and `_research/` are ignored experiment output/scratch locations.
This minimal setup does not save results or implement result caching.

Run the constellation checks with:

```sh
julia --project=experiments experiments/test/runtests.jl
```
