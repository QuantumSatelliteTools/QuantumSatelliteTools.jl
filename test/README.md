# Test suite

The tests cover the package's numerical calculations, geometry, station and
constellation generation, channel models, and network simulation.

## Running the tests

With Julia 1.12 or later, run from the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

`Pkg.test` installs the test-only dependencies (PythonCall, PythonPlot, Suppressor
and the Sockets standard library) declared in `Project.toml`. The runner loads
shared TLE fixtures in `fixtures/tles.jl` before including the domain-grouped files
under `physics/`, `inputs/`, `network/`, and `ext/`.

## Scope and dependencies

- Numerical helpers and coordinate conversions, including input validation.
- Earth obstruction, satellite separation, and solar illumination.
- Ground-station generation and lazy geographic-data loading.
- Synthetic constellations, optical losses, network models, and simulation.

Satellite tests use local TLE fixtures and make no catalog requests; the default
downloader is checked against a server on the local machine. Geographic
tests use GeoDatasets land-sea masks, which may require a download on first use.
Fresh-process loading and module-structure checks are outside the suite's scope.
The plotting extension has a smoke test only: it draws both maps off screen and
checks the figures, not the images. On first run, CondaPkg downloads Matplotlib and
Cartopy for it.

## Model coverage

Channel tests cover both ground/satellite endpoint orders and endpoint heights.
Loss tests cover atmospheric-layer boundaries and numerical extremes. Frozen-orbit
unit tests use a local degree-three gravity model, with no gravity-data downloads.
The atmospheric model remains a plane-layer approximation; horizontal and
satellite-pair atmospheric crossings are outside its supported geometry.

Simulation tests cover explicit epochs, sample boundaries, callable predicates and
metrics, optional progress, and repeat runs. Network tests check node types, weights,
shared state, and identity/hash stability under mutation.

Station tests check retained ordering/heights, exact duplicates, count/limit edge
cases, partial results, RNG independence, and grid callback validation.

## Coverage

Run from the repository root to collect Julia line coverage:

```sh
julia --project=. -e 'using Pkg; Pkg.test(; coverage=true)'
```

Julia writes `.cov` files beside instrumented files in the working directory.
Coverage reflects executed statements and excludes the deferred functionality; it
does not validate the underlying physical models.
