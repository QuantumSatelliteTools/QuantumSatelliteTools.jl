# Test suite

The tests cover the package's numerical calculations, geometry, station and
constellation generation, channel models, and network simulation.

## Running the tests

With Julia 1.12 or later and the project dependencies installed, run from the
repository root:

```sh
julia --project=. test/runtests.jl
```

The runner loads shared TLE fixtures in `fixtures/tles.jl` before including the
domain-grouped files under `physics/`, `inputs/`, and `network/`. Research-preset
tests live in `experiments/test/runtests.jl` and run separately with the experiment
environment (or the root environment for the constellation-only checks).

## Scope and dependencies

- Numerical helpers and coordinate conversions, including input validation.
- Earth obstruction, satellite separation, and solar illumination.
- Ground-station generation and lazy geographic-data loading.
- Synthetic constellations, optical losses, network models, and simulation.

Satellite tests use local TLE fixtures and make no catalog requests. Geographic
tests use GeoDatasets land-sea masks, which may require a download on first use.
Plotting, fresh-process loading, and module-structure checks are outside the
suite's scope.

## Model coverage

Channel tests cover both ground/satellite endpoint orders and endpoint heights.
Loss tests cover atmospheric-layer boundaries and numerical extremes. Frozen-orbit
unit tests use a local degree-three gravity model, with no gravity-data downloads.
The atmospheric model remains a plane-layer approximation; horizontal and
satellite-pair atmospheric crossings are outside its supported geometry.

Simulation tests cover explicit epochs, sample boundaries, callable predicates and
metrics, optional progress, and repeat runs. Network tests check role validation,
shared state, and identity/hash stability under mutation.

Station tests check retained ordering/types, exact duplicates, count/limit edge
cases, partial results, RNG independence, and grid callback validation.

## Coverage

Run from the repository root to collect Julia line coverage:

```sh
julia --code-coverage=@ --project=. test/runtests.jl
```

Julia writes `.cov` files beside instrumented files in the working directory.
Coverage reflects executed statements and excludes the deferred functionality
and plotting extension; it does not validate the underlying physical models.
