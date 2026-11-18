# Test suite

The tests cover the package's numerical calculations, geometry, station and
constellation generation, channel models, and network simulation.

## Running the tests

With Julia 1.12 or later and the project dependencies installed, run from the
repository root:

```sh
julia --project=. test/runtests.jl
```

The runner loads shared TLE fixtures in `test_tles.jl` before including the
individual test files.

## Scope and dependencies

- Numerical helpers and coordinate conversions, including input validation.
- Earth obstruction, satellite separation, and solar illumination.
- Ground-station generation and lazy geographic-data loading.
- Synthetic constellations, optical losses, network models, and simulation.

Satellite tests use local TLE fixtures and make no catalog requests. Geographic
tests use GeoDatasets land-sea masks, which may require a download on first use.
Plotting, fresh-process loading, and module-structure checks are outside the
suite's scope.

## Known issues and deferred coverage

One simulator assertion is marked `@test_broken`: constructing a ground-station/
satellite link in reversed endpoint order raises `MethodError`. Replace the
marker with `@test` when the source logic is fixed.

Catalog fetching, filtering, persistence, and frozen-orbit dependency-contract
tests are deferred until the relevant interfaces are refactored. The known TLE
serialization, Starlink updating, and frozen-orbit angle-conversion defects remain
tracked in the [refactoring review](../REFACTORING_REVIEW.md).

## Coverage

Run from the repository root to collect Julia line coverage:

```sh
julia --code-coverage=@ --project=. test/runtests.jl
```

Julia writes `.cov` files beside instrumented files in the working directory.
Coverage reflects executed statements and excludes the deferred functionality
and plotting extension; it does not validate the underlying physical models.
