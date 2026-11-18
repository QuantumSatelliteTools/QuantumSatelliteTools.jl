# Refactoring summary

- Simplified package assembly, made imports explicit, and grouped coordinate,
  channel, and network definitions under `Types`. Renamed `constants` to
  `Constants`, renamed `helpers` to `Helpers`, and moved domain utilities to
  their owning modules, with direct imports instead of `Helpers` aliases.
- Replaced upstream coordinate-function extensions with package-owned wrappers,
  including consistent shape and finite-value validation.
- Unified propagation and satellite-pair geometry. Propagators advance to the
  requested epoch; Earth obstruction tests the connecting segment, including
  tangency and coincident endpoints, rather than the infinite line.
- Required explicit `time` for ECI conversions, satellite distances, and
  geometry-based channels; removed missing-time fallbacks.
- Moved PyPlot/PyCall implementations into an optional extension and made
  geographic masks lazily loaded and cached. Set the Julia minimum to 1.12.
- Standardized names, formatting, comments, and docstrings; replaced untyped
  station collections with `GS[]` and selected-row collections with CSV row types.
- Expanded computational tests and removed redundant or conditional assertions.
  Removed plotting, startup-isolation, structural, and threaded tests; deferred
  fixture-dependent catalog tests until explicit I/O boundaries are available.
- Rewrote the package and test READMEs and documented conventions in `AGENTS.md`.

Validation: 1,836 assertions passed on Julia 1.12.0 with one Julia thread; one
expected-broken assertion remains for reversed ground/satellite link construction.
Further fixes, including Starlink-updater removal, remain in `REFACTORING_REVIEW.md`.
