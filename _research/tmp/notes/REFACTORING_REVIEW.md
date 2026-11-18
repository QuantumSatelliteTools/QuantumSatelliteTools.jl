# Second refactoring review

Future work; task numbers preserved. Review begun 2026-11-01; condensed 2026-11-18.
Keep changes independently reviewable and record compatibility changes and checks.

1. **Remove Starlink updating; fix persistence and orbital units.**
   Remove `update_starlink_TLEs`, its export/path, and affected callers/docs;
   retain generic local loading and synthetic generation. Return `TLE[]` from
   retained TLE APIs, serialize through upstream conversion, and replace files
   only after successful temporary writes. Pass frozen-orbit inclination in
   radians and convert returned perigee to TLE degrees. Restore round-trip,
   failed-write, and unit-contract tests after suitable boundaries exist.

2. **Separate geometry, channels, and loss models.**
   Use an internal geometry result carrying epoch, frame, distance, elevation,
   and atmospheric-path information; combine it with optical parameters through
   existing convenience constructors. Correct radius-versus-height use in
   `min_altitude_m`. Support either ground/satellite endpoint order while
   preserving transmitter/receiver roles. Keep obstruction purely geometric;
   separate atmosphere and illumination models. Verify symmetric geometry,
   direction-dependent optics, and consistent units.

3. **Unify validation and stabilize loss calculations.**
   Validate once at public boundaries: positive divisor apertures/wavelengths,
   finite epochs, nonnegative lengths/counts, and positive finite steps/grid
   spacing, including callback results. Use `ArgumentError` for invalid values
   and dispatch errors for unsupported forms. Preserve finite periodic angles
   in coordinate conversions; document other consumers' range requirements.
   Define above-atmosphere behavior and negative-attenuation policy. Compute
   pointing loss directly in dB; use `expm1`/`log1p` and direct transmission to
   avoid cancellation. Test boundaries/extremes; distinguish physical-model
   changes from algebraic fixes.

4. **Prepare satellite states once per simulation step.**
   Separate sampling, propagation/frame/lighting snapshots, pair selection,
   channels, and metrics. Resolve simulation's J2000 default versus generated
   2025 TLE epochs. Accept callable objects; infer homogeneous metric storage
   while defining any heterogeneous-result support. Make progress optional.
   Preserve sampling/results at explicit epochs; verify propagation counts and
   benchmark before specializing pair selection. Keep execution single-threaded.

5. **Clarify network state, identity, and mutation.**
   Consider `Node{T}`, validate role/payload agreement, and define identity
   independently of mutable tags/payloads. Choose explicit, package-wide, or
   network-owned IDs with collision/merge rules. Use public epoch accessors;
   generalize beyond SGP4 only with explicit frame semantics. Prefer named
   geometry/build operations and `!` for mutation where practical, retaining
   necessary wrappers. Test role errors, independent identities, and mutation;
   review type-path and signature compatibility.

6. **Separate offline snapshots from bulk acquisition.**
   Give selection, transport, parsing, and persistence explicit path/IO/callable
   boundaries. Keep core loading offline; start acquisition in a separate
   script, adding a library downloader only if justified. Decide whether existing
   per-satellite fetch APIs are removed, deprecated, or relocated. Avoid broad
   catches that mislabel all errors or swallow interruption.
   Prefer CelesTrak bulk groups (`GROUP=starlink&FORMAT=CSV`) and local filtering;
   cache outside package sources and respect update limits (GP: two hours;
   recheck policy). Add tested CSV/JSON GP/OMM-to-SGP4 adapters preserving modern
   identifiers; legacy TLE text cannot represent newly cataloged six-digit IDs.
   Save source/query, retrieval time, element epochs, and format. Define
   completeness, duplicate, refresh, and replacement rules; preserve prior
   snapshots after failed acquisition/validation. Match epochs to experiments.
   Space-Track `gp`/`gp_history` is an optional authenticated source; keep its
   credentials/dependencies in acquisition tooling. Distinguish synthetic studies
   from observed constellations. Restore deferred filtering, failure, persistence,
   metadata, identifier, and conversion tests using real modules and fake
   transports, without source rewriting. Separate live-service checks.

7. **Normalize station generation and RNG handling.**
   Standardize output representation and normalize existing coordinates once.
   Accept an explicit RNG with optional seed convenience; remove shared reseeding.
   Skip disabled distance checks and repeated list conversion/validation; measure
   before adding a spatial index. Rename `timeout` to row/attempt limits with
   compatibility handling. Define zero/even counts, partial results, duplicates,
   and existing/new ordering. Test reproducible independent RNG streams and
   station retention. CSV-row and equispaced `GS[]` typing is already completed.

8. **Make plotting composable.**
   Separate data preparation from Python calls; accept axes, return handles, and
   leave display to callers. Handle empty, singleton, equal, and invalid weights;
   distinguish missing backends from unsupported calls. Use `rad2deg` and retain
   the optional extension. Confirm representative output manually; plotting
   remains outside automated testing.

9. **Separate dependencies and verify supported environments.**
   Move DataStructures/Graphs/SimpleWeightedGraphs to experiments, Statistics to
   tests/demo, Suppressor to tests, and JuliaFormatter to development. Remove
   unused ProgressBars/StatsBase. Give acquisition its own dependencies.
   Keep Julia 1.12 as the tested minimum; verify fresh resolution/tests in CI
   without Python. Configure PyCall's interpreter deliberately; resolve the
   unused/unconnected CondaPkg setup. Regenerate manifests through Pkg after
   dependency changes; the existing package entry reflects old hard plotting
   dependencies. Validate every declared support target.

10. **Simplify drivers and complete documentation.**
    Decide whether routing/importance algorithms belong in the supported API;
    move supported code into tested domain files and research code into its own
    environment. Move constellation presets out of the generic simulator; split
    catalog/generation files within their namespace where useful. Use public
    APIs, guarded `main`, explicit epochs, compatible duration types, and shared
    generation code. Link all intended API pages in Documenter and provide
    executable examples for acquisition/offline loading, provenance, epoch
    selection, modern formats, and synthetic versus observed studies. Link live
    provider policies. Adopt [DrWatson](DRWATSON_SETUP.md) for research workflows.
    Verify short examples and documentation navigation.

11. **Finish style and interface consistency.**
    Use descriptive snake_case, unit suffixes, useful mathematical Unicode, and
    generic numeric/container/callable interfaces. Consider a tuple-compatible
    `LinearAlgebra.norm` adapter with compatibility and overflow behavior checked.
    Keep deliberate Float64 storage; add precision abstractions only for a need.
    Split files by responsibility, adding modules only for useful namespaces.
    Preserve agreed APIs or document migration. Keep readable behavioral tests,
    not implementation-type/layout assertions; apply BlueStyle after cleanup.

12. **Share ellipsoid setup.**
    Factor scaling/segment calculations used by `ellipsoid_line_intersection`
    and `_earth_obstructs_segment`; keep coordinate intersections and Boolean
    obstruction separate. Preserve endpoint policies and test tangency,
    coincident points, inside-Earth segments, and beyond-endpoint intersections.

## Evidence and baseline

Earlier probes: `dB_to_prob(1e-16) == 0.0`; default-optics pointing loss at
100 μrad jitter becomes `Inf`; a 1 km vertical path starting at 20 km gives
−0.02 dB atmospheric loss. Proposed fixes are not benchmarked or implemented.

Last recorded suite: Julia 1.12.0, one thread, 1,836 passed and one expected-broken
reversed-endpoint assertion. Catalog/frozen-orbit tests are deferred; plotting,
startup-isolation, module-structure, and threaded tests were removed by agreement.
Explicit geometry times, `Types`/`Constants` naming, and README revisions are done.
Prioritize correctness (1–3), then state/I/O boundaries (4–7); tasks 8–12 can be
reviewed independently. Preserve SatelliteToolbox frame/unit semantics; use
quantum-package designs as examples, not mandatory architecture.

## References

- [Julia style](https://docs.julialang.org/en/v1/manual/style-guide/)
- [SatelliteToolbox propagation](https://juliaspace.github.io/SatelliteToolboxPropagators.jl/stable/man/usage/)
- [QuantumOptics structure](https://github.com/qojulia/QuantumOptics.jl/blob/master/src/QuantumOptics.jl)
- [QuantumSavory structure](https://github.com/QuantumSavory/QuantumSavory.jl/blob/master/src/QuantumSavory.jl)
- [CelesTrak queries/formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
- [CelesTrak policy](https://celestrak.org/usage-policy.php)
- [Space-Track API](https://www.space-track.org/documentation)
