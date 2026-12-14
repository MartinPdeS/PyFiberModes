# Changelog

All notable changes to PyFiberModes are documented in this file. The format is
based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and releases
use [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.2.0] - 2026-12-14

- Add a simulated LP21 field to the documentation homepage and a searchable
  gallery with topic and difficulty filters. Include a phase-sensitive
  coupler example and expand the API and troubleshooting guides.
- Accelerate constant Hermitian coupled-mode propagation on long grids by
  sharing one eigendecomposition across positions and independent launches.
- Add `CoupledModeSystem.propagate_many` and `transfer_matrix`, plus batch
  support in `propagate_sections` and per-launch power drift.
- Convert scaled dimensionless launch amplitudes such as percentages and
  reject incompatible physical units.

## [1.1.5] - 2026-12-14

- The README and documentation now share the same light and dark SVG logos.

## [1.1.4] - 2026-12-14

- Introduced a new PyFiberModes logo, dark theme variant and favicon.
- Added worked examples for Gaussian launch alignment and core radius
  tolerances, with illustrated navigation across 35 gallery examples.
- Revised 16 tutorials and corrected the SMF28 group index and dispersion
  examples to compute and verify the quantities shown.

## [1.1.3] - 2026-12-13

- Build and verify Conda packages with the same Python minor version so
  their compiled extensions match the target interpreter.

## [1.1.2] - 2026-12-13

- Enabled compiled wheel builds for Linux, macOS and Windows and fixed
  documentation builds to import the installed wheel.

## [1.1.1] - 2026-12-13

- Moved Cartesian and cylindrical coordinates into C++ while preserving
  imports from `PyFiberModes.coordinates`.
- Consolidated field plotting in `Field.plot()` and delegated quantity
  validation to TypedUnit.
- Split the native stack into 12 libraries with per-concept CMake targets
  and pybind11 bindings.

## [1.1.0] - 2026-12-13

- Breaking change. Public constructors, functions and methods take named
  arguments only. Pass metric names to `Experiment.compute(metrics=...)`.
- Require explicit factory layer names and radii, graded-index exponents,
  loader wavelengths and cladding indices for contrast-based construction.
  Studio requires a wavelength and fiber selection, with coupling and
  propagation length for Propagation or a target index for Optimize.
- Require explicit length quantities in solver and loader calls, radial
  profiles, sampling limits, Studio models and propagation step sizes.
  Studio JSON files retain their existing units and load through `Session.from_dict`.
- Made SciPy optional for core workflows. Use `PyFiberModes[scipy]` for
  extended optimization or integration options.
- Moved modal caches, three-layer cutoffs, dispersion, silica dispersion,
  mode tracking, field projections, radiation and bend estimates into C++.
- Removed the private Python fiber and solver implementations and moved
  the remaining fundamentals functions onto `Fiber`.
- Moved global overlap assignment into C++ and added benchmarks for
  tracked wavelength sweeps and the radial eigensolver.
- Added executable guides for field patterns, cutoff, dispersion and radius fitting.

## [1.0.6] - 2026-12-11

## [1.0.5] - 2026-12-10

## [1.0.4] - 2026-12-08

## [1.0.3] - 2026-11-24

- Reuse effective-index solutions across radial field samples and refresh cached fields after layer geometry or refractive-index changes.
- Validate coupled-mode propagation grids, amplitudes and coupling matrices, and detect incompatible field sampling in overlaps and coupling integrals.
- Add worked examples for mode-area convergence and phase-matched power transfer.

## [1.0.2] - 2026-10-27

## [1.0.1] - 2026-10-27

## [1.0.0] - 2026-10-23

- Require TypedUnit/Pint quantities for physical inputs and return unit-bearing fiber, field, sweep, material, design and propagation results. Numerical solvers continue to operate in SI internally.

## [0.17.7] - 2026-10-23

## [0.17.6] - 2026-10-22

## [0.17.5] - 2026-10-22

## [0.17.4] - 2026-10-20

## [0.17.3] - 2026-10-16

## [0.17.2] - 2026-10-13

### Fixed

- Updated the documentation navigation regression test for the new Resources
  grouping.

## [0.17.1] - 2026-10-13

### Changed

- Reorganized the documentation navigation into Start, Guide, Examples, API,
  and Resources sections.

## [0.17.0] - 2026-10-13

## [0.16.0] - 2026-09-23

### Fixed

- Handle expected higher-order mode cutoff in derivative gallery examples by
  plotting unavailable values as gaps instead of failing the documentation
  build.

## [0.15.0] - 2026-09-23

### Added

- Published the definitive 1.0 public API table with units, mutation rules,
  failure semantics, compatibility names, and CI-enforced signatures/defaults.
- Added ``UnsupportedGeometryError`` to distinguish valid but unsupported
  calculations from invalid input and numerical non-convergence.

### Changed

- ``Mode`` accepts both strings and ``Family`` members, requires positive
  radial order, and raises ``ValidationError`` instead of runtime assertions.
- Standardized expected missing roots, unsupported geometry, invalid input,
  derivative failures, and structured solver diagnostics across analysis APIs.
- Completed two-layer and multilayer solver assumptions, characteristic
  equation residual documentation, units, and primary-reference attribution.

## [0.14.3] - 2026-09-23

### Fixed

- Build the noarch Conda package once instead of merging nine identically
  named matrix artifacts, preventing corrupted archives during Anaconda
  upload.

## [0.14.2] - 2026-09-23

### Changed

- Rebuilt the documentation around a connected user guide covering units and
  conventions, fiber and material definitions, mode selection, field
  convergence, parameter sweeps, inverse design, coupled-mode propagation,
  validation, and reproducibility.
- Expanded the getting-started and theory pages with installation variants,
  numerical checks, normalized propagation quantities, and guidance near
  cutoff.

## [0.14.1] - 2026-09-23

## [0.14.0] - 2026-09-23

### Added

- Expanded the specialty-fiber, field, analysis, validation, and performance
  galleries so every documentation series contains multiple examples.
- Defined a stable root-level public API, compatibility and deprecation policy,
  API snapshot regression test, and migration guide.

### Changed

- Replaced the opaque `ssif`, `tlsif`, `mlsif`, and `NeffSolver` names with
  descriptive two-layer, three-layer, multilayer, and effective-index solver
  namespaces and class names.

## [0.13.2] - 2026-09-23

### Changed

- Raised the minimum supported Python version to 3.11 and aligned CI,
  contributor guidance, Ruff, and Conda metadata with that policy.
- Moved Matplotlib rendering into the optional `PyFiberModes.plotting` module
  and added the `plotting` installation extra, keeping it out of core runtime
  dependencies while preserving the `Field.plot` convenience method.
- Replaced generic package descriptions and keywords with fiber-mode,
  photonics, waveguide, dispersion, and coupled-mode metadata.

## [0.13.1] - 2026-09-22

### Added

- Added validated immutable layer and solver settings, structural solver
  protocols, domain-specific exceptions, and structured solver diagnostics.
- Added deterministic physical-reference, convergence, caching, architecture,
  and opt-in `pytest-benchmark` performance suites.

### Changed

- Unified cylindrical coordinates under one canonical model, split modal and
  field orchestration into focused services, and added geometry-aware caching.
- Vectorized radial index lookup and routed field construction through a
  single batched radial-field interface.
- Standardized the group-velocity API on `get_group_velocity` and removed
  unreferenced experimental modules, unfinished solver branches, misspelled
  methods, lowercase directory aliases, and obsolete compatibility wrappers.

## [0.13.0] - 2026-09-22

### Changed

- Replaced MPSPlots styling and colormaps with native Matplotlib equivalents,
  removing MPSPlots from all runtime and documentation dependencies.
- Field maps now share one radial solver pass across all electric and magnetic
  components and cache interpolated, azimuthal, and batched component arrays.
- Added NumPyDoc documentation across modules, public APIs, data models, and
  numerical solver helpers, with structural coverage enforced by tests.
- Reorganized the documentation into learning, theory, workflow, performance,
  troubleshooting, gallery, and task-oriented API sections; added four new
  example series and a unified logo and favicon identity.

## [0.12.0] - 2026-09-22

### Changed

- Consolidated filesystem locations in the root `directories` module and removed
  the duplicate internal `tools` package.
- Moved solver-test helpers out of the distributed package and into the test suite.

## [0.11.0] - 2026-09-22

### Added

- Automatic guided-mode discovery and structured parameter sweeps.
- Constrained inverse design for layer radii, refractive indices, and custom parameters.
- Mode-overlap, coupling-matrix, and coupled-mode propagation utilities.
- Vectorized field mapping, Poynting vectors, guided power, and confinement factors.
- Citation metadata for Citation File Format and Zenodo.
- Release-metadata consistency checks and expanded behavioral unit tests.

### Changed

- Field maps reuse cached radial solutions rather than solving independently at every pixel.
- Effective-area integration now includes the physical grid-cell area consistently.

### Fixed

- Field intensity and normalization now use the current `Fiber.get_effective_index` API.
- Radial-field caches are cleared when the fiber wavelength changes.

## [0.10.0] - 2026-02-13

### Changed

- Established the current tagged baseline for subsequent documented releases.

[Unreleased]: https://github.com/MartinPdeS/PyFiberModes/compare/v1.2.0...HEAD
[1.2.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.2.0
[1.1.5]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.1.5
[1.1.4]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.1.4
[1.1.3]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.1.3
[1.1.2]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.1.2
[1.1.1]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.1.1
[1.1.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.1.0
[1.0.6]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.6
[1.0.5]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.5
[1.0.4]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.4
[1.0.3]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.3
[1.0.2]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.2
[1.0.1]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.1
[1.0.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v1.0.0
[0.17.7]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.7
[0.17.6]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.6
[0.17.5]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.5
[0.17.4]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.4
[0.17.3]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.3
[0.17.2]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.2
[0.17.1]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.1
[0.17.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.17.0
[0.16.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.16.0
[0.15.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.15.0
[0.14.3]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.14.3
[0.14.2]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.14.2
[0.14.1]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.14.1
[0.14.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.14.0
[0.13.2]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.13.2
[0.13.1]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.13.1
[0.13.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.13.0
[0.12.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.12.0
[0.11.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.11.0
[0.10.0]: https://github.com/MartinPdeS/PyFiberModes/releases/tag/v0.10.0
