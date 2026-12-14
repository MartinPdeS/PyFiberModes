Architecture
============

PyFiberModes separates physical state, orchestration, and numerical backends
while retaining ``Fiber`` as the convenient public façade.

Physical models
---------------

``Fiber`` owns wavelength and ordered layers. ``LayerSpec`` and
``SolverSettings`` provide immutable validated inputs for applications that
need stricter construction boundaries. The compiled ``PyFiberModes.coordinates``
module owns Cartesian and cylindrical grids. Field reconstruction and
square grid generation share the same C++ sampling formula.

Services
--------

The C++ engine holds a geometry snapshot and caches modal roots, derivatives,
cutoffs and radial fields. Changing a boundary, index, wavelength or solver
setting invalidates the active engine. In-flight calculations keep their
original snapshot. Use ``fiber.analysis`` for diagnostics and cache management
and ``fiber.fields`` to construct sampled grids.

Native libraries
----------------

Each folder under ``cpp/`` builds a static library. Its headers declare
the C++ API, its implementation files contain the numerical algorithms,
and its ``interface.cpp`` exposes the Python bindings. The local
``CMakeLists.txt`` declares the sources and library dependencies.

* ``bessel_subroutine`` wraps AMOS. ``solver`` uses it for two-layer and
  multilayer equations, root finding and cutoffs.
* ``coordinates`` supplies grid sampling to ``fields``. The ``radial``
  library solves the finite-volume eigenproblem for sampled profiles.
* ``spectrum`` computes wavelength sweeps and derivatives. ``tracking``
  uses field overlaps to follow modes across a sweep.
* ``engine`` caches solutions for one fiber snapshot. ``geometry`` owns
  the editable layers, and ``optimization`` evaluates candidate designs.
* ``propagation`` evolves coupled amplitudes. ``resonance`` computes open
  modes and bend loss.

The ``coordinates``, ``_radial`` and ``_bessel`` extensions each expose
one library. ``cpp/interface.cpp`` registers the remaining bindings in
``_solver`` so they share the same mode, fiber and field types.
Configure CMake with ``-DPFM_NATIVE_TESTS=ON`` to build the C++ tests
against the same libraries as the extensions.

Solver contracts
----------------

Runtime-checkable protocols describe effective-index, cutoff, and radial-field
backends. Third-party implementations can satisfy these interfaces without
inheriting package internals. Package exceptions distinguish invalid physical
input from solver and convergence failures.

The public Python API validates physical quantities and converts them to SI.
The native solver selects equations from the layer geometry and mode family.
Batched solves release the GIL during numerical work, including continuation,
overlap assignment and alignment of nearly degenerate modes. Python handles
custom material callbacks and attaches units to results.

Performance
-----------

Radial index profiles use vectorized boundary lookup. Field components share a
single batched radial request, interpolation maps, and azimuthal factors.
Install the ``benchmarking`` extra and run ``pytest benchmarks
--benchmark-only`` to compare performance between revisions.
