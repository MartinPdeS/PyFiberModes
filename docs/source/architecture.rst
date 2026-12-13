Architecture
============

PyFiberModes separates physical state, orchestration, and numerical backends
while retaining ``Fiber`` as the convenient public façade.

Physical models
---------------

``Fiber`` owns wavelength and ordered layers. ``LayerSpec`` and
``SolverSettings`` provide immutable validated inputs for applications that
need stricter construction boundaries. Cartesian and cylindrical coordinates
have one canonical implementation in ``PyFiberModes.coordinates``.

Services
--------

The C++ engine holds a geometry snapshot and caches modal roots, derivatives,
cutoffs and radial fields. Changing a boundary, index, wavelength or solver
setting invalidates the active engine. In-flight calculations keep their
original snapshot. Use ``fiber.analysis`` for diagnostics and cache management
and ``fiber.fields`` to construct sampled grids.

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
