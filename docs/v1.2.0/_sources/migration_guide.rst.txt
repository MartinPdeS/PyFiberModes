.. _migration_guide:

Migration guide
===============

This page records user-visible name and behavior changes. Changes to internal
solver modules are included when they are likely to affect advanced users,
even though those modules are outside the stable public API.

Unreleased
----------

No additional changes.

1.1.1
-----

Use ``Field.plot()`` on a field instance. The standalone
``PyFiberModes.plotting`` module has been removed. If you imported
internal unit helpers directly, use ``TypedUnit.validate_quantity``
for validation and ``quantity.to(unit).magnitude`` for conversion.

Coordinate imports are unchanged. When working from source, rebuild the
native extensions to load the compiled ``PyFiberModes.coordinates`` module.

1.1.0
-----

Keyword-only calls and explicit fiber inputs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Pass arguments by name to public constructors, functions and methods.
Positional calls raise ``TypeError``. For example, a two-layer calculation
with an unbounded cladding now reads

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import FiberFactory, LP01

   factory = FiberFactory(wavelength=1550 * ureg.nm)
   factory.add_layer(name="core", radius=4.1 * ureg.um, index=1.45 * ureg.dimensionless)
   factory.add_layer(name="cladding", radius=float("inf") * ureg.m, index=1.444 * ureg.dimensionless)
   index = factory[0].get_effective_index(mode=LP01)

Supply ``alpha`` for graded-index profiles and ``cladding_index`` for
``get_fiber_from_delta_and_V0``. Pass a sequence of names to
``experiment.compute(metrics=("effective_index", "dispersion"))``.
Studio requires a wavelength and either a catalog name or explicit layers.
The Optimize view requires a target index and Propagation requires coupling
and propagation length.
Saved files must include ``wavelength_nm``. For Propagation, supply
``coupling_per_m`` and ``propagation_length_mm``.

Native geometry and modal solvers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Import ``Fiber``, ``Mode`` and named modes such as ``LP01`` from
``PyFiberModes``. The private step-index and mode-instance modules have
been removed. Adjacent layers share a single native boundary. Changing
one layer's outer radius also updates its neighbor's inner radius.
Use a deep copy to edit a design independently. Solves take a snapshot
of the geometry before native numerical work begins.

Explicit physical units
~~~~~~~~~~~~~~~~~~~~~~~

Physical inputs now require Pint quantities from ``PyFiberModes.units.ureg``,
which is the shared ``TypedUnit.ureg`` registry also used by PyMieSim. Bare
wavelengths, radii, field angles and propagation constants raise ``TypeError``;
incompatible dimensions raise ``pint.DimensionalityError``. Indices require
explicit dimensionless quantities. Wavelength is now required by ``load_fiber``.

For example, replace ``wavelength=1550e-9`` with
``wavelength=1550 * ureg.nanometer`` and ``radius=4.1e-6`` with
``radius=4.1 * ureg.micrometer``. Use ``index=1.45 * ureg.dimensionless``.
An unbounded outer layer uses ``radius=float("inf") * ureg.meter``.

The same rules apply to the YAML loader's Python wavelength argument,
solver constructors, radial field methods, graded-index profiles and
optional sampling limits. Supply length quantities for propagation step
sizes, for example ``first_step=100 * ureg.um, max_step=1 * ureg.mm``.
The angular frequency argument to ``get_propagation_constant_from_omega``
uses radians per second. ``get_wavelength_from_V0`` returns a length.

In Python, construct a Studio model with
``Session(catalog="SMF28", wavelength=1550 * ureg.nm)`` and give
each finite layer radius a length unit. Use ``Session.from_dict(data=record)``
to read an exported JSON record. The file format and GUI retain nanometers
for wavelength, micrometers for layer radii, inverse meters for coupling
and millimeters for propagation length.

Physical outputs are Pint quantities, including dimensionless modal indices.
Use ``result.to("desired_unit").magnitude`` when a plain number or NumPy array
is needed. Sweep arrays and records retain units. Optimizer objectives return
plain scalar costs; explicitly convert dimensionful observables in the objective.

Default modal output units are meters for cutoff wavelength, inverse meters
for propagation constants, meters per second for velocities, seconds squared
per meter for GVD, ps/(nm km) for dispersion, and ps/(nm² km) for the historical
S-parameter. Fields use V/m and A/m, coordinates use meters, effective areas
use square meters, and integrated powers use watts. Analytical fields retain
an arbitrary overall amplitude; absolute power requires choosing normalization.

Coupled-mode inputs ``betas`` and ``coupling`` require inverse-length units.
A position-dependent coupling callback receives a length quantity and returns
an inverse-length matrix. Normalized field overlaps are dimensionless;
``coupling_matrix`` inherits the units of its perturbation weighting.

The numerical solvers and YAML geometry use SI internally. Import
``Field``, ``CartesianCoordinates`` and ``CylindricalCoordinates`` from
``PyFiberModes``. The private Python field and coordinate modules have been
removed. The native solver now handles field matching and reconstruction.
Use ``fiber.get_radial_fields(mode=mode, radius=radius)`` for layer samples.
The public ``Fiber`` constructor now takes only wavelength; add geometry with
``add_layer`` rather than supplying the former dataclass storage lists.

Mode validation and failure semantics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``Mode`` now accepts either strings or ``Family`` members and normalizes the
stored family to its string value. Radial order ``m`` must be at least one;
invalid families and orders raise ``ValidationError`` instead of relying on
Python assertions.

Unsupported cutoff or normalized-parameter geometries raise
``UnsupportedGeometryError``. Non-finite wavelength derivatives raise
``ConvergenceError``. Structured solver methods continue to represent an
unguided or unconverged mode with ``SolverResult(converged=False)``; scalar
effective-index and cutoff conveniences continue to return ``NaN`` for that
expected absence.

Material loading
~~~~~~~~~~~~~~~~

Fiber loading no longer depends on ``PyOptik.MaterialBank``. Use the public
material protocol and registry for fixed or dispersive materials::

   from TypedUnit import ureg
   from PyFiberModes import ConstantIndex, MaterialRegistry

   materials = MaterialRegistry(models={"custom_glass": ConstantIndex(value=1.47 * ureg.dimensionless)})
   index = materials.refractive_index(name="custom_glass", wavelength=1550 * ureg.nm)

The built-in ``fused_silica`` and ``silica`` names continue to work in YAML
fiber definitions.

Structured solver failures
~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``Fiber.solve_effective_index(mode=mode)`` when failure details matter. It
returns ``SolverResult`` with ``converged``, ``value``, ``residual``,
``iterations``, ``bracket``, and ``message``. The historical
``Fiber.get_effective_index(mode=mode)`` convenience method remains available and
returns ``NaN`` on failure.

Removed solver modules
~~~~~~~~~~~~~~~~~~~~~~

The private fiber implementation, the fundamentals module and the Python
solver classes for two-layer, three-layer and multilayer fibers have been
removed. Use ``Fiber.get_effective_index`` or ``Fiber.solve_effective_index``
for modal roots. Call ``fiber.get_U_parameter(mode=mode)``,
``fiber.get_wavelength_from_V0(normalized_frequency=V0)`` and
``fiber.get_propagation_constant_from_omega(mode=mode, omega=omega)`` directly on the fiber.

Plotting dependency
~~~~~~~~~~~~~~~~~~~

Matplotlib is now optional. Install ``PyFiberModes[plotting]`` when using
``Field.plot``. The plotting module is loaded lazily. TypedUnit also depends on Matplotlib for
quantity-aware plotting support.

0.13
----

Python 3.10 support ended in 0.13.2. PyFiberModes now requires Python 3.11 or
newer. The misspelled group-velocity aliases and obsolete solver compatibility
wrappers were removed before the stable public API policy was introduced.
