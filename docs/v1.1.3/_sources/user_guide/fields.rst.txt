Fields, power, and overlap
==========================

.. figure:: ../_static/figures/mode_atlas.png
   :alt: Signed LP fields showing one spot, two lobes, four lobes and a ring.

   In the :doc:`mode atlas <../gallery/fields/plot_mode_atlas>`, orange and
   teal indicate opposite signs of the horizontal electric field. Squaring
   the magnitude hides this sign change. The dashed circle marks the core.

Sampling a field
----------------

A :class:`~PyFiberModes.field.Field` samples an analytical radial solution on a
square Cartesian grid:

.. code-block:: python

   from PyFiberModes.units import ureg

   from PyFiberModes import LP01, load_fiber

   fiber = load_fiber(fiber_name="SMF28", wavelength=1.55e-6 * ureg.meter)
   field = fiber.get_mode_field(mode=LP01, limit=20e-6 * ureg.meter, n_point=251)
   components = field.get_components(components=("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"))

Use an odd ``n_point`` to include the fiber axis. ``limit`` is the positive
half-width, so the full domain is twice that value. Request related components
together with ``get_components`` and reuse the same ``Field`` instance.
The C++ solver samples one radial line and interpolates it to all six
Cartesian components. The grid uses x as the first array axis and y as
the second. The native cache retains the radial line and up to four
angular settings. Exported component arrays are independent copies.

``phi`` offsets the azimuthal dependence. ``theta`` rotates the transverse
electric and magnetic vectors about positive z while leaving the sample
positions and longitudinal components fixed. Both angles accept TypedUnit
quantities. A quarter turn maps (Ex, Ey) to (−Ey, Ex).

.. code-block:: python

   rotated = field.get_components(theta=90 * ureg.degree)
   field.normalize(power=2 * ureg.mW)
   print(field.get_power().to("mW"))

Changes to wavelength or geometry invalidate the sampled field and reset
the amplitude. The analytical model uses real guided-mode amplitudes.

Derived quantities
------------------

.. code-block:: python

   from PyFiberModes.units import ureg

   area_um2 = field.get_effective_area().to("micrometer ** 2")
   core_fraction = field.get_confinement_factor(radius=4.1e-6 * ureg.meter)
   sx, sy, sz = field.get_poynting_vector()
   guided_power = field.get_power()

Field amplitudes represent modal shapes rather than a launched absolute power.
Normalized overlap and confinement are therefore usually more portable than
raw amplitudes. Power-like integrals depend on the sampled window and grid.

Convergence procedure
---------------------

For any reported field integral:

#. Increase ``limit`` until the field is negligible at all four boundaries.
#. Hold that window fixed and increase ``n_point``.
#. Compare the final quantity, not only the image, between refinements.
#. Apply the same grid to both fields in an overlap calculation.

A smooth-looking plot can still have a biased integral if the domain clips the
evanescent tail. Near a material interface, resolution must also be sufficient
to represent the discontinuity.

Overlap and coupling
--------------------

The convenience method ``field_a.overlap(other=field_b)`` returns normalized complex
electric-field overlap. The standalone :func:`~PyFiberModes.propagation.overlap`
also supports an unnormalized result. Both fields must have identical grid
shapes and spacing. Construct the two fields with the same ``limit`` and
``n_point``. For example, two 101-by-101 arrays spanning different core
widths pair different physical positions and cannot be integrated together. :func:`~PyFiberModes.propagation.coupling_matrix` constructs
a Hermitian matrix from several fields and accepts an optional scalar or
sampled spatial perturbation. The native kernel conjugates the first field,
sums over all three electric components and applies the unweighted field
norms. It evaluates each distinct pair once, fills the lower triangle by
conjugation and sets the diagonal to zero. A complex perturbation therefore
still produces a Hermitian coupling matrix. The unnormalized overlap uses
the Cartesian cell area and has units of square volts.

Plotting
--------

Install the ``plotting`` extra, then render one or more named components:

.. code-block:: python

   from PyFiberModes.units import ureg

   figure = field.plot(plot_type=["Ex", "Ey", "Emod"], show=False)
   figure.savefig("mode-field.png", dpi=200, bbox_inches="tight")

Use ``show=False`` in scripts, tests, and headless environments.
