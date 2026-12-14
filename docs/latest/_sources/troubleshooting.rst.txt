Troubleshooting
===============

A mode disappears or a sweep returns NaN
-----------------------------------------

Check one wavelength on either side of the gap. A structured solve
keeps physical cutoff distinct from a numerical failure.

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import LP11, load_fiber

   for wavelength in (1310, 1550):
       fiber = load_fiber(fiber_name="SMF28", wavelength=wavelength * ureg.nm)
       solution = fiber.solve(mode=LP11)
       print(wavelength, solution.status, solution.value)

.. code-block:: text

   1310 converged 1.447470263696458 dimensionless
   1550 below_cutoff None

The bundled model puts LP11 cutoff near 1499.7 nm. Preserve the gap at
1550 nm. Interpolating through it would create a fictitious guided mode.

* For **below_cutoff**, compare with the :doc:`cutoff curve <gallery/analysis/plot_mode_cutoff>`.
* For **metric_failed**, check the effective index first. A derivative can
  require samples beyond cutoff even when the central root exists.
* For other failures, inspect ``solution.message``, the layer order and the
  root bracket. Compare a simple case with the :doc:`radial solver <gallery/validation/plot_solver_report>`.

The field looks clipped or the area keeps changing
--------------------------------------------------

For half-width :math:`L` and :math:`N` points, the spacing is
:math:`2L/(N-1)`. Double the window and change the point count from
101 to 201 to hold the spacing fixed. Next keep the window fixed and use
401 points. A change in the first test suggests a truncated tail. A change
in the second suggests insufficient resolution. See the
:doc:`area convergence example <gallery/validation/plot_field_area_convergence>`.

The sign of dispersion looks wrong
-----------------------------------

At 1550 nm the SMF28 model gives about **−3.37 ps/(nm km)** with frozen
indices and **+18.71 ps/(nm km)** with wavelength-dependent materials.
Check whether you supplied a fiber object or a catalog name to
:class:`~PyFiberModes.experiment.Experiment`. See the
:doc:`dispersion budget <gallery/analysis/plot_dispersion_budget>` for a
calculation of both quantities on the same grid.

Powers agree but the output phase differs
------------------------------------------

The propagation convention is :math:`\exp(-i\beta z)`. Subtracting a
common propagation constant changes the global phase. Compare at the same
distance from launch and in the same modal basis. Use
:doc:`two coherent inputs <gallery/analysis/plot_transfer_matrix>` to
check the sign of the relative phase.

A plot or export fails to import a dependency
----------------------------------------------

Field maps need Matplotlib. Labeled experiment plots and NetCDF export
also use the experiment extra. Install them in the interpreter running
the notebook or script.

.. code-block:: bash

   python -m pip install "PyFiberModes[plotting,experiment]"

To rebuild the documentation from the repository root, install the
documentation extra and run Sphinx with a non-interactive backend.

.. code-block:: bash

   python -m pip install -e ".[documentation]"
   MPLBACKEND=Agg python -m sphinx -W -b html docs/source docs/build/html
