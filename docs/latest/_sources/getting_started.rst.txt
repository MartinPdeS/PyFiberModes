Getting started
===============

Calculate a guided mode, verify its effective index and check how much of
the field fits inside the sampling window. The calculations below use the
base package and Python 3.11 or newer.

Install PyFiberModes
--------------------

In an active virtual environment, install and check the package with
the same Python interpreter.

.. code-block:: bash

   python -m pip install PyFiberModes
   python -c "import PyFiberModes; print(PyFiberModes.__version__)"

.. dropdown:: Optional packages for plots, exports and advanced solvers

   * For :doc:`gallery examples <examples>` and field maps, install
     ``PyFiberModes[plotting]``.
   * For :doc:`Studio, labeled plots and NetCDF export <experiments>`, install
     ``PyFiberModes[experiment,plotting]``.
   * For external optimizers such as L-BFGS-B or propagation with event
     detection, install ``PyFiberModes[scipy]``. The built-in mode solvers,
     optimization and propagation run without SciPy.

   .. code-block:: bash

      python -m pip install "PyFiberModes[experiment,plotting]"

Your first guided mode
----------------------

Load the bundled SMF28 step-index model at a vacuum wavelength of 1550 nm.
The scalar fundamental mode, LP01, has an effective refractive index between
the cladding and core indices.

.. code-block:: python

   from PyFiberModes import LP01, load_fiber
   from PyFiberModes.units import ureg

   fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nanometer)
   neff = fiber.get_effective_index(mode=LP01)
   assert fiber.last_layer.refractive_index < neff < fiber.maximum_index
   print(f"{neff.magnitude:.6f}")

For this fiber definition the result is approximately **1.447491**.
The effective index is dimensionless. To extract a number from a result
with dimensions, first convert it to the unit you intend to report.

Check the sampled mode area
---------------------------

The effective area depends on how much of the field fits inside the window
and how finely the field is sampled. Use the same fiber for these three grids.

.. code-block:: python

   for half_width, samples in [(10, 101), (20, 201), (20, 401)]:
       field = fiber.get_mode_field(
           mode=LP01, limit=half_width * ureg.micrometer, n_point=samples
       )
       area = field.get_effective_area().to("micrometer ** 2")
       print(half_width, samples, round(area.magnitude, 3))

The first two grids keep the spacing at 0.2 µm and double the window width.
The area increases from about 64.417 to 64.519 µm² as the window includes more
of the evanescent tail. The last grid keeps the window fixed and halves the
spacing, giving about 64.515 µm². Repeat these checks for the mode and
accuracy you need, especially near cutoff.

Compare wavelengths
-------------------

.. figure:: _static/figures/mode_cutoff.png
   :alt: LP01 remains guided as higher orders reach cutoff. LP11 ends near 1500 nm.

   Follow the green dashed LP11 curve to the cladding limit at 1499.7 nm.
   The SMF28 example above operates to the right of that cutoff.

Run :doc:`the wavelength sweep <gallery/analysis/plot_mode_cutoff>`
or :doc:`inspect the fields at 850 nm <gallery/fields/plot_mode_atlas>`.
These calculations use the bundled step-index approximation. Compare a
measurement with the index profile and cutoff definition of the actual fiber.

Where to go next
----------------

Continue with :doc:`user_guide/fibers` to define a fiber,
:doc:`user_guide/modes` to calculate modal properties, or
:doc:`user_guide/fields` to analyze vector fields. Use :doc:`examples` for
downloadable examples and :doc:`code` for the complete API.
