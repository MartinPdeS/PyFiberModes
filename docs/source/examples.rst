.. _examples_gallery:

Worked examples
===============

Start with a design question. Each example includes a runnable Python
script, a notebook and the figures you should see. To follow along,
install the plotting extra.

.. code-block:: bash

   python -m pip install "PyFiberModes[plotting]"

.. grid:: 1 1 2 2
   :gutter: 3

   .. grid-item-card:: How far can the launch spot move?
      :link: gallery/fields/plot_launch_alignment
      :link-type: doc
      :img-top: _static/figures/launch_alignment.png

      Size a Gaussian beam, offset it across the facet and find the
      displacement that costs **1 dB** of LP01 coupling.

   .. grid-item-card:: Will the entire band stay single mode?
      :link: gallery/analysis/plot_radius_tolerance
      :link-type: doc
      :img-top: _static/figures/radius_tolerance.png

      Compare two nominal core radii against the LP11 cutoff
      across **1530–1565 nm**. Check the worst corner analytically.

   .. grid-item-card:: Where does a milliwatt go?
      :link: gallery/basic/plot_mode_field_1
      :link-type: doc
      :img-top: _static/figures/mode_field_1.png

      Normalize HE11 and integrate the Poynting flux. About **81%**
      crosses the core in this example. See where the rest travels.

   .. grid-item-card:: Can a detector resolve two arrivals?
      :link: gallery/basic/plot_fiber_LP_modes
      :link-type: doc
      :img-top: _static/figures/fiber_LP_modes.png

      Launch a **150 ps** pulse into LP01 and LP11 and compare the
      arrival times after 100 m of fiber.

Follow a calculation
--------------------

.. list-table::
   :header-rows: 1
   :widths: 22 26 26 26

   * - Goal
     - Start
     - Calculate
     - Check
   * - Read a mode
     - :doc:`Phase and intensity <gallery/basic/plot_mode_field>`
     - :doc:`Radial nodes <gallery/basic/plot_mode_field_2>`
     - :doc:`Four field maps <gallery/fields/plot_mode_atlas>`
   * - Model a link
     - :doc:`Catalog inputs <gallery/SMF28/plot_smf28>`
     - :doc:`Group delay <gallery/SMF28/plot_smf28_group_index_vs_wavelength>`
     - :doc:`Timing budget <gallery/SMF28/plot_smf28_dispersion_vs_wavelength>`
   * - Design a fiber
     - :doc:`Mode cutoff <gallery/analysis/plot_mode_cutoff>`
     - :doc:`Fit a radius <gallery/analysis/plot_radius_fit>`
     - :doc:`Outer boundary <gallery/basic/plot_comparison_solvers>`
   * - Validate a result
     - :doc:`Index bounds <gallery/validation/plot_effective_index_bounds>`
     - :doc:`Grid convergence <gallery/validation/plot_field_area_convergence>`
     - :doc:`Solver diagnostics <gallery/validation/plot_solver_report>`

Browse by topic
---------------

.. toctree::
   :maxdepth: 2
   :hidden:

   /gallery/basic/index
   /gallery/SMF28/index
   /gallery/specialty_fibers/index
   /gallery/fields/index
   /gallery/analysis/index
   /gallery/validation/index
   /gallery/benchmarks/index

.. grid:: 1 2 3 3
   :gutter: 2

   .. grid-item-card:: Fundamentals
      :link: /gallery/basic/index
      :link-type: doc
      :text-align: center

      Modes, effective indices, dispersion, and the core API.

   .. grid-item-card:: SMF-28
      :link: /gallery/SMF28/index
      :link-type: doc
      :text-align: center

      A complete workflow using a familiar telecom fiber.

   .. grid-item-card:: Specialty fibers
      :link: /gallery/specialty_fibers/index
      :link-type: doc
      :text-align: center

      Multilayer and double-clad fiber studies.

   .. grid-item-card:: Fields and power
      :link: /gallery/fields/index
      :link-type: doc
      :text-align: center

      Vector fields, Poynting flux, overlap, and confinement.

   .. grid-item-card:: Analysis and design
      :link: /gallery/analysis/index
      :link-type: doc
      :text-align: center

      Structured sweeps, mode discovery, and coupled-mode propagation.

   .. grid-item-card:: Validation
      :link: /gallery/validation/index
      :link-type: doc
      :text-align: center

      Physical limits and independent consistency checks.

   .. grid-item-card:: Benchmarks
      :link: /gallery/benchmarks/index
      :link-type: doc
      :text-align: center

      Reproducible scaling and cache-performance measurements.
