Choose a calculation
====================

For a first calculation, :doc:`solve LP01 at 1550 nm <getting_started>`
and check the result against the core and cladding indices. Then choose a
question below or browse :doc:`all examples <examples>`.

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

Choose a model
--------------

* **Guided modes.** Search :doc:`LP and vector families <user_guide/modes>`
  separately to avoid counting the same state twice.
* **Waveguide dispersion.** A :doc:`wavelength sweep <gallery/analysis/plot_structured_wavelength_sweep>`
  keeps the layer indices of the supplied fiber fixed.
* **Total dispersion.** A :doc:`catalog experiment <gallery/analysis/plot_dispersion_budget>`
  lets the material index change with wavelength.
* **Coherent inputs.** Preserve complex amplitudes in a
  :doc:`transfer matrix <gallery/analysis/plot_transfer_matrix>` to study interference.
* **Graded cores.** Use the :doc:`radial solver <code/profiles>` for a weakly
  guiding profile. Refine the cell spacing and move the exterior boundary independently.

The :doc:`user_guide/index` covers the inputs and units for each calculation.
Follow :doc:`workflows` for a complete design study, :doc:`theory` for
the equations and :doc:`troubleshooting` for common failure modes.

.. toctree::
   :hidden:
   :maxdepth: 2

   user_guide/index
   workflows
   theory
