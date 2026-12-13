.. _examples_gallery:

Example galleries
=================

Learn PyFiberModes through focused, executable examples. Start with the API
fundamentals, continue with measured fibers and field analysis, then explore
design, validation, and performance. Every gallery page includes downloadable
Python source and a notebook.

Four calculations to try
------------------------

* :doc:`Read the nodes of four LP modes <gallery/fields/plot_mode_atlas>` from the sign of the electric field.
* :doc:`Find the single-mode range <gallery/analysis/plot_mode_cutoff>` with a wavelength sweep.
* :doc:`Locate zero dispersion <gallery/analysis/plot_dispersion_budget>` and compare the two contributions.
* :doc:`Infer a core radius <gallery/analysis/plot_radius_fit>` and verify the fit across the design interval.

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
