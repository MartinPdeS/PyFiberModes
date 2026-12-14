PyFiberModes
============

Calculate the modes of a circular optical fiber, see how their fields fill
the core, and follow what happens as you change wavelength or geometry.
Use a catalog fiber or supply your own concentric layers with physical units.

.. figure:: _static/figures/mode_atlas.png
   :alt: LP01 has a central spot, LP11 has two lobes, LP21 has four, and LP02 has a central spot surrounded by a ring.
   :target: gallery/fields/plot_mode_atlas.html
   :width: 100%

   **One fiber, four field patterns.** At 850 nm the bundled SMF28 model
   supports these four LP labels. Each panel shows the signed electric field
   relative to its own peak. :doc:`Reproduce the maps <gallery/fields/plot_mode_atlas>`.

.. grid:: 1 1 3 3
   :gutter: 2

   .. grid-item-card:: First calculation
      :link: getting_started
      :link-type: doc

      Install PyFiberModes, find a guided root and check your field area.

   .. grid-item-card:: Worked examples
      :link: examples
      :link-type: doc

      Set an alignment budget, separate pulse arrivals or test a core tolerance.

   .. grid-item-card:: API reference
      :link: code
      :link-type: doc

      Look up classes, named arguments, units and return values.

Where do the other modes go?
----------------------------

Increase the wavelength to 1550 nm and repeat the calculation. Only
LP01 remains guided. The same code works with nanometers, micrometers
or any other length unit in the TypedUnit registry.

.. literalinclude:: ../quickstart.py
   :language: python

.. code-block:: text

   850 nm LP01 LP02 LP11 LP21
   1310 nm LP01 LP11
   1550 nm LP01
   LP11 cutoff = 1499.7 nm

Follow :doc:`the cutoff calculation <gallery/analysis/plot_mode_cutoff>`
to see the branches end. The :doc:`workflow guide <workflows>` shows how
to use the same fiber for pulse dispersion and inverse design.

.. toctree::
   :maxdepth: 2
   :hidden:

   Start <getting_started>
   Guide <guide>
   Experiments <experiments>
   Examples <examples>
   API <code>
   Resources <resources.rst>
