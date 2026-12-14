PyFiberModes
============

How many modes can one fiber guide?
-----------------------------------

At 850 nm the bundled SMF28 model supports four LP labels. At 1550 nm only
the fundamental remains. The change comes from the ratio of core radius to
wavelength. :doc:`Follow the cutoff calculation <gallery/analysis/plot_mode_cutoff>`
or run this comparison to find the last higher-order mode.

.. literalinclude:: ../quickstart.py
   :language: python

.. code-block:: text

   850 nm LP01 LP02 LP11 LP21
   1310 nm LP01 LP11
   1550 nm LP01
   LP11 cutoff = 1499.7 nm

The LP11 cutoff belongs to this step-index model. For a measured fiber,
check its actual core radius, numerical aperture and cutoff definition.
See :doc:`workflows` for the effect of manufacturing tolerances.

.. toctree::
   :maxdepth: 2
   :hidden:

   Start <getting_started>
   Guide <guide>
   Experiments <experiments>
   Examples <examples>
   API <code>
   Resources <resources.rst>
