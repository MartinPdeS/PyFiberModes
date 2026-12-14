.. _api_reference:

API reference
=============

The public API is grouped by task. NumPyDoc descriptions, signatures,
inheritance, and source links are generated directly from the package.
The supported import boundary and compatibility guarantees are defined in the
:doc:`api_policy` and :doc:`public_api_contract`; user-visible changes are collected in the
:doc:`migration_guide`.

.. toctree::
   :hidden:
   :maxdepth: 2

   code/fibers
   code/fields
   code/analysis
   code/fundamentals
   code/experiments
   code/profiles

.. grid:: 1 1 2 2
   :gutter: 2

   .. grid-item-card:: Fibers and layers
      :link: code/fibers
      :link-type: doc

      Build, load, and inspect concentric fiber structures.

   .. grid-item-card:: Fields
      :link: code/fields
      :link-type: doc

      Evaluate vector components and derived optical quantities.

   .. grid-item-card:: Analysis and propagation
      :link: code/analysis
      :link-type: doc

      Discover, sweep, optimize, overlap, and propagate modes.

   .. grid-item-card:: Modes and fundamentals
      :link: code/fundamentals
      :link-type: doc

      Mode identifiers and lower-level analytical helpers.

   .. grid-item-card:: Experiments and sensitivity
      :link: code/experiments
      :link-type: doc

      Track branches, export labeled data and separate dispersion contributions.

   .. grid-item-card:: Materials, profiles and open boundaries
      :link: code/profiles
      :link-type: doc

      Define graded cores, evaluate material indices and estimate bend loss.
