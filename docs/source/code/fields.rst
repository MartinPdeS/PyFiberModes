Fields and coordinates
======================

.. automodule:: PyFiberModes.field
   :members:
   :member-order: bysource
   :show-inheritance:

Coordinate grids
----------------

Use ``CartesianCoordinates.generate_from_square`` for a sampled field plane.
The first array index varies x and the second varies y. A square with
101 points per axis includes both endpoints and has 100 intervals.

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import CartesianCoordinates

   grid = CartesianCoordinates.generate_from_square(length=20 * ureg.um, n_points=101)
   print(grid.dx.to("nm"))
   cylindrical = grid.to_cylindrical()
   print(cylindrical.rho.shape, cylindrical.phi.units)

The native classes copy input arrays to writable double-precision storage.
Lengths are stored in meters and angles in radians. A quantity returned by
``grid.x`` shares its array with the grid and remains usable after the grid
is released. Use ``grid.x.copy()`` for a snapshot before shifting or scaling.

``generate_from_boundaries`` returns three independent one-dimensional axes.
For coordinate conversion, supply x and y arrays with broadcast-compatible
shapes. The z axis is copied unchanged.

.. automodule:: PyFiberModes.coordinates
   :members:
   :member-order: bysource

See the :doc:`native coordinate implementation and bindings <../_modules/PyFiberModes/coordinates>`.

.. toctree::
   :hidden:

   ../_modules/PyFiberModes/coordinates
