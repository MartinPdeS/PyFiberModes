Coordinate grid source
======================

:mod:`PyFiberModes.coordinates` is a compiled extension. The Python
bindings convert quantities to meters and radians, then call the C++
coordinate routines. See :doc:`../../code/fields` for the public interface.

Coordinate transformations
--------------------------

.. literalinclude:: ../../../../cpp/coordinates/coordinates.cpp
   :language: cpp

Python bindings
---------------

.. literalinclude:: ../../../../cpp/coordinates/interface.cpp
   :language: cpp
