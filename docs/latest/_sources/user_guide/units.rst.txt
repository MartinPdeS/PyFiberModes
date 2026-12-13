Units and conventions
=====================

Use the shared TypedUnit registry for physical inputs. The Python API
validates dimensions and converts compatible units for the native solver.
Bare physical inputs raise ``TypeError``. Incompatible dimensions raise
``pint.DimensionalityError``.

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import LP01, load_fiber

   fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
   field = fiber.get_mode_field(mode=LP01, limit=20 * ureg.um, n_point=201)
   print(field.get_effective_area().to("um**2"))

Use ``.to(...)`` to keep units and ``.m_as(...)`` to obtain a numerical value
in a specific unit. Scalar lengths such as the wavelength must be positive
and finite. An unbounded exterior uses ``float("inf") * ureg.m`` for its radius.

.. list-table:: Quantity conventions
   :header-rows: 1
   :widths: 28 25 47

   * - Quantity
     - Unit
     - Example
   * - Wavelength, radius, distance
     - m
     - ``1550 * ureg.nm``
   * - Refractive index, numerical aperture
     - dimensionless
     - ``1.444 * ureg.dimensionless``
   * - Propagation constant :math:`\beta`
     - rad/m
     - ``fiber.get_propagation_constant(mode=mode)``
   * - Phase or group velocity
     - m/s
     - ``fiber.get_group_velocity(mode=mode)``
   * - Group-velocity dispersion
     - s\ :sup:`2`/m
     - ``fiber.get_group_velocity_dispersion(mode=mode)``
   * - Dispersion
     - ps/(nm km)
     - ``fiber.get_dispersion(mode=mode)``
   * - Effective area
     - m\ :sup:`2`
     - ``field.get_effective_area().to("um**2")``

Geometry convention
-------------------

Layer radii are interface radii measured from the fiber axis. The final layer
is the exterior medium and is treated as extending outward; its stored outer
radius is not a second finite interface. Layers are indexed from the innermost
layer in the constructed :class:`~PyFiberModes.fiber.Fiber`, even though YAML
files are written from the outside toward the center for readability and
compatibility with the loader.

Mode convention
---------------

A :class:`~PyFiberModes.mode.Mode` combines a family, azimuthal order ``nu``,
and radial order ``m``. Radial numbering starts at one. TE and TM families use
``nu = 0``; HE and EH hybrid modes use positive azimuthal orders. LP modes are
the scalar weak-guidance representation and should not be mixed with vector
families when counting physically distinct modes without accounting for their
correspondence and degeneracy.

Supply explicit angular units for ``phi`` and ``theta``, for example
``90 * ureg.degree`` or ``0 * ureg.radian``. ``phi`` selects the azimuthal phase of the modal pattern; ``theta``
rotates the transverse observation axes.
