Defining fibers and materials
=============================

Bundled definitions
-------------------

The simplest route is :func:`~PyFiberModes.fiber.load_fiber`. Pass a bundled
YAML filename without its extension and supply the vacuum wavelength.
The loader evaluates dispersive materials at that wavelength.

.. code-block:: python

   from PyFiberModes.units import ureg

   from PyFiberModes import load_fiber

   fiber = load_fiber(fiber_name="SMF28", wavelength=1.55e-6 * ureg.meter)
   for layer in fiber.layers:
       print(layer.name, layer.radius_in, layer.radius_out, layer.refractive_index)

The bundled catalog lives in ``PyFiberModes/fiber_files``. Definitions may use
an explicit ``index``, a registered ``material``, or a numerical aperture
relative to the adjacent outer layer. A compact two-layer definition is:

.. code-block:: yaml

   # Layers are listed from outside to inside.
   layers:
     cladding:
       name: cladding
       radius: 62.5e-6
       material: fused_silica
     core:
       name: core
       radius: 4.1e-6
       NA: 0.14

Custom material models
----------------------

Use :class:`~PyFiberModes.materials.MaterialRegistry` when a definition names a
material that is not built in. A model can be any callable receiving wavelength
as a length quantity and returning a dimensionless index quantity:

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import MaterialRegistry

   materials = MaterialRegistry(models={
       "my_glass": lambda wavelength: (1.46 - 0.003 * (wavelength.to("micrometer").magnitude - 1.0)) * ureg.dimensionless,
   })
   index = materials.refractive_index(name="my_glass", wavelength=1550 * ureg.nm)
   print(index)  # 1.45835 dimensionless

This linear model illustrates the registry interface. To use it in a
fiber, pass ``index`` to ``add_layer`` or reference ``my_glass`` in a YAML
definition and pass ``materials=materials`` to ``load_fiber``.

Programmatic construction
--------------------------

For a single structure, create a :class:`~PyFiberModes.fiber.Fiber`, add layers
from the center outward, and initialize it once all interfaces are defined:

.. code-block:: python

   from PyFiberModes.units import ureg

   from PyFiberModes import Fiber

   fiber = Fiber(wavelength=1.55e-6 * ureg.meter)
   fiber.add_layer(name="core", radius=4.1e-6 * ureg.meter, index=1.450 * ureg.dimensionless)
   fiber.add_layer(name="cladding", radius=float("inf") * ureg.meter, index=1.444 * ureg.dimensionless)
   fiber.initialize_layers()

Use :class:`~PyFiberModes.factory.FiberFactory` when radii or indices are
iterables and you want the Cartesian product of several designs.

Mutation and caches
-------------------

Call :meth:`~PyFiberModes.fiber.Fiber.update_wavelength` when changing
wavelength. This clears cached solutions and keeps the existing indices.
Reload the catalog fiber at the new wavelength to reevaluate its materials. Layer radius and refractive-index assignments also validate units and clear caches. Prefer
:meth:`~PyFiberModes.fiber.Fiber.sweep` or the optimization helpers for repeated
calculations because they work on copies and keep the input fiber unchanged.
