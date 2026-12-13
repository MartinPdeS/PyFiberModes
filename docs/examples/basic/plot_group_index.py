"""
Group index vs core index
=========================
"""
from PyFiberModes.units import ureg


# %%
# Imports
# ~~~~~~~
from PyFiberModes import ConvergenceError, FiberFactory, HE11, HE12, HE22
import matplotlib.pyplot as plt
import numpy

# %%
# Generating the fiber structures
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we create the different fiber design that we want to explore
core_indexes = numpy.linspace(1.464, 1.494, 100)
factory = FiberFactory(wavelength=1550e-9 * ureg.meter)
factory.add_layer(name="core", radius=4e-6 * ureg.meter, index=(core_indexes) * ureg.dimensionless)
factory.add_layer(name="cladding", radius=float("inf") * ureg.m, index=1.4444 * ureg.dimensionless)


# %%
# Preparing the figure
figure, ax = plt.subplots(1, 1)

ax.set(
    title='Group index vs core index',
    xlabel='Core refractive index',
    ylabel='Group index'
)

for mode in [HE11, HE12, HE22]:
    data = []
    for fiber in factory:
        try:
            group_index = fiber.get_group_index(mode=mode)
        except ConvergenceError:
            # Higher-order modes can be unguided below cutoff. Use NaN so the
            # plot shows a gap without obscuring other guided solutions.
            group_index = numpy.nan
        data.append(group_index)

    ax.plot(core_indexes, data, label=str(mode))

plt.legend()
plt.show()

# -
