"""
Separate the guided branches of a fiber family
==============================================

How strongly does a mode respond when only the core index changes?
Build a family with fixed radius, wavelength and cladding. Compare
each effective index against the two material indices.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import FiberFactory, HE11, HE12, HE22

indices = np.linspace(1.464, 1.494, 101)
cladding = 1.4444
factory = FiberFactory(wavelength=1550 * ureg.nm)
factory.add_layer(name="core", radius=4 * ureg.um, index=indices * ureg.dimensionless)
factory.add_layer(name="cladding", radius=np.inf * ureg.um, index=cladding * ureg.dimensionless)
modes = (HE11, HE12, HE22)

# %%
# A guided root lies between the cladding and core indices. Keep the
# missing branches as gaps so a line never connects across cutoff.
roots = np.full((len(indices), len(modes)), np.nan)
for row, fiber in enumerate(factory):
    for column, mode in enumerate(modes):
        if fiber.V_number > fiber.get_mode_cutoff_v0(mode=mode):
            roots[row, column] = fiber.get_effective_index(mode=mode).magnitude

valid = np.isfinite(roots)
assert valid[:, 0].all()
assert np.all(~valid | ((roots > cladding) & (roots < indices[:, None])))
for mode, count in zip(modes, valid.sum(axis=0), strict=True):
    print(f"{mode}   {count} of {len(indices)} designs resolved")

# %%
figure, axis = plt.subplots(figsize=(8, 4.4), layout="constrained")
axis.fill_between(indices, cladding, indices, color="#e7f2f6", label="Guided range")
axis.plot(indices, indices, color="#8093a7", ls="--", label="Core index")
for column, (mode, color) in enumerate(zip(modes, ("#173968", "#007b80", "#c45113"), strict=True)):
    axis.plot(indices, roots[:, column], color=color, label=str(mode), lw=2.5)
axis.set(xlabel="Core index", ylabel="Effective index", xlim=(indices[0], indices[-1]))
axis.legend(ncols=2, frameon=False)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# HE11 follows the core index most closely. A branch close to the
# lower boundary has a slowly decaying cladding field. Compare these
# curves with :doc:`group delay in the same family <plot_group_index>`.
