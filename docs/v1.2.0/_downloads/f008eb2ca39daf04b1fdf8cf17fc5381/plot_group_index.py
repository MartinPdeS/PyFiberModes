"""
Find two vector modes with equal group delay
============================================

Can HE11 and HE12 travel together even when their phase indices differ?
Scan the core index at 1550 nm. Locate the change in arrival order and
interpolate a candidate design. Both materials have fixed indices.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import FiberFactory, HE11, HE12

indices = np.linspace(1.464, 1.494, 101)
cladding = 1.4444
factory = FiberFactory(wavelength=1550 * ureg.nm)
factory.add_layer(name="core", radius=4 * ureg.um, index=indices * ureg.dimensionless)
factory.add_layer(name="cladding", radius=np.inf * ureg.um, index=cladding * ureg.dimensionless)
modes = (HE11, HE12)
length = 1 * ureg.m
speed = 1 * ureg.speed_of_light

# %%
# Group index is a derivative. Leave a small buffer above cutoff so
# the neighboring frequencies also have guided solutions.
group = np.full((len(indices), len(modes)), np.nan)
for row, fiber in enumerate(factory):
    for column, mode in enumerate(modes):
        if fiber.V_number > 1.01 * fiber.get_mode_cutoff_v0(mode=mode):
            group[row, column] = fiber.get_group_index(mode=mode).magnitude

# %%
# A positive difference means that HE12 arrives later. Demand a single
# bracket before using linear interpolation inside it.
delay = (length * (group[:, 1] - group[:, 0]) / speed).m_as("ps")
left, = np.flatnonzero(delay[1:] * delay[:-1] < 0)
pair = slice(left, left + 2)
matched = np.interp(0, delay[pair], indices[pair])
print(f"Delay match near a core index of {matched:.5f}")
print(f"Bracket = {indices[left]:.5f} to {indices[left+1]:.5f}")

# %%
figure, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
for column, mode in enumerate(modes):
    axes[0].plot(indices, group[:, column], color=("#173968", "#007b80")[column], label=str(mode), lw=2.3)
axes[0].set_ylabel("Group index")
axes[0].legend(frameon=False)
axes[1].plot(indices, delay, color="#173968", lw=2.3)
axes[1].axhline(0, color="#8998a9", lw=1)
axes[1].scatter(matched, 0, color="#c45113", zorder=3)
axes[1].set_ylabel("HE12 minus HE11 delay over 1 m (ps)")
for axis in axes:
    axis.axvline(matched, ls=":", color="#c45113")
    axis.set_xlabel("Core index")
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# Matching the delays at one wavelength does not guarantee a match
# across a finite band. Compare the slopes in the
# :doc:`waveguide dispersion study <plot_dispersion>`.
