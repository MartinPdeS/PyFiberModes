"""
Follow a shrinking core through cutoff
======================================

Start with a 20 µm core radius and reduce it to 2 µm at 1550 nm.
Which of four selected scalar branches disappear first? Compare the
last guided samples with a cutoff radius calculated from V.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import Fiber, LP01, LP11, LP21, LP02

wavelength = 1550 * ureg.nm
initial = 20 * ureg.um
cladding = 1.4444 * ureg.dimensionless
fiber = Fiber(wavelength=wavelength)
fiber.add_layer(name="core", radius=initial, index=1.4494 * ureg.dimensionless)
fiber.add_layer(name="cladding", radius=np.inf * ureg.um, index=cladding)
fiber.initialize_layers()

# %%
# The result axes are scale, wavelength and mode. Retain the whole scale
# axis and select the only wavelength. Missing roots break the curves.
scales = np.linspace(1, 0.1, 181)
modes = (LP01, LP11, LP21, LP02)
result = fiber.sweep(radius_scale=scales, modes=modes, metrics=["effective_index"])
indices = result["effective_index"][:, 0, :].magnitude
radii = (scales * initial).m_as("um")
assert indices.shape == (len(scales), len(modes))
assert np.isfinite(indices[:, 0]).all()

# %%
# For fixed indices, V scales linearly with radius. Verify that every
# resolved root lies above cutoff and report any unresolved points on
# the guided side. A small index contrast can be hard to resolve.
cutoffs = {}
for column, mode in enumerate(modes[1:], start=1):
    critical = wavelength * fiber.get_mode_cutoff_v0(mode=mode) / (2 * np.pi * fiber.get_NA())
    cutoffs[mode] = critical.m_as("um")
    last = radii[np.isfinite(indices[:, column])][-1]
    assert last >= cutoffs[mode]
    if np.any((radii > cutoffs[mode]) & ~np.isfinite(indices[:, column])):
        print(f'{mode} has unresolved samples above cutoff')
    print(f"{mode}    predicted cutoff {cutoffs[mode]:.3f} µm    last sample {last:.2f} µm")

# %%
# Read from left to right as the radius decreases. Subtract the exterior
# index so that the guiding threshold sits at zero.
figure, axis = plt.subplots(figsize=(9, 4.3), layout="constrained")
for column, (mode, color) in enumerate(zip(modes, ("#173968", "#008477", "#d1611d", "#8554b2"), strict=True)):
    axis.plot(radii, 1000 * (indices[:, column] - cladding.magnitude), label=str(mode), color=color, lw=2.3)
for value in (cutoffs[LP11], cutoffs[LP21]):
    axis.axvline(value, ls=":", color="#657783")
axis.axvspan(radii[-1], cutoffs[LP11], color="#e1f4ef")
axis.set(xlim=(20, 2), xlabel="Local core radius (µm)", ylabel="Index above cladding  × 10³")
axis.legend(ncols=2, frameon=False)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# LP21 and LP02 have the same scalar cutoff. LP02 approaches the cladding
# index so closely that the root can be unresolved even just above cutoff.
# Use the cutoff equation for the boundary. The shaded region is below
# the LP11 threshold. The sweep describes local modes only. Predicting
# lost power also requires the axial shape and coupling to other states.
