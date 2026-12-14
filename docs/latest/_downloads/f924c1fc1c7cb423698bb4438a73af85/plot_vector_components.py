"""
Resolve weak components of HE11
================================

How large is the longitudinal electric field compared with the main
transverse component? Compute three components together, quantify their
peak ratios and reveal their different spatial symmetries.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import HE11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
field = fiber.get_mode_field(mode=HE11, limit=12 * ureg.um, n_point=201)
components = field.get_components(components=("Ex", "Ey", "Ez"))
axis_um = field.cartesian_coordinates.x[:, 0].m_as("um")
core = fiber.first_layer.radius_out.m_as("um")

# %%
# The amplitude is arbitrary before power normalization. Peak ratios
# cancel that common factor. Each maximum can occur at a different point.
peaks = {name: np.max(np.abs(values.m_as("V/m"))) for name, values in components.items()}
assert 0 < peaks["Ey"] < peaks["Ez"] < peaks["Ex"]
for name, peak in peaks.items():
    print(f"{name} peak / Ex peak = {peak / peaks['Ex']:.3%}")

# %%
# Use one color scale for the *shape* of each component and label the
# relative amplitude above each panel. The field array is indexed by
# (x, y), so transpose it for plotting on conventional Cartesian axes.
figure, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), layout="constrained", sharey=True)
for axis, (name, values) in zip(axes, components.items(), strict=True):
    normalized = values.m_as("V/m").real / peaks[name]
    image = axis.pcolormesh(axis_um, axis_um, normalized.T, shading="nearest", cmap="RdBu_r", vmin=-1, vmax=1)
    axis.add_patch(plt.Circle((0, 0), core, color="#303745", fill=False, ls="--", lw=1))
    axis.set(title=f"{name}   /   {peaks[name] / peaks['Ex']:.2%}", xlabel="x (µm)", aspect="equal")
axes[0].set_ylabel("y (µm)")
figure.colorbar(image, ax=axes, shrink=0.75, label="Signed field / own peak")
plt.show()

# %%
# The four lobes in Ey are part of this single HE11 solution. Seeing a
# higher-order pattern in a weak component alone does not establish that
# a second guided mode is present.
