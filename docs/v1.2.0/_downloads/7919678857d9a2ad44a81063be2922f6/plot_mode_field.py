"""
Why a two-lobed mode has a dark center
======================================

At 1310 nm the bundled SMF28 model supports both LP01 and LP11. A camera
sees two bright regions for LP11. Do they oscillate together? Compare a
signed field map with the squared amplitude, then take a line through both
lobes to see what the camera misses.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, LP11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1310 * ureg.nm)
half_width = 12 * ureg.um
points = 301
axis_um = np.linspace(-half_width.m_as("um"), half_width.m_as("um"), points)
core = fiber.first_layer.radius_out.m_as("um")

# %%
# Sample on an odd grid so the middle column passes through y = 0.
# The first array axis is x and the second is y. Transpose the maps for
# Matplotlib, which puts the column index on the horizontal axis.
profiles = {}
for mode in (LP01, LP11):
    field = fiber.get_mode_field(mode=mode, limit=half_width, n_point=points)
    amplitude = field.Ex().m_as("V/m").real
    profiles[mode] = amplitude / np.max(np.abs(amplitude))

odd = profiles[LP11]
np.testing.assert_allclose(odd, -odd[::-1, :], atol=1e-10)
np.testing.assert_allclose(profiles[LP01], profiles[LP01][::-1, :], atol=1e-10)

# %%
# The two signs represent a relative phase of π. Squaring removes that
# information. The white circle marks the core boundary in both views.
figure, axes = plt.subplots(1, 2, figsize=(9, 4.2), layout="constrained")
for axis, values, palette, low, title in zip(
    axes, (odd, odd**2), ("RdBu_r", "inferno"), (-1, 0),
    ("LP11   /   signed $E_x$", "LP11   /   relative $|E_x|^2$"), strict=True,
):
    image = axis.pcolormesh(axis_um, axis_um, values.T, cmap=palette, vmin=low, vmax=1, shading="nearest")
    axis.add_patch(plt.Circle((0, 0), core, fill=False, color="white", lw=1.5, ls="--"))
    axis.set(aspect="equal", xlabel="x (µm)", ylabel="y (µm)", title=title)
    figure.colorbar(image, ax=axis, shrink=0.76)
plt.show()

# %%
# Compare the two modes on the same diameter. The overall sign of each
# solution is arbitrary. The sign reversal *within* LP11 is invariant.
figure, axis = plt.subplots(figsize=(8, 3.6), layout="constrained")
axis.axvspan(-core, core, color="#e1f4ef", label="Core")
axis.axhline(0, color="#8898ac", lw=0.9)
for mode, color in zip(profiles, ("#163967", "#c45113"), strict=True):
    axis.plot(axis_um, profiles[mode][:, points // 2], lw=2.4, color=color, label=str(mode))
axis.set(xlabel="x along the central diameter (µm)", ylabel="Signed field / peak magnitude", xlim=(-12, 12))
axis.legend(frameon=False, ncols=3)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# A centered, even launch field has zero scalar overlap with this odd
# LP11 pattern on a symmetric grid. Try shifting the launch spot in
# :doc:`the alignment study <../fields/plot_launch_alignment>`.
