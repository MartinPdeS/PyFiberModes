"""
Locate radial nodes without a 2D mesh
=====================================

LP01, LP02 and LP03 have the same angular symmetry. Distinguish them by
counting sign changes along one radius. Use an enlarged core so that all
three modes are guided at the same wavelength.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, LP02, LP03, load_fiber

reference = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
fiber = reference.scale(factor=3.5)
core = fiber.first_layer.radius_out.to("um")
radius = np.linspace(0, 1.65, 801) * core
print(f"Scaled core radius = {core.magnitude:.2f} µm")

# %%
# One vectorized call per mode returns electric and magnetic components
# along the radius. Orient each scalar profile to start at +1. Locate
# sign changes and interpolate between adjacent samples to estimate each
# zero. The first radial order has no interior node.
profiles = {}
for order, mode in enumerate((LP01, LP02, LP03), start=1):
    electric, _ = fiber.get_radial_fields(mode=mode, radius=radius)
    values = (electric.rho / electric.rho[0]).magnitude
    left = np.flatnonzero(np.diff(np.signbit(values)))
    fraction = values[left] / (values[left] - values[left + 1])
    nodes = radius[left] + fraction * (radius[left + 1] - radius[left])
    assert len(nodes) == order - 1 and np.all(nodes < core)
    profiles[mode] = values, nodes
    print(f"{mode}   nodes (µm) = {nodes.magnitude.round(3)}")

# %%
# The field continues through the core boundary. A radial node is a
# zero of the field and need not coincide with a change of material.
figure, axes = plt.subplots(3, 1, figsize=(8.5, 6), sharex=True, sharey=True, layout="constrained")
for axis, mode, color in zip(axes, profiles, ("#153968", "#007f82", "#c45113"), strict=True):
    values, nodes = profiles[mode]
    axis.axvspan(core.magnitude, radius[-1].magnitude, color="#eaf0f6")
    axis.axhline(0, color="#8998a9", lw=0.9)
    axis.plot(radius.magnitude, values, color=color, lw=2.3)
    axis.scatter(nodes.magnitude, np.zeros(len(nodes)), facecolor="white", edgecolor=color, lw=2, zorder=3)
    axis.set(ylabel=str(mode), xlim=(0, radius[-1].magnitude), ylim=(-0.55, 1.1))
    axis.spines[["top", "right"]].set_visible(False)
axes[0].text(core.magnitude + 0.5, 0.7, "Cladding", color="#435770")
axes[-1].set_xlabel("Distance from the fiber axis (µm)")
figure.suptitle("Signed electric amplitude relative to the center", weight="bold")
plt.show()

# %%
# Try repeating the calculation at a smaller scale. Check which modes
# are guided before dividing by their central amplitude. A missing
# solution below cutoff should never be counted as a field of zeros.
