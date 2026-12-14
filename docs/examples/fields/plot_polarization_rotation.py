"""
Rotate the polarization and keep one color scale
================================================

What would an x-polarized analyzer see as the transverse HE11 field
rotates? Use the same amplitude scale for all three orientations. Rescaling
each panel individually would make a weak residual look as bright as the
original field.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import HE11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
field = fiber.get_mode_field(mode=HE11, limit=12 * ureg.um, n_point=201)
axis_um = field.cartesian_coordinates.x[:, 0].m_as("um")
angles = (0, 45, 90)
reference_x, reference_y, _ = field.electric
peak = np.max(np.abs(reference_x.m_as("V/m")))

# %%
# Rotate the transverse vector with theta. Verify that the squared
# transverse magnitude is invariant at every point. The x component
# alone can change substantially while the total stays constant.
maps = []
for angle in angles:
    rotated = field.get_components(components=("Ex", "Ey"), theta=angle * ureg.degree)
    squared = abs(rotated["Ex"])**2 + abs(rotated["Ey"])**2
    reference = abs(reference_x)**2 + abs(reference_y)**2
    np.testing.assert_allclose(squared.magnitude, reference.magnitude, rtol=1e-10)
    maps.append(rotated["Ex"].m_as("V/m").real / peak)
    fraction = (abs(rotated["Ex"])**2).sum() / squared.sum()
    print(f"{angle:2d}°   horizontal fraction of transverse squared field = {fraction.magnitude:.6f}")

# %%
figure, axes = plt.subplots(1, 3, figsize=(10, 3.6), layout="constrained", sharey=True)
for axis, angle, values in zip(axes, angles, maps, strict=True):
    image = axis.pcolormesh(axis_um, axis_um, values.T, shading="nearest", cmap="RdBu_r", vmin=-1, vmax=1)
    axis.set(title=f"θ = {angle}°", xlabel="x (µm)", aspect="equal")
axes[0].set_ylabel("y (µm)")
figure.colorbar(image, ax=axes, shrink=0.72, label="Signed Ex / initial peak")
plt.show()

# %%
# At 90° the residual comes from the original y component. Inspect it
# with a separate normalization in :doc:`the component maps <plot_vector_components>`.
