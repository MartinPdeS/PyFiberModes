"""
Normalize a vector mode to 1 mW
===============================

How much of a milliwatt crosses the core? An eigenmode has an arbitrary
amplitude. Set its forward power, reconstruct the longitudinal Poynting
flux from the complex fields, and integrate over the core and cladding.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import HE11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
power = 1 * ureg.mW
field = fiber.get_mode_field(mode=HE11, limit=15 * ureg.um, n_point=301)
field.normalize(power=power)

# %%
# For peak phasors the time average introduces a factor of one half.
# Only transverse components enter the z component of E cross H*.
# Compare the reconstructed density point by point with the solver.
ex, ey, _ = field.electric
hx, hy, _ = field.magnetic
flux = 0.5 * (ex * hy.conjugate() - ey * hx.conjugate()).real
reported = field.get_poynting_vector()[2]
np.testing.assert_allclose(flux.m_as("W/m^2"), reported.m_as("W/m^2"), atol=1e-8)

# %%
# The native integral gives each sample one square cell. Keep units on
# the pixel area so converting micrometers to meters happens exactly once.
grid = field.cartesian_coordinates
step = grid.x[1, 0] - grid.x[0, 0]
inside = np.hypot(grid.x, grid.y) <= fiber.first_layer.radius_out
total = (flux.sum() * step**2).to("mW")
core_power = (flux[inside].sum() * step**2).to("mW")
np.testing.assert_allclose(total.magnitude, power.m_as("mW"), rtol=1e-10)
print(f"Core       {core_power.magnitude:.4f} mW")
print(f"Cladding   {(total - core_power).magnitude:.4f} mW")

# %%
# The boundary cuts through the tails of the field. Read the central
# section on the right to see how quickly the flux decays outside it.
radius = fiber.first_layer.radius_out.m_as("um")
x = grid.x[:, 0].m_as("um")
density = flux.m_as("uW/um^2")
figure, (image_axis, line_axis) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
image = image_axis.pcolormesh(x, x, density.T, shading="nearest", cmap="inferno")
image_axis.add_patch(plt.Circle((0, 0), radius, color="white", fill=False, ls="--"))
image_axis.set(aspect="equal", title="Forward flux", xlabel="x (µm)", ylabel="y (µm)")
figure.colorbar(image, ax=image_axis, label="µW/µm²", shrink=0.75)
line_axis.axvspan(-radius, radius, color="#d8f3f0", label="Core")
line_axis.plot(x, density[:, len(x) // 2], color="#173968", lw=2.5)
line_axis.set(title="Through the center", xlabel="x (µm)", ylabel="Forward flux (µW/µm²)", xlim=(-15, 15))
line_axis.legend(frameon=False)
line_axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# This fraction weights the field by forward power flow. The electric
# confinement factor uses a different integrand. Repeat with a wider
# window at the same spacing to test truncation, then halve the spacing
# to test how accurately the circular boundary is sampled.
