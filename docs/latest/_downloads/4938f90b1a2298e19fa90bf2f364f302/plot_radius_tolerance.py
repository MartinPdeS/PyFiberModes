r"""
Will a radius tolerance keep the whole band single mode?
========================================================

A design uses a nominal 4.10 µm core radius with a ±0.12 µm tolerance.
The source tunes from 1530 to 1565 nm. Does **every** permitted core
guide only LP01 across the entire band? Use the bundled SMF28 profile as
a fixed-NA model, then choose a safer nominal radius.

This is a design exercise. The tolerances are illustrative and do not
describe a manufacturer's specification.
"""

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np
from TypedUnit import ureg
from PyFiberModes import Experiment, LP01, LP11, load_fiber

band = np.array([1530, 1565]) * ureg.nm
nominal = 4.10 * ureg.um
tolerance = 0.12 * ureg.um
fiber = load_fiber(fiber_name="SMF28", wavelength=band[0])
reference_radius = fiber.first_layer.radius_out

# %%
# Start with the worst corner
# ---------------------------
# For a two-layer step-index fiber the first higher-order scalar mode
# appears when V exceeds the LP11 cutoff. With numerical aperture held
# fixed, the largest core at the shortest wavelength gives the largest V.
# Solve for the limiting radius and reserve the full positive tolerance.
#
# .. math::
#
#    V=\frac{2\pi a\,\mathrm{NA}}{\lambda},\qquad
#    a_\mathrm{limit}=\frac{V_{c,11}\lambda_\mathrm{min}}{2\pi\,\mathrm{NA}}.
#
# The nominal radius should lie strictly below the resulting upper bound.
cutoff = fiber.get_mode_cutoff_v0(mode=LP11)
aperture = fiber.get_NA()
limit = (cutoff * band[0] / (2 * np.pi * aperture)).to("um")
ceiling = limit - tolerance
revised = 4.04 * ureg.um
print(f"Maximum nominal radius before extra margin = {ceiling.magnitude:.4f} µm")
for choice in (nominal, revised):
    margin = limit - (choice + tolerance)
    print(f"Nominal {choice.magnitude:.2f} µm    margin {margin.m_as('nm'):+.1f} nm")

# %%
# Check the prediction on a grid
# ------------------------------
# The axes of the result are radius scale, wavelength and mode. Select
# the LP11 plane and compare its finite roots with the cutoff calculation
# at every sampled point. This extra check matters because a missing root
# on its own could also signal a solver failure.
radii = np.linspace(3.8, 4.4, 61) * ureg.um
wavelengths = np.arange(1450, 1611, 2) * ureg.nm
sweep = Experiment(
    fiber="SMF28", wavelength=wavelengths, modes=(LP01, LP11),
    radius_scale=(radii / reference_radius).m_as(""),
)
result = sweep.compute(metrics=("normalized_beta",))
b = result["normalized_beta"].magnitude
assert b.shape == (len(radii), len(wavelengths), 2)
assert np.isfinite(b[:, :, 0]).all()
guided = np.isfinite(b[:, :, 1])
boundary = (cutoff * wavelengths / (2 * np.pi * aperture)).to("um")
np.testing.assert_array_equal(guided, radii[:, None] > boundary[None, :])
assert revised < ceiling < nominal

# %%
# Read the tolerance boxes
# ------------------------
# Each box spans all wavelengths and all allowed radii for one design.
# The dashed line is the continuous cutoff. The colored cells come from
# the numerical sweep. Zoom in on the upper left corner of each box.
figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True, layout="constrained")
for axis, choice in zip(axes, (nominal, revised), strict=True):
    axis.pcolormesh(wavelengths.magnitude, radii.magnitude, guided, shading="nearest",
                    cmap=ListedColormap(["#dcf5ee", "#ffe4cc"]), vmin=0, vmax=1)
    axis.plot(wavelengths.magnitude, boundary.magnitude, "--", color="#744429", lw=1.6)
    axis.add_patch(Rectangle((band[0].magnitude, (choice - tolerance).magnitude),
                             (band[1] - band[0]).magnitude, 2 * tolerance.magnitude,
                             facecolor="none", edgecolor="#183765", lw=2))
    axis.scatter(band[0].magnitude, (choice + tolerance).magnitude, color="#183765", zorder=3)
    axis.text(1460, 4.34, "LP11 guided", color="#8c400d", weight="bold")
    axis.text(1460, 3.84, "LP01 only", color="#07675c", weight="bold")
    axis.set(xlabel="Wavelength (nm)", title=f"Nominal radius   {choice.magnitude:.2f} µm",
             xlim=(1450, 1610), ylim=(3.8, 4.4))
axes[0].set_ylabel("Actual core radius (µm)")
plt.show()

# %%
# The original box crosses the boundary. The revised box fits beneath
# it. The residual margin is small, so an increase in NA could change
# this conclusion. To include glass uncertainty, repeat the limiting
# calculation with the largest allowed NA. For dispersive glass, check
# NA across the band before deciding which wavelength is worst.
