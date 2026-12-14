"""
How large a window contains 95% of the field?
=============================================

Compare the physical core radius with the radius needed to collect 95%
of the sampled squared electric field. Repeat at two window sizes with
the same spatial step to check the influence of truncation.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import HE11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
core = fiber.first_layer.radius_out.to("um")
# Half-step radii keep samples off the integration boundary on both grids.
radii = (np.arange(120) + 0.5) * 0.1 * ureg.um
target = 0.95
curves = {}
estimates = []

# %%
# The denominator is the sum of :math:`|E|^2` over the entire square. A narrow
# window can make the fraction look too large. Restrict the numerator
# to circles fully contained in both windows.
for half_width in (12, 20):
    field = fiber.get_mode_field(mode=HE11, limit=half_width * ureg.um, n_point=20 * half_width + 1)
    fraction = np.array([field.get_confinement_factor(radius=r).magnitude for r in radii])
    assert np.all(np.diff(fraction) >= 0) and fraction[0] < target < fraction[-1]
    curves[half_width] = fraction
    estimates.append(np.interp(target, fraction, radii.magnitude))
    print(f"Half-width {half_width} µm    95% radius {estimates[-1]:.2f} µm")
print(f"Fraction inside the core = {field.get_confinement_factor(radius=core).magnitude:.2%}")

# %%
# The first panel shows the cumulative fraction. The second isolates
# the change caused by extending the window, in parts per million.
figure, (curve, difference) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
curve.plot(radii.magnitude, 100 * curves[20], color="#173968", lw=2.5)
curve.axvline(core.magnitude, color="#007b80", ls="--", label="Core radius")
curve.axhline(95, color="#8494a6", ls=":")
curve.scatter(estimates[-1], 95, color="#c45113", zorder=3, label="95% radius")
curve.set(ylabel="Enclosed squared field (%)", title="20 µm half-width")
curve.legend(frameon=False, loc="lower right")
difference.plot(radii.magnitude, 1e6 * (curves[12] - curves[20]), color="#007b80", lw=2.5)
difference.set(ylabel="Fraction difference (ppm)", title="12 µm minus 20 µm half-width")
for axis in (curve, difference):
    axis.set(xlabel="Integration radius (µm)", xlim=(0, 12))
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# Changing the grid spacing tests a different error. Repeat at twice
# the resolution. For an optical power fraction, integrate the
# :doc:`longitudinal Poynting flux <../basic/plot_mode_field_1>` instead.
