"""
Infer a core radius from an effective index
===========================================

Suppose LP01 has an effective index of 1.4478 at 1550 nm. What core
radius is consistent with that observation if both glass indices are
known? Use the SMF28 material indices and vary only the core boundary.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import DesignParameter, LP01, load_fiber
from PyFiberModes.optimization import ModalTarget, fit_modes

fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
observed = 1.4478 * ureg.dimensionless
target = ModalTarget(mode=LP01, metric="effective_index", value=observed, tolerance=1e-6 * ureg.dimensionless)
radius = DesignParameter.layer_radius(layer=0, bounds=(3 * ureg.um, 5 * ureg.um))
fit = fit_modes(fiber=fiber, parameters=[radius], targets=[target], method="bounded", options={"xatol": 1e-6})
if not fit.success:
    raise RuntimeError(fit.message)

# %%
# Recompute the signed residual from the returned fiber. The tolerance
# scales the objective. Always check the achieved error separately.
estimated = fit.fiber.first_layer.radius_out.to("um").magnitude
residual = fit.fiber.get_effective_index(mode=LP01) - observed
assert abs(residual) < target.tolerance
print(f"Radius = {estimated:.4f} µm, index residual = {residual.magnitude:+.2e}")

# %%
# A sweep across the full interval checks whether the fit lies at a bound
# or whether several radii give the same effective index. In this two-layer
# model the exterior is infinite, so scaling moves only the core boundary.
radii = np.linspace(3, 5, 81) * ureg.um
scales = (radii / fiber.first_layer.radius_out).to("").magnitude
result = fiber.sweep(radius_scale=scales, modes=[LP01], metrics=["effective_index"])
errors = result["effective_index"][:, 0, 0] - observed
assert np.all(np.diff(errors.magnitude) > 0)

# %%
figure, axis = plt.subplots(figsize=(9, 4.2), layout="constrained")
axis.axhline(0, color="#768598", linestyle="--")
axis.plot(radii.magnitude, 1e4 * errors.magnitude, color="#173968", lw=2.5)
axis.scatter(estimated, 1e4 * residual.magnitude, color="#c45113", zorder=3, s=60)
axis.annotate(f"Fitted radius  {estimated:.3f} µm", xy=(estimated, 0), xytext=(3.25, 2),
              arrowprops={"arrowstyle": "->", "color": "#c45113"})
axis.set(xlabel="Core radius (µm)", ylabel="Index residual  × 10⁴", xlim=(3, 5))
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# The result is conditional on the specified glass indices. A single
# index observation cannot in general determine both radius and contrast.
# Add measurements at other wavelengths or for other modes to constrain
# a larger design space.
