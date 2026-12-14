"""
When does the outer glass boundary matter?
==========================================

Compare a core in infinite cladding with the same core inside a finite
glass jacket surrounded by air. Scale both cross sections down at fixed
wavelength. The absolute indices initially look identical, so also plot
the difference on a logarithmic scale.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, load_fiber

wavelength = 1550 * ureg.nm
infinite = load_fiber(fiber_name="SMF28", wavelength=wavelength, add_air_layer=False)
finite = load_fiber(fiber_name="SMF28", wavelength=wavelength, add_air_layer=True)
scales = np.linspace(0.30, 1, 101)
radii = scales * infinite.first_layer.radius_out.m_as("um")

# %%
# Scaling multiplies every finite boundary by the same factor. The air
# interface therefore approaches the axis along with the core boundary.
# Each value is a local eigenmode of a uniform fiber.
indices = []
for fiber in (infinite, finite):
    values = [fiber.scale(factor=scale).get_effective_index(mode=LP01).magnitude for scale in scales]
    indices.append(np.array(values))
difference = abs(indices[0] - indices[1])
assert np.isfinite(difference).all() and difference[0] > difference[-1]
for point in (0, -1):
    print(f"Core radius {radii[point]:.2f} µm   absolute index difference {difference[point]:.2e}")

# %%
# Set an illustrative error budget of one millionth in absolute
# effective index. Compare that budget with the separation of the curves.
budget = 1e-6
figure, (profiles, residual) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
profiles.plot(radii, indices[0], lw=3, color="#163968", label="Infinite cladding")
profiles.plot(radii, indices[1], "--", lw=2, color="#da6929", label="Glass in air")
profiles.set(ylabel="LP01 effective index", title="Two exterior models")
profiles.legend(frameon=False)
residual.semilogy(radii, difference, lw=2.2, color="#007b80")
residual.axhline(budget, ls="--", color="#be5114", label="Index budget")
residual.set(ylabel="Absolute index difference", title="Effect of the air boundary")
residual.legend(frameon=False)
for axis in (profiles, residual):
    axis.set_xlabel("Core radius (µm)")
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# When confinement weakens, the field reaches the glass-air interface.
# Differences close to the root tolerance can also reflect numerical
# error. Neither calculation predicts transmission through a taper.
