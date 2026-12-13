"""
Independent solver and dispersion checks
=========================================

This report compares analytical LP01 with the radial finite-volume solver.
All cell counts put the core boundary exactly on a cell face. Mesh refinement
alone cannot diagnose an outer boundary placed too close to the core.

A separate comparison uses the approximately 16.6 ps/(nm km) measured at
1550 nm on a 1.23 m SMF-28 specimen in
`a frequency-comb dispersion experiment <https://www.sciencedirect.com/science/article/pii/S1068520025002779>`_.
The catalog models an ideal step index with fixed numerical aperture. The
difference from the specimen includes material and profile uncertainty.
It is independent of the numerical refinement check.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, SolverSettings, load_fiber
from PyFiberModes.sensitivity import dispersion_components

wavelength = 1550 * ureg.nm
fiber = load_fiber(fiber_name="SMF28", wavelength=wavelength)
fiber.analysis.settings = SolverSettings(tolerance=1e-14)
analytical = fiber.solve(mode=LP01)
counts = np.array([120, 240, 480, 960, 1920])
figure, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
for multiple in (4, 6):
    errors = []
    for count in counts:
        solution = fiber.solve(mode=LP01, backend="radial", samples=int(count), limit=multiple * fiber.radius)
        errors.append(abs(solution.unwrap() - analytical.unwrap()).magnitude)
    axes[0].loglog(counts, errors, "o-", label=f"Outer radius = {multiple} core radii")
    print(f"Radius multiplier {multiple}, absolute index differences {errors}")
axes[0].set(xlabel="Radial cells", ylabel="Absolute effective-index difference")
axes[0].legend()
dispersion = dispersion_components(fiber="SMF28", mode=LP01, wavelength=wavelength)
measured = 16.6
predicted = dispersion["total"].magnitude
axes[1].bar(["Catalog model", "Measured specimen"], [predicted, measured], color=["#146c94", "#db8439"])
axes[1].set(ylabel="Dispersion (ps / nm / km)", title="SMF-28 at 1550 nm")
print(f"Predicted minus measured dispersion {predicted-measured:+.2f} ps/(nm km)")
print("Step refinement differences for total and waveguide dispersion", dispersion["refinement_difference"])
plt.show()
