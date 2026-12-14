"""
Audit the catalog model at three wavelengths
============================================

What does the name SMF28 specify in this package? Check the core radius,
numerical aperture and normalized frequency before using the profile in a
link calculation. Count the guided LP labels at three wavelengths.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, LP11, load_fiber

wavelengths = np.array([850, 1310, 1550]) * ureg.nm
frequencies = []
labels = []
for wavelength in wavelengths:
    fiber = load_fiber(fiber_name="SMF28", wavelength=wavelength)
    radius = fiber.first_layer.radius_out
    aperture = fiber.get_NA()
    frequency = (2 * np.pi * radius * aperture / wavelength).m_as("")
    frequencies.append(frequency)
    modes = fiber.find_modes(max_nu=3, max_m=2)
    assert LP01 in modes
    labels.append(", ".join(str(mode) for mode in modes))
    print(f"{wavelength.magnitude} nm    a = {radius.m_as('um'):.2f} µm    "
          f"NA = {aperture.magnitude:.3f}    V = {frequency:.3f}")

# %%
# Compare each bar with the LP11 cutoff. In this scalar step-index
# model the fundamental LP01 survives below that threshold. LP labels
# group degenerate orientations and polarizations together.
threshold = fiber.get_mode_cutoff_v0(mode=LP11).magnitude
figure, axis = plt.subplots(figsize=(8.5, 3.8), layout="constrained")
rows = np.arange(len(wavelengths))
axis.barh(rows, frequencies, height=0.56, color=["#173968", "#166d94", "#008477"])
axis.axvline(threshold, ls="--", color="#df702d", lw=2, label=f"LP11 cutoff   V = {threshold:.3f}")
for row, frequency, names in zip(rows, frequencies, labels, strict=True):
    axis.text(0.1, row, names, va="center", color="white", weight="bold")
    axis.text(frequency + 0.15, row, f"{frequency:.2f}", va="center")
axis.set_yticks(rows, [f"{value} nm" for value in wavelengths.magnitude])
axis.set(xlabel="Normalized frequency V", xlim=(0, 5), ylim=(-0.6, 3))
axis.legend(frameon=False, loc="upper right")
axis.spines[["top", "right", "left"]].set_visible(False)
plt.show()

# %%
# The catalog represents a simplified circular profile. Its LP11 cutoff
# follows from these inputs. Check the actual index profile and specified
# cable cutoff before applying the prediction to a commercial link.
