"""
When does the fiber become single mode?
=======================================

For fixed core radius and numerical aperture, increasing the wavelength
lowers the normalized frequency. Follow four scalar LP branches and
check where the higher orders stop guiding.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import Experiment, LP01, LP02, LP11, LP21, load_fiber

modes = (LP01, LP11, LP21, LP02)
wavelengths = np.arange(750, 1701, 5) * ureg.nm
scan = Experiment(fiber="SMF28", wavelength=wavelengths, modes=modes)
result = scan.compute(metrics=("normalized_beta",))
guided = result["normalized_beta"].magnitude[0]
assert guided.shape == (len(wavelengths), len(modes))

# %%
# The first axis indexes the radius scale. We selected its only value,
# 1. Each remaining column is a mode. The normalized propagation constant
# b approaches zero at cutoff. Keep missing roots as NaN to end each
# curve at its last guided sample.
fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
cutoff = fiber.get_mode_cutoff_wavelength(mode=LP11).to("nm").magnitude
last_guided = wavelengths.magnitude[np.isfinite(guided[:, 1])][-1]
assert last_guided < cutoff <= last_guided + 5
print(f"LP11 cutoff from the characteristic equation: {cutoff:.1f} nm")

# %%
# The vertical line comes from the independent cutoff calculation.
# LP21 and LP02 share a cutoff in this scalar step-index model.
figure, axis = plt.subplots(figsize=(10.5, 4.4), layout="constrained")
axis.axvspan(cutoff, 1700, color="#e1f4ef")
axis.axvline(cutoff, color="#246056", linewidth=1.2, linestyle="--")
axis.text(cutoff + 15, 0.72, "LP01 only", color="#155b51", weight="bold")
axis.text(cutoff + 15, 0.65, f"λ > {cutoff:.1f} nm", color="#155b51")
styles = [("#173968", "-"), ("#07837b", "--"), ("#c45113", "-."), ("#7745a3", ":")]
for mode, values, (color, style) in zip(modes, guided.T, styles, strict=True):
    axis.plot(wavelengths.magnitude, values, label=str(mode), color=color, ls=style, lw=2.6)
axis.set(xlabel="Vacuum wavelength (nm)", ylabel="Normalized propagation constant  b",
         xlim=(750, 1700), ylim=(0, 0.9))
axis.legend(ncols=4, loc="upper right", frameon=False)
axis.grid(axis="y", alpha=0.2)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# This cutoff belongs to the bundled idealization with a 4.1 µm core
# radius and numerical aperture 0.14. A measured cable cutoff also
# depends on the actual index profile and measurement conditions.
