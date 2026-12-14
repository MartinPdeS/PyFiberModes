"""
Find the zero-dispersion wavelength
===================================

A pulse near 1.3 µm sees two competing contributions to dispersion.
Reevaluate the glass index at each wavelength, then compare the result
with the waveguide contribution obtained by freezing the indices locally.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import Experiment, LP01

wavelengths = np.arange(1200, 1651, 5) * ureg.nm
experiment = Experiment(fiber="SMF28", wavelength=wavelengths, modes=[LP01])
result = experiment.compute(metrics=("dispersion", "waveguide_dispersion", "material_dispersion"))
unit = "ps / nm / km"
total = result["dispersion"].to(unit).magnitude[0, :, 0]
waveguide = result["waveguide_dispersion"].to(unit).magnitude[0, :, 0]
material = result["material_dispersion"].to(unit).magnitude[0, :, 0]
np.testing.assert_allclose(total, waveguide + material, atol=1e-10)

# %%
# Locate the only sign change in this scan and interpolate between the
# two adjacent samples. Reporting the bracket makes the sampling interval
# visible alongside the estimate.
left, = np.flatnonzero(total[:-1] * total[1:] < 0)
pair = slice(left, left + 2)
bracket = wavelengths.magnitude[pair]
zero = np.interp(0, total[pair], bracket)
print(f"Zero dispersion near {zero:.1f} nm, between {bracket[0]} and {bracket[1]} nm")

# %%
# The material curve includes the interaction of glass dispersion and
# modal confinement. It is the difference between the total and the
# locally frozen-index waveguide calculation.
figure, axis = plt.subplots(figsize=(9.5, 4.5), layout="constrained")
axis.axhline(0, color="#778393", lw=1)
axis.plot(wavelengths.magnitude, total, color="#173968", lw=2.8, label="Total")
axis.plot(wavelengths.magnitude, material, color="#07837b", ls="--", lw=2, label="Material contribution")
axis.plot(wavelengths.magnitude, waveguide, color="#c45113", ls="-.", lw=2, label="Waveguide")
axis.scatter(zero, 0, color="#173968", s=50, zorder=4)
axis.annotate(f"{zero:.1f} nm", xy=(zero, 0), xytext=(1225, 8), arrowprops={"arrowstyle": "->"})
axis.set(xlabel="Vacuum wavelength (nm)", ylabel="LP01 dispersion (ps / nm / km)", xlim=(1200, 1650))
axis.legend(frameon=False, loc="upper left")
axis.grid(axis="y", alpha=0.2)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# A zero in this curve cancels second-order dispersion at one wavelength.
# A broadband pulse still samples the slope of the curve. Reduce the
# wavelength interval and repeat the scan to refine the crossing.
