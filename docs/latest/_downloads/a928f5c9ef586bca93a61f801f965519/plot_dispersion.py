"""
Tune waveguide dispersion with core index
==========================================

Can a change in index contrast reverse the sign of HE12 dispersion?
Keep both material indices constant with wavelength in each design.
This isolates the waveguide contribution to chromatic dispersion.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import FiberFactory, HE11, HE12, HE22

indices = np.linspace(1.464, 1.494, 101)
cladding = 1.4444
factory = FiberFactory(wavelength=1550 * ureg.nm)
factory.add_layer(name="core", radius=4 * ureg.um, index=indices * ureg.dimensionless)
factory.add_layer(name="cladding", radius=np.inf * ureg.um, index=cladding * ureg.dimensionless)
modes = (HE11, HE12, HE22)

# %%
# A second derivative can become sensitive to missing neighboring
# roots near cutoff. Restrict this study to V at least 5% above each
# cutoff. Report the range actually calculated for each branch.
dispersion = np.full((len(indices), len(modes)), np.nan)
for row, fiber in enumerate(factory):
    for column, mode in enumerate(modes):
        if fiber.V_number > 1.05 * fiber.get_mode_cutoff_v0(mode=mode):
            dispersion[row, column] = fiber.get_dispersion(mode=mode).m_as("ps/nm/km")
for column, mode in enumerate(modes):
    values = dispersion[:, column]
    print(f"{mode}    {np.nanmin(values):.1f} to {np.nanmax(values):.1f} ps/(nm km)")

# %%
# Isolate the HE12 zero. Interpolate only inside a pair that actually
# changes sign. A finer sweep around that pair improves the estimate.
branch = dispersion[:, 1]
left, = np.flatnonzero(branch[1:] * branch[:-1] < 0)
pair = slice(left, left + 2)
zero = np.interp(0, branch[pair], indices[pair])
print(f"HE12 changes sign near {zero:.5f}")

# %%
figure, axis = plt.subplots(figsize=(8, 4.3), layout="constrained")
axis.axhline(0, color="#8898a9", lw=1)
for column, (mode, color) in enumerate(zip(modes, ("#173968", "#007b80", "#c45113"), strict=True)):
    axis.plot(indices, dispersion[:, column], color=color, label=str(mode), lw=2.5)
axis.scatter(zero, 0, color="#007b80", edgecolor="white", s=70, zorder=3)
axis.annotate(f"HE12 zero at {zero:.5f}", (zero, 0), xytext=(1.475, -170),
              arrowprops={"arrowstyle": "->", "color": "#007b80"})
axis.set(xlabel="Core index", ylabel="Waveguide dispersion (ps/(nm km))")
axis.legend(frameon=False, loc="lower center", ncols=3)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# This zero belongs to the fixed-index model. For wavelength-dependent
# glass, include the :doc:`material contribution <../analysis/plot_dispersion_budget>`
# before interpreting the zero as a link design point.
