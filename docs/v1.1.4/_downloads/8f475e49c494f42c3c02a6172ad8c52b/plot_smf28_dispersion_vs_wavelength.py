r"""
Turn chromatic dispersion into a timing budget
==============================================

Two spectral components are separated by 0.8 nm. Estimate their arrival
time difference after a 10 km link and check it against the slope of
the group delay. Follow LP01 alone to isolate chromatic dispersion.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import Experiment, LP01

length = 10 * ureg.km
spacing = 0.8 * ureg.nm
wavelength = np.arange(1200, 1651, 2) * ureg.nm
scan = Experiment(fiber="SMF28", wavelength=wavelength, modes=[LP01])
result = scan.compute(metrics=("group_index", "dispersion"))
group = result["group_index"][0, :, 0]
dispersion = result["dispersion"][0, :, 0].to("ps / nm / km")

# %%
# Cross-check the slope
# ---------------------
# Compute a centered difference over neighboring wavelengths. The
# distance cancels when delay is expressed per unit length.
#
# .. math::
#
#    D = \frac{1}{c}\frac{dn_g}{d\lambda},\qquad
#    \Delta\tau \simeq D L\,\Delta\lambda.
#
# Keep the sign. Positive delay means the longer wavelength arrives
# later. Compare the two estimates at interior points only.
delay = length * group / ureg.speed_of_light
slope = (delay[2:] - delay[:-2]) / ((wavelength[2:] - wavelength[:-2]) * length)
np.testing.assert_allclose(slope.m_as("ps/nm/km"), dispersion.magnitude[1:-1], atol=0.002)
difference = (dispersion * length * spacing).to("ps")
nm = wavelength.magnitude
for channel in (1310, 1550):
    index = np.flatnonzero(nm == channel).item()
    print(f"{channel} nm   D = {dispersion[index].magnitude:+.2f} ps/(nm km)"
          f"   delay = {difference[index].magnitude:+.1f} ps")

# %%
# Can the link stay within 50 ps?
# -------------------------------
# The shaded strip is an example receiver budget. Inspect both signs
# of the delay when deciding which channels meet it.
budget = 50 * ureg.ps
figure, (material, link) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
material.plot(nm, dispersion.magnitude, color="#173968", lw=2.5, label="Solver")
material.plot(nm[1:-1:15], slope.m_as("ps/nm/km")[::15], "o", mfc="none", color="#c45113", label="Delay slope")
material.set(ylabel="Dispersion (ps/(nm km))", title="Chromatic dispersion")
material.legend(frameon=False)
link.axhspan(-budget.magnitude, budget.magnitude, color="#d3f3ec", label="±50 ps budget")
link.plot(nm, difference.magnitude, color="#007b80", lw=2.5)
link.set(ylabel="Arrival difference (ps)", title="10 km link   /   0.8 nm spacing")
link.legend(frameon=False)
for axis in (material, link):
    axis.axhline(0, color="#8494a6", lw=0.9)
    axis.set_xlabel("Wavelength (nm)")
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# This first-order difference estimates the delay between two nearby
# wavelengths. A broadband pulse near zero dispersion also samples the
# slope of D. Its full waveform depends on spectral phase and shape.
# :doc:`Separate the material and waveguide contributions <../analysis/plot_dispersion_budget>`
# to investigate the sign change.
