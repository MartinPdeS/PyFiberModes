r"""
From phase index to travel time
===============================

How long does an LP01 pulse take to travel 10 km? The propagation
constant describes phase. Its frequency derivative sets the group delay.
Calculate both indices and check the derivative using neighboring
wavelength samples.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import Experiment, LP01

length = 10 * ureg.km
wavelength = np.arange(1200, 1651, 2) * ureg.nm
scan = Experiment(fiber="SMF28", wavelength=wavelength, modes=[LP01])
result = scan.compute(metrics=("effective_index", "group_index"))
phase = result["effective_index"][0, :, 0].magnitude
group = result["group_index"][0, :, 0].magnitude

# %%
# Passing a catalog name lets the experiment update the glass index
# with wavelength. A single fiber snapshot would freeze its indices.
# The same length unit must appear in both wavelength factors below.
#
# .. math::
#
#    n_g=n_\mathrm{eff}-\lambda\,\frac{d n_\mathrm{eff}}{d\lambda},
#    \qquad \tau_g=L n_g/c.
#
# Exclude the two endpoints where the grid derivative is one-sided.
nm = wavelength.magnitude
estimate = phase - nm * np.gradient(phase, nm)
error = estimate[1:-1] - group[1:-1]
assert np.max(np.abs(error)) < 2e-6
delay = (length * group / ureg.speed_of_light).to("us")
for channel in (1310, 1550):
    index = np.flatnonzero(nm == channel).item()
    print(f"{channel} nm    group index {group[index]:.6f}    delay {delay[index].magnitude:.5f} µs")

# %%
# Subtract the shortest travel time so that nanosecond differences
# remain visible on a link with tens of microseconds of total delay.
relative = (delay - delay.min()).m_as("ns")
figure, (indices, timing) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
indices.plot(nm, phase, color="#183965", lw=2.3, label="Phase index")
indices.plot(nm, group, color="#007c7d", lw=2.3, label="Group index")
indices.plot(nm[1:-1:16], estimate[1:-1:16], "o", color="#bd5013", mfc="none", label="Grid derivative")
indices.set(ylabel="Index", title="LP01 in the catalog model")
indices.legend(frameon=False)
timing.plot(nm, relative, color="#007c7d", lw=2.5)
timing.scatter(nm[np.argmin(relative)], 0, color="#bd5013", zorder=3)
timing.set(ylabel="Delay above minimum (ns)", title="10 km of fiber")
for axis in (indices, timing):
    axis.set_xlabel("Wavelength (nm)")
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# The minimum in travel time occurs where the delay slope vanishes.
# :doc:`Calculate the slope <plot_smf28_dispersion_vs_wavelength>`
# and see how a finite source bandwidth translates into a timing spread.
