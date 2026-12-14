"""
Will two pulses arrive together?
================================

Launch a short pulse into LP01 and LP11 at 1310 nm. After 100 m of the
bundled SMF28 model, would a detector resolve two arrivals? Estimate the
relative group delay and draw an idealized pulse trace.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, LP11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1310 * ureg.nm)
length = 100 * ureg.m
duration = 150 * ureg.ps
speed = 1 * ureg.speed_of_light
modes = (LP01, LP11)
assert set(modes).issubset(fiber.find_modes(max_nu=1, max_m=1))

# %%
# Group delay is length times group index divided by c. Subtract the
# earlier arrival so that the time axis displays the small difference
# between the packets. Phase index would give a different answer.
delays = {mode: (length * fiber.get_group_index(mode=mode) / speed).to("ps") for mode in modes}
first = min(delays.values())
separation = max(delays.values()) - first
print(f"Earlier arrival   {min(delays, key=delays.get)}")
print(f"Separation        {separation.magnitude:.1f} ps")
print(f"Pulse widths      {(separation / duration).m_as(''):.2f}")

# %%
# Model each intensity as a Gaussian with the specified full width at
# half maximum. Assume equal energy, negligible pulse broadening, no
# coupling and a detector collecting both orthogonal spatial modes.
# At half a pulse width from a center the exponential equals one half.
time = np.linspace(-300, separation.magnitude + 300, 801) * ureg.ps
traces = {}
for mode in modes:
    offset = (time - (delays[mode] - first)) / duration
    traces[mode] = np.exp(-4 * np.log(2) * offset.m_as("")**2)
detected = sum(traces.values())
assert separation > 0 * ureg.ps

# %%
figure, axis = plt.subplots(figsize=(9, 3.9), layout="constrained")
for mode, color in zip(modes, ("#007a83", "#d36520"), strict=True):
    axis.fill_between(time.magnitude, traces[mode], color=color, alpha=0.4, label=str(mode))
axis.plot(time.magnitude, detected, lw=2, color="#173968", label="Total")
axis.annotate("", xy=(0, 1.1), xytext=(separation.magnitude, 1.1),
              arrowprops={"arrowstyle": "<->", "color": "#173968"})
axis.text(separation.magnitude / 2, 1.14, f"{separation.magnitude:.0f} ps", ha="center")
axis.set(xlabel="Time since first pulse center (ps)", ylabel="Relative optical power", ylim=(0, 1.32))
axis.legend(frameon=False)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# The predicted separation exceeds two pulse widths here. Halve the link
# length and compare the valley between peaks. A real instrument adds its
# own response time, and the catalog profile is an idealized model.
