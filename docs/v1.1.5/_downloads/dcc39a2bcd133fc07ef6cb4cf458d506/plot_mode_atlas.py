"""
Read the nodes of four LP modes
===============================

At 850 nm the bundled SMF28 model guides four distinct LP labels. Plot
the signed horizontal electric field to distinguish a change of sign
from a simple dip in intensity. The dashed circle marks the core.
"""

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, LP02, LP11, LP21, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
modes = (LP01, LP11, LP21, LP02)
assert set(fiber.find_modes(max_nu=3, max_m=2)) == set(modes)
half_width = 9 * ureg.um
radius = fiber.first_layer.radius_out.to("um").magnitude

# %%
# Take the same 18 µm square window for each mode, sampled every 0.06 µm.
# Each map has its own peak normalization. A global sign flip leaves a
# mode unchanged, so compare signs **within** a panel.
maps = []
for mode in modes:
    field = fiber.get_mode_field(mode=mode, limit=half_width, n_point=301)
    amplitude = field.Ex().to("V/m").magnitude.real
    maps.append(amplitude / np.max(np.abs(amplitude)))

# %%
# LP11 has a single nodal diameter and LP21 has two. LP02 instead has
# a circular node between the central spot and the outer ring.
background = "#09182c"
palette = LinearSegmentedColormap.from_list(
    "phase", ["#fff1c1", "#f59942", "#a23f32", background, "#134d87", "#0abcc6", "#bafff4"]
)
figure, axes = plt.subplots(1, 4, figsize=(12, 3.95), facecolor=background)
figure.subplots_adjust(left=0.025, right=0.975, top=0.82, bottom=0.14, wspace=0.045)
extent = np.array([-1, 1, -1, 1]) * half_width.to("um").magnitude
for axis, mode, values in zip(axes, modes, maps, strict=True):
    image = axis.imshow(values, extent=extent, origin="lower", cmap=palette, vmin=-1, vmax=1)
    axis.add_patch(plt.Circle((0, 0), radius, fill=False, color="white", alpha=0.75, linestyle=(0, (3, 4))))
    axis.set_title(str(mode), color="white", weight="bold", fontsize=15)
    axis.set_axis_off()

axes[0].plot([-8, -6], [-7.3, -7.3], color="white", lw=2)
axes[0].text(-7, -6.5, "2 µm", color="white", ha="center", fontsize=10)
figure.text(0.055, 0.065, "SMF28   /   850 nm", color="white", weight="bold", fontsize=12)
figure.text(0.49, 0.065, "Signed electric field   $E_x$ / max |$E_x$|", color="white", ha="center", fontsize=12)
bar = figure.colorbar(image, cax=figure.add_axes([0.72, 0.085, 0.22, 0.022]), orientation="horizontal", ticks=[-1, 0, 1])
bar.ax.tick_params(colors="white", length=0, labelsize=10)
bar.outline.set_visible(False)
plt.show()
