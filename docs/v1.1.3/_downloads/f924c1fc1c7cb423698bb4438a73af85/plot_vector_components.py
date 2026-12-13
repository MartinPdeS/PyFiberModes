"""
Vector field components
=======================

Evaluate several components together so they share one radial solver pass.
"""
from PyFiberModes.units import ureg

import matplotlib.pyplot as plt

from PyFiberModes import HE11
from PyFiberModes.fiber import load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)
field = fiber.get_mode_field(mode=HE11, limit=12e-6 * ureg.meter, n_point=151)
components = field.get_components(components=("Ex", "Ey", "Ez"))

# %%
figure, axes = plt.subplots(1, 3, figsize=(10, 3), constrained_layout=True)
for axis, (name, values) in zip(axes, components.items()):
    image = axis.imshow(values.to("volt / meter").magnitude.real, origin="lower", cmap="RdBu_r")
    axis.set_title(name)
    axis.set_axis_off()
    figure.colorbar(image, ax=axis, shrink=0.75)

plt.show()
