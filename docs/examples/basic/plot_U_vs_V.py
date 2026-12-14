r"""
Read a vector-mode diagram in U and V
======================================

For a step-index fiber, V sets the available transverse scale and U
describes oscillation in the core. Follow four vector modes as the
radius grows. The construction follows the U–V diagram in Fig. 3.13
of Jacques Bures, with a reduced set of labels for clarity.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import HE11, HE21, TE01, TM01
from PyFiberModes.fiber import get_fiber_from_delta_and_V0

frequencies = np.linspace(0.8, 8, 181)
modes = (HE11, TE01, TM01, HE21)
values = np.full((len(frequencies), len(modes)), np.nan)

# %%
# Fix the relative index contrast and wavelength. A large contrast
# makes the vector branches easier to distinguish. Build each fiber
# once, then solve all four modes. Skip points at or below cutoff.
for row, frequency in enumerate(frequencies):
    fiber = get_fiber_from_delta_and_V0(
        delta=0.3, V0=frequency, cladding_index=1.444 * ureg.dimensionless,
        wavelength=1310 * ureg.nm,
    )
    for column, mode in enumerate(modes):
        if frequency > fiber.get_mode_cutoff_v0(mode=mode).magnitude:
            values[row, column] = fiber.get_U_parameter(mode=mode).magnitude

# %%
# The dimensionless cladding decay parameter satisfies W² = V² − U².
# A guided mode lies below the diagonal. At cutoff the decay vanishes.
decay_squared = frequencies[:, None]**2 - values**2
assert np.isfinite(values[:, 0]).all()
assert np.nanmin(decay_squared) >= -1e-10

# %%
figure, axis = plt.subplots(figsize=(8, 4.5), layout="constrained")
axis.plot(frequencies, frequencies, "--", color="#8595a3", label="U = V")
for column, (mode, color) in enumerate(zip(modes, ("#173968", "#008477", "#d36520", "#8655b4"), strict=True)):
    axis.plot(frequencies, values[:, column], color=color, label=str(mode), lw=2.3)
axis.set(xlabel="Normalized frequency V", ylabel="Core parameter U", xlim=(0.8, 8), ylim=(0, 5))
axis.legend(ncols=2, frameon=False)
axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# Repeat with a smaller contrast such as 0.003. Observe how the three
# higher-order curves approach one another in the weak-guidance limit.
