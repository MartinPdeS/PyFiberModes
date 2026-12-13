"""
Check power exchange between two modes
======================================

Launch light into the first of two phase-matched modes. A real symmetric
coupling matrix transfers power between them while preserving total power.
The first complete transfer occurs at a distance π / (2κ).
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import CoupledModeSystem

coupling = 0.25 / ureg.m
transfer_length = np.pi / (2 * coupling)
positions = np.linspace(0, 2, 201) * transfer_length
system = CoupledModeSystem(betas=np.zeros(2) / ureg.m, coupling=np.array([[0, 1], [1, 0]]) * coupling)
result = system.propagate(initial=[1, 0], z=positions)
power = result.powers.magnitude

# %%
# The second mode has an analytical power fraction sin²(κz). Test both
# the split and the sum, since conservation alone cannot detect an
# incorrect coupling rate.
expected = np.sin((positions * coupling).to("").magnitude) ** 2
np.testing.assert_allclose(power[:, 1], expected, atol=1e-7)
np.testing.assert_allclose(power.sum(axis=1), 1, atol=1e-7, rtol=0)
print(f"First transfer at {transfer_length.to('m').magnitude:.3f} m")

# %%
figure, axis = plt.subplots(figsize=(9, 4), layout="constrained")
axis.plot(positions.magnitude, power[:, 0], color="#173968", lw=2.5, label="Mode 1")
axis.plot(positions.magnitude, power[:, 1], color="#07837b", ls="--", lw=2.5, label="Mode 2")
axis.plot(positions.magnitude[::10], expected[::10], "o", mfc="none", mec="#c45113", label="Analytical mode 2")
axis.set(xlabel="Propagation distance (m)", ylabel="Power fraction", ylim=(-0.04, 1.22))
axis.legend(ncols=3, loc="upper center", frameon=False)
axis.spines[["top", "right"]].set_visible(False)
plt.show()
