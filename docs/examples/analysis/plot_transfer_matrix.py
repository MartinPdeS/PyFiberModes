"""
Control the output of a coupler with launch phase
=================================================

Two inputs carry equal power. Can changing only their relative phase
route all the light to one output? Use a lossless, phase-matched pair
at half the complete transfer length. The two paths to each output then
have equal magnitude, so interference determines the split.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import CoupledModeSystem

coupling = 100 / ureg.m
length = np.pi / (4 * coupling)
system = CoupledModeSystem(
    betas=np.full(2, 5.85e6) / ureg.m,
    coupling=np.array([[0, 1], [1, 0]]) * coupling,
)
positions = np.linspace(0, 1, 101) * length
phase = np.linspace(-np.pi, np.pi, 181)
launches = np.column_stack((np.ones_like(phase), np.exp(1j * phase))) / np.sqrt(2)
result = system.propagate_many(initial=launches, z=positions)
print("Positions, launches, modes", result.powers.shape)

# %%
# With the negative exponential convention, the first output amplitude
# is proportional to 1 − i exp(iφ). Its fraction of the total power is
# (1 + sin φ) / 2. Check the full phase scan, including both dark ports.
power = result.powers.magnitude
np.testing.assert_allclose(power[-1, :, 0], (1 + np.sin(phase)) / 2, atol=1e-12, rtol=0)
np.testing.assert_allclose(result.power_drift.magnitude, 0, atol=1e-12)

# %%
# A transfer matrix is convenient if the launches arrive later. Request
# only the endpoints and apply the final matrix to each input column.
transfer = system.transfer_matrix(z=positions[[0, -1]])
outputs = transfer.magnitude[-1] @ launches.T
np.testing.assert_allclose(outputs.T, result.amplitudes.magnitude[-1], atol=1e-12)

# %%
# At +90° the first output receives all the power. Reversing that phase
# sends the same total power to the second output.
degrees = np.rad2deg(phase)
figure, (map_axis, end_axis) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
image = map_axis.pcolormesh(positions.m_as("mm"), degrees, power[:, :, 0].T,
                            cmap="viridis", vmin=0, vmax=1, shading="nearest")
map_axis.set(xlabel="Distance (mm)", ylabel="Input phase difference (°)", title="Power fraction in mode 1")
figure.colorbar(image, ax=map_axis)
end_axis.plot(degrees, power[-1, :, 0], lw=2.5, color="#1563ac", label="Mode 1")
end_axis.plot(degrees, power[-1, :, 1], lw=2.5, color="#b3470c", ls="--", label="Mode 2")
end_axis.set(xlabel="Input phase difference (°)", ylabel="Output power fraction",
             xticks=[-180, -90, 0, 90, 180], title=f"After {length.m_as('mm'):.2f} mm")
end_axis.legend(frameon=False, loc="center right")
plt.show()
