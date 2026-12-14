r"""
How accurately must a Gaussian beam be aligned?
================================================

A focused laser illuminates a fiber facet at 1310 nm. Choose a beam waist
that maximizes LP01 coupling, then estimate the lateral displacement that
costs 1 dB. Track the LP11 component as the spot moves off axis.

Assume a flat wavefront, common linear polarization and a weakly guiding
fiber. This scalar estimate ignores reflection and angular misalignment.
"""

import matplotlib.pyplot as plt
import numpy as np
from TypedUnit import ureg
from PyFiberModes import LP01, LP11, load_fiber

fiber = load_fiber(fiber_name="SMF28", wavelength=1310 * ureg.nm)
half_width = 18 * ureg.um
points = 241
basis = {}
for mode in (LP01, LP11):
    field = fiber.get_mode_field(mode=mode, limit=half_width, n_point=points)
    samples = field.Ex().m_as("V/m")
    basis[mode] = samples / np.sqrt(np.sum(np.abs(samples)**2))

# %%
# Match the spot size
# -------------------
# The Gaussian amplitude is exp(−r²/w²), so w is the 1/e² **intensity**
# radius. Normalize both arrays before taking the squared inner product.
# The uniform cell area cancels. The grid uses x along its first axis.
#
# .. math::
#
#    \eta_m = \frac{|\sum E_m^* G|^2}{\sum |E_m|^2 \sum |G|^2}.
#
# Search a finite set of waists. A peak at an endpoint would mean that
# the search interval needs to be widened.
grid = field.cartesian_coordinates
x, y = grid.x.m_as("um"), grid.y.m_as("um")
waists = np.linspace(2, 7, 101)
efficiencies = []
for waist in waists:
    beam = np.exp(-(x**2 + y**2) / waist**2)
    amplitude = np.sum(basis[LP01].conj() * beam)
    efficiencies.append(abs(amplitude)**2 / np.sum(beam**2))

best = np.argmax(efficiencies)
assert 0 < best < len(waists) - 1
waist = waists[best]
print(f"Best sampled waist = {waist:.2f} µm")
print(f"Centered LP01 fraction = {efficiencies[best]:.2%}")

# %%
# Compare the peak-normalized profiles. Their tails differ even at the
# optimum, so the centered efficiency can be less than unity.
figure, (profile, scan) = plt.subplots(1, 2, figsize=(10, 3.9), layout="constrained")
diameter = x[:, points // 2]
mode_slice = basis[LP01][:, points // 2]
profile.plot(diameter, abs(mode_slice / np.max(abs(mode_slice))), lw=2.6, color="#173968", label="LP01")
profile.plot(diameter, np.exp(-(diameter / waist)**2), "--", lw=2, color="#c45113", label="Gaussian")
profile.set(xlabel="x (µm)", ylabel="Relative amplitude", xlim=(-12, 12), title="At the facet")
profile.legend(frameon=False)
scan.plot(waists, 100 * np.array(efficiencies), color="#007f82", lw=2.5)
scan.scatter(waist, 100 * efficiencies[best], color="#c45113", zorder=3)
scan.axvline(waist, color="#c45113", ls=":", lw=1.2)
scan.set(xlabel="Waist (µm)", ylabel="LP01 coupling (%)", title=f"Best sample at {waist:.2f} µm")
for axis in (profile, scan):
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# Budget the lateral error
# ------------------------
# Shift along the x direction, across the two lobes of the selected LP11
# orientation. A centered beam is even in x, so its LP11 overlap vanishes.
# These two projections do not include every possible output channel.
offsets = np.linspace(0, 6, 121)
fractions = np.empty((len(offsets), len(basis)))
for row, offset in enumerate(offsets):
    beam = np.exp(-((x - offset)**2 + y**2) / waist**2)
    beam /= np.sqrt(np.sum(beam**2))
    for column, mode in enumerate(basis):
        fractions[row, column] = abs(np.sum(basis[mode].conj() * beam))**2

fundamental, odd = fractions.T
np.testing.assert_allclose(fundamental[0], efficiencies[best])
assert odd[0] < 1e-12 and np.all(fundamental + odd <= 1 + 1e-10)
loss = -10 * np.log10(fundamental / fundamental[0])
assert np.all(np.diff(loss) > 0) and loss[-1] > 1
tolerance = np.interp(1, loss, offsets)
print(f"1 dB excess loss at {tolerance:.2f} µm displacement")

# %%
# The vertical line marks a 1 dB penalty relative to the centered launch.
# The right panel shows the actual loss curve used for interpolation.
figure, (split, penalty) = plt.subplots(1, 2, figsize=(10, 3.9), layout="constrained")
split.plot(offsets, 100 * fundamental, color="#173968", lw=2.5, label="LP01")
split.plot(offsets, 100 * odd, color="#007f82", lw=2.5, label="LP11")
split.set(ylabel="Incident power fraction (%)", title="Where does the light go?")
split.legend(frameon=False)
penalty.plot(offsets, loss, lw=2.5, color="#173968")
penalty.axhline(1, ls=":", color="#c45113")
penalty.scatter(tolerance, 1, color="#c45113", zorder=3)
penalty.set(ylabel="LP01 excess loss (dB)", title=f"1 dB budget   /   {tolerance:.2f} µm")
for axis in (split, penalty):
    axis.axvline(tolerance, ls="--", color="#c45113")
    axis.set(xlabel="Lateral displacement (µm)", xlim=(0, 6), ylim=(0, None))
    axis.spines[["top", "right"]].set_visible(False)
plt.show()

# %%
# For a symmetry check, replace the shift in x with a shift in y.
# The chosen LP11 orientation then stays dark. Its orthogonal partner
# would receive the corresponding projection. Repeat on a wider, finer
# grid before using the interpolated distance as an alignment tolerance.
