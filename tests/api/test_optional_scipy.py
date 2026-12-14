"""Exercise the base installation independently of SciPy test references."""

import subprocess
import sys


def test_core_without_scipy():
    """Block SciPy before importing the package in a fresh interpreter."""
    subprocess.run([sys.executable, "-c", CORE_CHECK], check=True)


CORE_CHECK = """
import sys
class NoSciPy:
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "scipy":
            raise ModuleNotFoundError("No module named 'scipy'", name=fullname)

sys.meta_path.insert(0, NoSciPy())
import numpy as np
from TypedUnit import ureg
from PyFiberModes import CoupledModeSystem, DesignParameter, HE11, LP01, load_fiber
from PyFiberModes.optimization import ModalTarget, fit_modes
from PyFiberModes.resonances import estimate_bend, solve_resonance

fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
index = fiber.get_effective_index(mode=LP01)
assert abs(fiber.solve(mode=LP01, backend="radial").unwrap() - index) < 1e-6
sweep = fiber.sweep(parameters=[1540, 1550] * ureg.nm, modes=[LP01, HE11], tracking="overlap", n_point=31)
assert np.all(sweep.overlap[:, 1, :] > 0.99)
radius = DesignParameter.layer_radius(layer=0, bounds=(3 * ureg.um, 5 * ureg.um))
target = ModalTarget(mode=LP01, metric="effective_index", value=index, tolerance=1e-6 * ureg.dimensionless)
assert fit_modes(fiber=fiber, parameters=[radius], targets=[target], method="bounded").success
system = CoupledModeSystem(betas=np.ones(2) / ureg.m, coupling=np.array([[0, 1], [1, 0]]) / ureg.m)
positions = np.array([0, np.pi / 2]) * ureg.m
assert np.isclose(system.propagate(initial=[1, 0], z=positions).powers[-1, 1].magnitude, 1)
transfer = system.transfer_matrix(z=positions)
assert np.isclose(abs(transfer.magnitude[-1, 1, 0]), 1)
root = solve_resonance(wavelength=fiber.wavelength, radii=[4.1] * ureg.um,
                       indices=fiber.index_list, guess=index, exterior="decaying")
assert abs(root.unwrap() - index) < 1e-8
assert estimate_bend(fiber=fiber, bend_radius=1 * ureg.cm, limit=20 * ureg.um, guess=index, samples=25).converged
for request in (
    lambda: system.propagate(initial=[1, 0], z=positions, method="DOP853"),
    lambda: fit_modes(fiber=fiber, parameters=[radius], targets=[target], method="L-BFGS-B"),
):
    try:
        request()
    except ImportError as error:
        assert "PyFiberModes[scipy]" in str(error)
    else:
        raise AssertionError("expected an optional SciPy dependency")
"""
