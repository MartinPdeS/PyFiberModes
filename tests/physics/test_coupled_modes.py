"""Analytical lossless coupled-mode evolution."""

import numpy as np
import pytest
from PyFiberModes import CoupledModeSystem
from PyFiberModes.units import ureg


def test_lossless_coupled_mode_propagation_conserves_power():
    z = np.linspace(0, 5, 100)
    result = CoupledModeSystem(betas=np.array([0, 0]) / ureg.meter, coupling=np.array([[0, 0.2], [0.2, 0]]) / ureg.meter).propagate(initial=[1, 0], z=z * ureg.meter)
    assert result.amplitudes.shape == (100, 2)
    assert np.allclose(result.powers.sum(axis=1), 1, atol=1e-6)


@pytest.mark.parametrize("start, stop", [(2.0, 6.0), (6.0, 2.0)])
@pytest.mark.parametrize("varying", [False, True])
def test_phase_matched_mode_exchange(start, stop, varying):
    """Recover signed quadrature amplitudes for both propagation directions."""
    positions = np.linspace(start, stop, 13) * ureg.centimeter
    matrix = np.array([[0, 1], [1, 0]]) / ureg.centimeter

    def coupling(position):
        """Increase coupling linearly with displacement from launch."""
        return matrix * (1 + (position.to("centimeter").magnitude - start) / 10)

    system = CoupledModeSystem(betas=np.zeros(2) / ureg.meter, coupling=coupling if varying else matrix)
    result = system.propagate(initial=[1, 0], z=positions)
    displacement = positions.magnitude - start
    phase = displacement + displacement**2 / 20 if varying else displacement
    expected = np.column_stack((np.cos(phase), -1j * np.sin(phase)))
    np.testing.assert_allclose(result.amplitudes.magnitude, expected, atol=3e-8, rtol=0)
