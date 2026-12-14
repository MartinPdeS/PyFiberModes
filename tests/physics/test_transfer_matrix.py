"""Complex transfer operators and independent simultaneous launches."""

import numpy as np
import pytest
from pint import DimensionalityError
from scipy.linalg import expm
from TypedUnit import ureg
from PyFiberModes import CoupledModeSystem
from PyFiberModes.propagation import propagate_sections


@pytest.mark.parametrize("count", [17, 65, 257])
@pytest.mark.parametrize("direction", [-1, 1])
def test_absolute_phase_and_orientation(count, direction):
    """Compare every complex entry against independent matrix exponentials."""
    carrier = 5_850_000
    offsets = np.array([3, -5, 2])
    coupling = np.array([[1, 2j, 1-3j], [-2j, 0, -4], [1+3j, -4, 2]])
    system = CoupledModeSystem(betas=(carrier + offsets) / ureg.m, coupling=coupling / ureg.m)
    positions = 0.125 + direction * np.linspace(0, 0.5, count)**2
    expected = np.array([
        np.exp(-1j * carrier * distance) * expm(-1j * distance * (np.diag(offsets) + coupling))
        for distance in positions - positions[0]
    ])
    grid = positions * ureg.m
    transfer = system.transfer_matrix(z=grid)
    assert transfer.dimensionless
    np.testing.assert_allclose(transfer.magnitude, expected, rtol=0, atol=2e-13)
    launches = np.array([[1, 2j, 0], [1j, 0, -3]])[:, ::-1]
    result = system.propagate_many(initial=launches, z=grid.to("cm"))
    assert result.amplitudes.shape == (count, 2, 3)
    assert result.power_drift.shape == (count, 2)
    np.testing.assert_allclose(result.power_drift.magnitude, 0, atol=1e-13)
    # Converting centimeters back to meters can shift the optical phase by a few ulps of beta*z.
    np.testing.assert_allclose(result.amplitudes.magnitude,
                               (expected @ launches.T).swapaxes(1, 2), rtol=0, atol=2e-9)
    single = system.propagate(initial=launches[0], z=grid)
    np.testing.assert_allclose(single.amplitudes.magnitude, expected @ launches[0], rtol=0, atol=2e-13)


@pytest.mark.parametrize("varying", [False, True])
def test_loss_and_sections(varying):
    """Retain attenuation and the launch axis across section boundaries."""
    loss = np.diag([-0.5j, -1j]) / ureg.m
    system = CoupledModeSystem(betas=np.zeros(2) / ureg.m, coupling=(lambda position: loss) if varying else loss)
    grid = [0, 10, 100] * ureg.cm
    result = propagate_sections(systems=[system, system], boundaries=grid, initial=[[50, 100]] * ureg.percent)
    expected = np.exp(-np.outer([0, 0.1, 1], [0.5, 1]))
    assert result.amplitudes.shape == (3, 1, 2)
    np.testing.assert_allclose(result.amplitudes.magnitude[:, 0], expected * [0.5, 1], rtol=2e-8)
    np.testing.assert_allclose(system.transfer_matrix(z=grid).magnitude, [np.diag(row) for row in expected], rtol=2e-8)


@pytest.mark.parametrize("invalid", [[], [1, 2], [[1]], [[0, np.inf]], np.empty((0, 2)), [[[1, 2]]]])
def test_batch_launch_validation(invalid):
    """Reject invalid launch shapes and values before evolution."""
    system = CoupledModeSystem(betas=np.ones(2) / ureg.m, coupling=np.eye(2) / ureg.m)
    with pytest.raises(ValueError, match="initial"):
        system.propagate_many(initial=invalid, z=[0, 1] * ureg.m)


def test_large_batch_repeated_eigenvalues():
    """Exercise multiple temporary blocks with a degenerate generator."""
    system = CoupledModeSystem(betas=np.ones(16) / ureg.m, coupling=np.zeros((16, 16)) / ureg.m)
    positions = np.linspace(0, 1, 1031)
    result = system.transfer_matrix(z=positions * ureg.m)
    expected = np.exp(-1j * positions[:, None, None]) * np.eye(16)
    np.testing.assert_allclose(result.magnitude, expected, rtol=0, atol=1e-14)


def test_launch_units():
    """Reject physical units and convert a scaled dimensionless launch."""
    system = CoupledModeSystem(betas=np.zeros(1) / ureg.m, coupling=np.zeros((1, 1)) / ureg.m)
    grid = [0, 1] * ureg.m
    result = system.propagate(initial=[50] * ureg.percent, z=grid)
    np.testing.assert_allclose(result.powers.magnitude, 0.25)
    with pytest.raises(DimensionalityError):
        system.propagate_many(initial=[[1]] * ureg.watt, z=grid)
