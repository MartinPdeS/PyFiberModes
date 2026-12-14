"""Regression tests for length validation outside the main Fiber constructor."""

from dataclasses import replace
from unittest.mock import Mock
import numpy as np
import pint
import pytest
from TypedUnit import ureg
from PyFiberModes import CoupledModeSystem, Experiment, FiberFactory, GradedIndex, LP01, load_fiber, solve_profile
from PyFiberModes import loader
from PyFiberModes.analysis import _sweep
from PyFiberModes.studio import Session


@pytest.fixture
def fiber():
    """Return a two-layer fiber at a known vacuum wavelength."""
    return load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)


@pytest.mark.parametrize("value,error", [(1.55e-6, TypeError), (2 * ureg.s, pint.DimensionalityError)])
def test_solver_and_loader_wavelengths(fiber, value, error):
    """Require lengths even for fixed indices and the fundamental zero cutoff."""
    with pytest.raises(error):
        fiber.update_wavelength(wavelength=value)
    with pytest.raises(error):
        loader.calculate_layer_index(layer={"index": 1.45}, wavelength=value)
    with pytest.raises(error):
        loader.process_layers(layers={}, wavelength=value)
    with pytest.raises(error):
        loader.load_fiber_as_dict(fiber_name="SMF28", wavelength=value)
    with pytest.raises(error):
        fiber._snapshot(wavelength=value)
    with pytest.raises(error):
        _sweep(fiber=fiber, wavelengths=value, modes=[LP01], metrics=["effective_index"], workers=1)
    factory = FiberFactory(wavelength=fiber.wavelength)
    with pytest.raises(error):
        factory.wavelength = value
    assert factory.wavelength == fiber.wavelength


@pytest.mark.parametrize("value,error", [(0., TypeError), (np.inf, TypeError), (2 * ureg.s, pint.DimensionalityError)])
def test_lengths_before_callbacks(fiber, value, error):
    """Reject invalid inputs before sampling or selecting a solver branch."""
    with pytest.raises(error):
        GradedIndex(alpha=2, radius=value, core_index=1.46 * ureg.dimensionless, cladding_index=1.44 * ureg.dimensionless)
    with pytest.raises(error):
        Experiment(fiber=fiber, wavelength=fiber.wavelength, limit=value, modes=[LP01])
    with pytest.raises(error):
        fiber.solve(mode=LP01, limit=value)
    profile = Mock()
    for wavelength, limit in ((value, 12 * ureg.um), (fiber.wavelength, value)):
        with pytest.raises(error):
            solve_profile(profile=profile, wavelength=wavelength, mode=LP01, limit=limit)
    profile.assert_not_called()
    with pytest.raises(error):
        fiber.get_radial_field(mode=LP01, radius=value)
    with pytest.raises(error):
        fiber.get_radial_fields(mode=LP01, radius=value)


def test_solver_unit_equivalence(fiber):
    """Compare wavelength and radius conversions at the numerical boundary."""
    index = fiber.get_effective_index(mode=LP01)
    fiber.wavelength = 1.55 * ureg.um
    assert fiber.get_effective_index(mode=LP01).magnitude == pytest.approx(index.magnitude, abs=1e-12)
    radii = np.array([0, 3, 5])
    first, _ = fiber.get_radial_fields(mode=LP01, radius=radii * ureg.um)
    second, _ = fiber.get_radial_fields(mode=LP01, radius=radii * 1000 * ureg.nm)
    np.testing.assert_allclose(first.rho.magnitude, second.rho.magnitude)


@pytest.mark.parametrize("method", ["RK45", "DOP853"])
def test_propagation_steps(method):
    """Convert both solver step options to meters for native and external methods."""
    system = CoupledModeSystem(betas=np.ones(1) / ureg.m, coupling=lambda z: np.zeros((1, 1)) / ureg.m)
    positions = np.array([0, 1]) * ureg.cm
    for name in ("first_step", "max_step"):
        with pytest.raises(TypeError, match=name):
            system.propagate(initial=[1], z=positions, method=method, **{name: 0.001})
        with pytest.raises(pint.DimensionalityError):
            system.propagate(initial=[1], z=positions, method=method, **{name: 1 * ureg.second})
    result = system.propagate(initial=[1], z=positions, method=method, first_step=100 * ureg.um, max_step=1 * ureg.mm)
    assert result.amplitudes[-1, 0].magnitude == pytest.approx(np.exp(-0.01j))
    with pytest.raises(TypeError):
        replace(result, z=np.array([0, 1]))


def test_studio_serialization():
    """Keep JSON display units separate from Python model quantities."""
    with pytest.raises(TypeError):
        Session(wavelength=1550)
    with pytest.raises(TypeError):
        Session(wavelength=1550 * ureg.nm, layers=[(4.1, 1.45), (None, 1.44)])
    session = Session(wavelength=1.55 * ureg.um, layers=[(4100 * ureg.nm, 1.45), (None, 1.44)])
    data = session.to_dict()
    assert data["wavelength_nm"] == pytest.approx(1550)
    assert data["layers"][0][0] == pytest.approx(4.1)
    restored = Session.from_dict(data=data)
    assert restored.build(wavelength=restored.wavelength).radius.to("nm").magnitude == pytest.approx(4100)


def test_frequency_and_wavelength_conversion(fiber):
    """Recover the guided propagation constant at the original optical frequency."""
    frequency = 2 * np.pi * 299792458 / fiber.wavelength.to("meter").magnitude
    with pytest.raises(TypeError, match="omega"):
        fiber.get_propagation_constant_from_omega(omega=frequency, mode=LP01)
    beta = fiber.get_propagation_constant_from_omega(omega=frequency * ureg.radian / ureg.s, mode=LP01)
    assert beta.magnitude == pytest.approx(fiber.get_propagation_constant(mode=LP01).magnitude, rel=1e-8)
    wave = fiber.get_wavelength_from_V0(normalized_frequency=fiber.V_number)
    assert wave.magnitude == pytest.approx(fiber.wavelength.magnitude, rel=1e-13)
