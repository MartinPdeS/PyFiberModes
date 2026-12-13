"""Accuracy, ownership, cutoff and concurrency checks for native spectral solves."""

import numpy as np
import pytest
from scipy.constants import c
from scipy.optimize import brentq
from scipy.special import j0, j1, k0, k1
from TypedUnit import ureg
from PyFiberModes import _solver, Experiment, HE11, LP01, LP11, TE01, load_fiber


def test_independent_lp_derivatives():
    """Compare beta derivatives with a polynomial fit to independent LP roots."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    core, cladding = [layer.refractive_index.magnitude for layer in fiber.layers]
    radius = fiber.first_layer.radius_out.to("meter").magnitude
    wavelength = fiber.wavelength.to("meter").magnitude
    omega = 2*np.pi*c/wavelength
    coordinates = np.arange(-3, 4)
    spacing = .005*omega
    propagation = []
    for frequency in omega + coordinates*spacing:
        def characteristic(index, *, size=frequency*radius/c):
            """Evaluate the scalar interface condition using SciPy Bessels."""
            u = size*np.sqrt(core**2-index**2)
            w = size*np.sqrt(index**2-cladding**2)
            return w*j0(u)*k1(w) - u*j1(u)*k0(w)

        index = brentq(characteristic, cladding+1e-12, core-1e-12, xtol=1e-15)
        propagation.append(index*frequency/c)
    coefficients = np.polynomial.polynomial.polyfit(coordinates, propagation, 6)
    factor = 2*np.pi*c/wavelength**2
    expected_group = coefficients[1]*c/spacing
    expected_dispersion = -1e6*factor*2*coefficients[2]/spacing**2
    expected_slope = 1e-3*factor**2*6*coefficients[3]/spacing**3
    assert abs(fiber.get_group_index(mode=LP01).magnitude-expected_group) < 1e-9
    assert abs(fiber.get_dispersion(mode=LP01).magnitude-expected_dispersion) < 1e-5
    assert abs(fiber.get_S_parameter(mode=LP01).magnitude-expected_slope) < 1e-5


@pytest.mark.parametrize("air", [False, True])
def test_sweep_workers(air):
    """Match scalar calls including predecessor bounds on a multilayer fiber."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm, add_air_layer=air)
    waves = np.array([1520, 1550, 1580])[::-1]*ureg.nm
    metrics = ["effective_index", "group_index", "group_velocity", "propagation_constant",
               "group_velocity_dispersion", "dispersion", "S_parameter", "phase_velocity", "normalized_beta"]
    modes = [LP01, LP11, HE11]
    serial = fiber.sweep(parameters=waves, modes=modes, metrics=metrics)
    parallel = fiber.sweep(parameters=waves, modes=modes, metrics=metrics, workers=4)
    np.testing.assert_array_equal(serial.status, parallel.status)
    for name in metrics:
        np.testing.assert_array_equal(serial[name].magnitude, parallel[name].magnitude)
        for column, mode in enumerate(modes):
            if serial.status[1, column] == "converged":
                expected = getattr(fiber, "get_" + name)(mode=mode).magnitude
                np.testing.assert_allclose(serial[name][1, column].magnitude, expected, rtol=2e-14, atol=0)
    if not air:
        assert np.all(parallel.status[:, 1] == "below_cutoff")
        assert np.isnan(parallel["dispersion"][:, 1].magnitude).all()


def test_experiment_material_grid():
    """Compare scaled catalog derivatives and index sorting across worker counts."""
    scan = Experiment(fiber="SMF28", wavelength=[850, 1550]*ureg.nm, radius_scale=[.95, 1.],
                      modes=[TE01, LP01], tracking="index")
    metrics = ("effective_index", "dispersion", "group_index", "material_dispersion", "waveguide_dispersion")
    serial = scan.compute(metrics=metrics)
    parallel = scan.compute(metrics=metrics, workers=3)
    for name in metrics:
        np.testing.assert_array_equal(serial[name].magnitude, parallel[name].magnitude)
    for name in ("assigned_mode", "status", "iterations", "residual", "error_estimate"):
        np.testing.assert_array_equal(getattr(serial, name), getattr(parallel, name))
    assert np.all(parallel.assigned_mode[:, :, 0] == "LP01")
    assert np.all(parallel.status[:, 1, 1] == "below_cutoff")
    assert parallel["dispersion"][1, 1, 0].magnitude == pytest.approx(18.713059, abs=1e-5)
    assert parallel["material_dispersion"][1, 1, 0].magnitude == pytest.approx(22.082709, abs=1e-5)


def test_native_grid_inputs():
    """Copy strided and read-only input in logical order and own returned arrays."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm)
    waves = np.linspace(1.3e-6, 1.6e-6, 5)[::-2]
    waves.flags.writeable = False
    options = dict(fibers=[fiber._snapshot()],
                   scales=[1.], modes=[LP01], metrics=["effective_index"],
                   tolerance=1e-8, budget=100, spacing=1e-6)
    values = _solver.sweep(**options, wavelengths=waves, workers=2)["effective_index"]
    assert values.flags.owndata and values.dtype == np.float64 and values.shape == (1, 3, 1)
    np.testing.assert_array_equal(values, _solver.sweep(**options, wavelengths=waves.copy())["effective_index"])
    for bad in ([], [0.], [np.nan], [np.inf]):
        with pytest.raises(ValueError):
            _solver.sweep(**options, wavelengths=bad)
    for bad in (np.ones((2, 2)), ["bad"]):
        with pytest.raises(TypeError):
            _solver.sweep(**options, wavelengths=bad)
    with pytest.raises(ValueError):
        _solver.sweep(**options, wavelengths=waves, workers=0)


def test_cutoff_inside_stencil():
    """Preserve the central root when only a neighboring stencil point is lost."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm)
    cutoff = fiber.get_mode_cutoff_wavelength(mode=LP11)
    result = fiber.sweep(parameters=cutoff*np.array([.9995, 1.01]), modes=[LP11],
                         metrics=["effective_index", "dispersion"], workers=2)
    assert np.isfinite(result["effective_index"][0, 0].magnitude)
    assert result.status[:, 0].tolist() == ["metric_failed", "below_cutoff"]
    assert np.isnan(result["dispersion"].magnitude).all()


def test_auto_discovery_and_repeated_coordinates():
    """Preserve first appearance and repeated coordinates across native workers."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm)
    wavelengths = np.array([1550., 850., 1550.])*ureg.nm
    discovered = fiber.sweep(parameters=wavelengths, workers=4, max_nu=1, max_m=1)
    assert discovered.modes == (LP01, LP11)
    assert discovered.status[:, 1].tolist() == ["below_cutoff", "converged", "below_cutoff"]
    assert discovered["effective_index"][0, 0] == discovered["effective_index"][2, 0]
    assert discovered.parameters.units == ureg.nm
    with pytest.raises(ValueError, match="workers"):
        fiber.sweep(parameters=wavelengths, workers=0)
