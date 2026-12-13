"""Numerical and API checks for native root-finding and inverse design."""

import numpy as np
import pytest
from scipy.optimize import brentq
from TypedUnit import ureg
from PyFiberModes import _solver, load_fiber, LP01, LP11, TE01, TM01, HE11, EH11
from PyFiberModes.optimization import DesignParameter, ModalTarget, fit_modes
from PyFiberModes.resonances import solve_resonance


@pytest.mark.parametrize("function", [lambda x: np.cos(x)-x, lambda x: x**7-.01, lambda x: np.exp(5*x)-20])
def test_brent_reference(function):
    """Check reversed brackets and nonlinear residuals against SciPy."""
    root = _solver.brent(function=function, a=2, b=0, tolerance=1e-14)
    assert root.status == "converged"
    assert abs(root.value-brentq(function, 0, 2, xtol=1e-14)) <= 2e-14
    assert root.residual == abs(function(root.value))


def test_root_diagnostics():
    """Distinguish exact endpoints, failed evaluations and exhausted budgets."""
    endpoint = _solver.brent(function=lambda x: x, a=0, b=1)
    assert endpoint.value == endpoint.iterations == endpoint.error == 0
    assert _solver.brent(function=lambda x: x*x+1, a=-1, b=1).status == "no_bracket"
    assert _solver.brent(function=lambda x: np.nan, a=0, b=1).status == "failed"
    limited = _solver.brent(function=lambda x: x*x-2, a=0, b=2, budget=1)
    assert limited.status == "iteration_limit" and np.isnan(limited.value)
    with pytest.raises(ValueError):
        _solver.brent(function=lambda x: x, a=0, b=1, tolerance=0)


@pytest.mark.parametrize("method", ["Nelder-Mead", "differential_evolution"])
def test_native_search(method):
    """Check bounded iterates, repeatability and evaluation accounting."""
    calls = []

    def loss(point):
        """Track all points received by a Python objective."""
        calls.append(point)
        return (point[0]-.21)**2 + (point[1]-.76)**2

    options = dict(objective=loss, method=method, tolerance=[1e-9]*2, iterations=250, seed=7)
    result = _solver.minimize(**options)
    point, value, success, evaluations = result
    assert success and value < 1e-16
    assert evaluations == len(calls)
    assert np.all((np.asarray(calls) >= 0) & (np.asarray(calls) <= 1))
    assert _solver.minimize(**options) == result


def test_bounded():
    """Include endpoints and report unproductive searches as failures."""
    options = dict(method="bounded", tolerance=[1e-9], iterations=100)
    assert _solver.minimize(objective=lambda x: -x[0], **options)[:3] == ([1.], -1., True)
    assert not _solver.minimize(objective=lambda x: np.nan, **options)[2]


def test_bounded_fit():
    """Recover a known core radius with mixed input length units."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm)
    target = ModalTarget(mode=LP01, metric="effective_index", value=fiber.get_effective_index(mode=LP01),
                         tolerance=1e-6*ureg.dimensionless)
    parameter = DesignParameter.layer_radius(layer=0, bounds=(3*ureg.um, 5000*ureg.nm))
    fit = fit_modes(fiber=fiber, parameters=[parameter], targets=[target], method="bounded")
    assert fit.success
    assert fit.parameters[parameter.name].to("um").magnitude == pytest.approx(4.1, abs=1e-6)


@pytest.mark.parametrize("mode", [TE01, TM01, LP11])
def test_cladding_root(mode):
    """Cross-check against the independent complex boundary matching system."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm, add_air_layer=True)
    reference = solve_resonance(
        wavelength=fiber.wavelength, radii=[4.1, 62.5]*ureg.um,
        indices=np.array([layer.refractive_index.magnitude for layer in fiber.layers])*ureg.dimensionless,
        guess=1.4439682*ureg.dimensionless, tolerance=1e-13, family=mode.family, order=mode.nu, exterior="decaying",
    )
    assert reference.converged and reference.residual < 1e-8
    assert abs(fiber.get_effective_index(mode=mode).magnitude-reference.value.magnitude) < 1e-11


@pytest.mark.parametrize("mode", [TE01, TM01, LP01, LP11, HE11, EH11])
def test_interfaces(mode):
    """Verify scalar or tangential field continuity on both interfaces."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550*ureg.nm, add_air_layer=True)
    radii = np.array([4.1, 62.5])[:, None]*[1-1e-10, 1+1e-10]
    electric, magnetic = fiber.get_radial_fields(mode=mode, radius=radii*ureg.um)
    components = [electric.rho] if mode.family == "LP" else [electric.phi, electric.z, magnetic.phi, magnetic.z]
    for component in components:
        values = component.magnitude
        assert np.isfinite(values).all()
        np.testing.assert_allclose(values[:, 0], values[:, 1], atol=1e-7*np.max(abs(values)), rtol=0)


def test_complex_overlap_rows():
    """Preserve conjugation, row order and alignment on sliced complex input."""
    left = (np.arange(24).reshape(4, 6)+2j)[::-2, ::-1]
    left.flags.writeable = False
    right = (np.arange(18).reshape(3, 6)-3j)[:, ::-1]
    weights = np.array([1+2j, 2, -3j])
    products = _solver.products(left=left, right=right, weights=weights, normalized=True)
    expected = (left.conj()*np.tile(weights, 2)) @ right.T
    expected /= np.outer(np.linalg.norm(left, axis=1), np.linalg.norm(right, axis=1))
    np.testing.assert_allclose(products, expected, rtol=2e-14)
    assert products.flags.owndata
    assert _solver.products(left=left[:0], right=right).shape == (0, 3)
    with pytest.raises(ValueError):
        _solver.products(left=left, right=right[:, :5])
    with pytest.raises(ValueError):
        _solver.products(left=left, right=right, weights=np.ones(4))
    with pytest.raises(TypeError):
        _solver.products(left=left.astype(object), right=right)


def test_native_field_lifetime():
    """The native grid retains all samples after temporary inputs disappear."""
    grid = _solver.FieldGrid(
        profile=_solver.Profile(
            fiber=_solver.Fiber(radii=[4e-6], indices=[1.45, 1.444], wavelength=1.55e-6, admittance=.00265),
            mode=_solver.Mode("LP", 0, 1), index=1.447, limit=10e-6, side=51,
        ),
        phi=0., theta=0., amplitude=1.,
    )
    electric = grid.component("Ex")
    assert electric.shape == (51, 51)
    assert grid.overlap(grid, True) == pytest.approx(1)
    del grid
    assert electric.flags.owndata and np.isfinite(electric).all()
