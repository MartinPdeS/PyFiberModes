"""Cross-check native geometry, design, radial modes and propagation."""

from copy import deepcopy
import pickle
from unittest.mock import patch
import numpy as np
import pytest
from scipy.linalg import eigh_tridiagonal, expm
from scipy.optimize import linear_sum_assignment
from TypedUnit import ureg
from PyFiberModes import LP01, _radial, _solver, load_fiber, optimization
from PyFiberModes.propagation import CoupledModeSystem


def test_native_geometry_ownership():
    """Layer views share boundaries while snapshots and copies stay independent."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    assert isinstance(LP01, _solver.Mode)
    assert pickle.loads(pickle.dumps(LP01)) == LP01
    original = deepcopy(fiber)
    snapshot = fiber._engine
    before = snapshot.solve(mode=LP01).value
    core, cladding = fiber.layers
    core.radius_out = 4800 * ureg.nm
    assert cladding.radius_in.to("um").magnitude == pytest.approx(4.8)
    assert original.layers[0].radius_out != core.radius_out
    assert snapshot.solve(mode=LP01).value == before
    assert fiber.get_effective_index(mode=LP01).magnitude != pytest.approx(before)


def test_native_objective_evaluations():
    """Built-in radius fits only call Python to verify the final candidate."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    parameter = optimization.DesignParameter.layer_radius(layer=0, bounds=(3 * ureg.um, 5000 * ureg.nm))
    target = optimization.ModalTarget(
        mode=LP01, metric="effective_index", value=fiber.get_effective_index(mode=LP01),
        tolerance=1e-6 * ureg.dimensionless,
    )
    evaluate = optimization._ModalObjective.__call__
    with patch.object(optimization, "deepcopy", wraps=deepcopy) as copies, patch.object(
        optimization._ModalObjective, "__call__", autospec=True, side_effect=evaluate
    ) as calls:
        result = optimization.fit_modes(
            fiber=fiber, parameters=[parameter], targets=[target], method="bounded", options={"xatol": 1e-7}
        )
    assert result.success and result.evaluations > 5
    assert calls.call_count == 1 and copies.call_count == 2
    assert result.fiber.get_effective_index(mode=LP01).magnitude == pytest.approx(target.value.magnitude, abs=1e-9)


@pytest.mark.parametrize("samples,order,radial", [(64, 0, 1), (255, 1, 2), (512, 2, 1)])
def test_radial_reference(samples, order, radial):
    """Compare the selected eigenvalue and cylindrical field with LAPACK."""
    centers = np.arange(samples) + 0.5
    inputs = dict(
        index=(1.44 + 0.02 * np.exp(-(centers / samples * 4)**2)) * ureg.dimensionless,
        wavelength=1550 * ureg.nm, spacing=20 * ureg.um / samples, order=order,
    )
    diagonal, upper = _radial.assemble(**inputs)
    rank = samples - radial
    values, vectors = eigh_tridiagonal(diagonal, upper, select="i", select_range=(rank, rank))
    reference = vectors[:, 0] / np.sqrt(centers)
    reference /= reference[np.argmax(abs(reference))]
    value, residual, field = _radial.assemble(**inputs, radial=radial)
    assert value == pytest.approx(values[0], rel=1e-12)
    assert residual < 1e-10 * max(abs(diagonal))
    np.testing.assert_allclose(field, reference, atol=1e-9)


@pytest.mark.parametrize("varying", [False, True])
def test_complex_propagation_reference(varying):
    """Check asymmetric coupling and large carrier phase against a matrix exponential."""
    offsets = np.array([0., 4., -3.])
    coupling = np.array([[0, 2j, 1], [1, -0.5j, 2], [-1, 0.5, 0]]) / ureg.m
    carrier = 6e6
    system = CoupledModeSystem(betas=(offsets + carrier) / ureg.m, coupling=(lambda position: coupling) if varying else coupling)
    positions = np.array([0., 0.015, 0.13, 0.27])
    initial = np.array([1., 0.5j, -0.25])
    result = system.propagate(initial=initial, z=positions * ureg.m, rtol=1e-11, atol=1e-13)
    generator = np.diag(offsets) + coupling.magnitude
    expected = [np.exp(-1j * carrier * z) * (expm(-1j * z * generator) @ initial) for z in positions]
    np.testing.assert_allclose(result.amplitudes.magnitude, expected, rtol=1e-9, atol=1e-10)


def test_joint_interface_update():
    """Moving both interfaces outward may cross the old cladding boundary."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm, add_air_layer=True)
    old_radius = fiber.layers[1].radius_out
    parameters = [
        optimization.DesignParameter.layer_radius(layer=layer, bounds=(factor * old_radius,) * 2)
        for layer, factor in enumerate((1.1, 1.2))
    ]
    result = optimization.optimize_fiber(
        fiber=fiber, parameters=parameters, objective=lambda candidate: 0.0,
    )
    assert result.success
    assert result.fiber.layers[1].radius_in == 1.1 * old_radius
    assert result.fiber.layers[1].radius_out == 1.2 * old_radius
    assert fiber.layers[1].radius_out == old_radius


@pytest.mark.parametrize("size", [0, 1, 2, 5, 16, 41])
def test_overlap_assignment(size):
    """Match the optimal total overlap for strided, complex and tied scores."""
    generator = np.random.default_rng(42)
    values = generator.normal(size=(size, size)) + 1j * generator.normal(size=(size, size))
    for matrix in (values[::-1, ::-1], np.round(abs(values)), np.zeros_like(values)):
        matrix.flags.writeable = False
        order = _solver.assign_modes(overlaps=matrix)
        rows, reference = linear_sum_assignment(-abs(matrix))
        np.testing.assert_array_equal(np.sort(order), rows)
        np.testing.assert_allclose(abs(matrix[rows, order]).sum(), abs(matrix[rows, reference]).sum(), rtol=1e-13)
        if not matrix.any():
            np.testing.assert_array_equal(order, rows)


def test_invalid_assignment():
    """Reject malformed or nonfinite overlaps before matching."""
    for matrix in (np.zeros(2), np.ones((3, 2)), np.array([[np.inf]]), np.array([[np.nan]])):
        with pytest.raises(ValueError):
            _solver.assign_modes(overlaps=matrix)
    with pytest.raises(TypeError):
        _solver.assign_modes(overlaps=np.array([["a"]]))
