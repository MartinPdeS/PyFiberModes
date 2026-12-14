"""Regression tests for the typed solver and service architecture."""
from PyFiberModes.units import ureg

import numpy as np
import pytest

from PyFiberModes import HE11, LP01
from PyFiberModes.coordinates import CylindricalCoordinates
from PyFiberModes.exceptions import ConvergenceError, ValidationError
from PyFiberModes.fiber import load_fiber
from PyFiberModes.models import LayerSpec, SolverSettings
from PyFiberModes.solver.protocols import EffectiveIndexSolver
from PyFiberModes.solver.results import SolverResult


def test_field_uses_the_canonical_coordinate_model():
    """Ensure the field module does not define a second coordinate class."""
    from PyFiberModes import field

    assert field.CylindricalCoordinates is CylindricalCoordinates


def test_validated_immutable_models():
    """Reject nonphysical input and prevent configuration mutation."""
    layer = LayerSpec(name="core", radius=4.1e-6 * ureg.meter, refractive_index=1.45 * ureg.dimensionless)
    assert layer.refractive_index == 1.45
    with pytest.raises(ValidationError):
        LayerSpec(name="core", radius=-1 * ureg.meter, refractive_index=1.45 * ureg.dimensionless)
    with pytest.raises(ValidationError):
        SolverSettings(tolerance=0)
    with pytest.raises(Exception):
        layer.radius = 5e-6


def test_solver_result_has_explicit_failure_semantics():
    """Expose failures without relying on a NaN sentinel."""
    failed = SolverResult[float](value=None, converged=False, message="not guided")
    with pytest.raises(ConvergenceError, match="not guided"):
        failed.unwrap()


def test_solver_protocol_is_structural():
    """Allow third-party solvers without inheritance coupling."""
    class Solver:
        def solve(self, *, mode, delta_neff):
            """Return a deterministic test solution."""
            return 1.4

    assert isinstance(Solver(), EffectiveIndexSolver)


def test_modal_service_cache_tracks_geometry():
    """Only the current snapshot can supply cached modal results."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    engine = fiber._engine
    original = fiber.get_effective_index(mode=LP01)
    assert original == fiber.get_effective_index(mode=LP01)
    assert fiber.analysis.cache_size == 1
    fiber.layers[0].refractive_index += 1e-4
    assert fiber.analysis.cache_size == 0
    assert fiber.get_effective_index(mode=LP01) > original
    assert engine.solve(mode=LP01).value == original.magnitude
    assert fiber._engine is not engine


def test_vectorized_index_profile_matches_scalar_lookup():
    """Evaluate a complete radial profile without a Python radius loop."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)
    radii = np.array([0.0, fiber.first_layer.radius_out.magnitude / 2, 2 * fiber.radius.magnitude]) * ureg.meter
    profile = fiber.get_index_profile(radius=radii)
    expected = np.array([fiber.get_index_at_radius(radius=radius).magnitude for radius in radii]) * ureg.dimensionless
    assert np.array_equal(profile.magnitude, expected.magnitude)


def test_structured_solve_result_and_scalar_value_agree():
    """Keep the float convenience API consistent with solver diagnostics."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)
    result = fiber.solve_effective_index(mode=LP01)
    assert result.converged
    assert result.value == pytest.approx(fiber.get_effective_index(mode=LP01))

def test_field_reuses_modal_solution_until_geometry_changes():
    """Solve once per geometry and refresh all sampled fields after a layer edit."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nanometer)
    field = fiber.get_mode_field(mode=HE11, limit=12 * ureg.micrometer, n_point=11)
    original = field.get_components(components=("Ex",))["Ex"].magnitude
    assert fiber.analysis.cache_size == 1
    fiber.layers[0].refractive_index += 1e-4
    assert fiber.analysis.cache_size == 0
    updated = field.get_components(components=("Ex",))["Ex"].magnitude
    assert fiber.analysis.cache_size == 1

    reference = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nanometer)
    reference.layers[0].refractive_index += 1e-4
    expected = reference.get_mode_field(mode=HE11, limit=12 * ureg.micrometer, n_point=11)
    assert not np.array_equal(original, updated)
    np.testing.assert_array_equal(updated, expected.get_components(components=("Ex",))["Ex"].magnitude)
