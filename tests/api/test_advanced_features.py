from dataclasses import dataclass

import numpy as np
import pytest
from PyFiberModes.units import ureg

from PyFiberModes import (
    ConvergenceError,
    Family,
    Mode,
    ValidationError,
)
from PyFiberModes.analysis import candidate_modes, find_modes, sweep_modes
from PyFiberModes.optimization import DesignParameter, optimize_fiber
from PyFiberModes.propagation import CoupledModeSystem, coupling_matrix, overlap


@dataclass
class FakeLayer:
    refractive_index: float
    radius_in: float = 0.0
    radius_out: float = 1.0


class FakeFiber:
    def __init__(self):
        self.wavelength = 1.0
        self.layers = [FakeLayer(2.0), FakeLayer(1.0, 1.0, np.inf)]

    @property
    def last_layer(self):
        return self.layers[-1]

    @property
    def maximum_index(self):
        return max(layer.refractive_index for layer in self.layers)

    def update_wavelength(self, wavelength):
        self.wavelength = wavelength.to("meter").magnitude

    def get_effective_index(self, mode):
        return 1.5 + 0.01 * mode.nu - 0.1 * self.wavelength

    def get_propagation_constant(self, mode):
        return 2 * np.pi * self.get_effective_index(mode=mode) / self.wavelength


def test_mode_sweep_is_structured_and_restores_fiber():
    fiber = FakeFiber()
    mode = Mode(family="LP", nu=0, m=1)
    result = sweep_modes(fiber=fiber, parameters=[1.0, 2.0] * ureg.meter, modes=[mode])
    assert result["effective_index"].shape == (2, 1)
    assert result.for_mode(mode=mode)["effective_index"][0] == pytest.approx(1.4)
    assert fiber.wavelength == 1.0


def test_candidate_modes_obey_family_rules():
    modes = candidate_modes(families=("LP", "HE", "TE"), max_nu=2, max_m=2)
    assert Mode(family="LP", nu=0, m=1) in modes
    assert Mode(family="HE", nu=0, m=1) not in modes
    assert {mode.nu for mode in modes if mode.family == "TE"} == {0}


def test_mode_accepts_family_enum_and_validates_orders():
    assert Mode(family=Family.LP, nu=0, m=1) == Mode(family="LP", nu=0, m=1)
    with pytest.raises(ValidationError, match="unknown mode family"):
        Mode(family="invalid", nu=0, m=1)
    with pytest.raises(ValidationError, match="nu must"):
        Mode(family="LP", nu=-1, m=1)
    with pytest.raises(ValidationError, match="m must"):
        Mode(family="LP", nu=0, m=0)


def test_find_modes_filters_unguided_and_failed_candidates():
    fiber = FakeFiber()

    def effective_index(mode):
        if mode.m == 2:
            raise ConvergenceError("solver failed")
        return 1.2 if mode.nu == 0 else 0.9

    fiber.get_effective_index = effective_index
    assert find_modes(fiber=fiber, max_nu=1, max_m=2) == (Mode(family="LP", nu=0, m=1),)


def test_candidate_mode_bounds_are_validated():
    with pytest.raises(ValidationError, match="max_nu"):
        candidate_modes(max_nu=-1)
    with pytest.raises(ValidationError, match="max_nu"):
        candidate_modes(max_m=0)


def test_sweep_validates_parameters_and_custom_setter_is_non_mutating():
    fiber = FakeFiber()
    with pytest.raises(ValueError, match="non-empty"):
        sweep_modes(fiber=fiber, parameters=[], modes=[])
    with pytest.raises(ValueError, match="setter"):
        sweep_modes(fiber=fiber, parameters=[1], modes=[], parameter_name="core_index")

    result = sweep_modes(
        fiber=fiber,
        parameters=[1.7, 1.8],
        modes=[Mode(family="LP", nu=0, m=1)],
        parameter_name="core_index",
        setter=lambda candidate, value: setattr(candidate.layers[0], "refractive_index", value),
        metrics=("effective_index",),
    )
    assert len(result.as_records()) == 2
    assert fiber.layers[0].refractive_index == 2.0


def test_inverse_design_does_not_mutate_source():
    fiber = FakeFiber()
    parameter = DesignParameter.layer_index(layer=0, bounds=(1.1 * ureg.dimensionless, 2.0 * ureg.dimensionless))
    result = optimize_fiber(
        fiber=fiber,
        parameters=[parameter],
        objective=lambda candidate: (candidate.layers[0].refractive_index - 1.4) ** 2,
        method="L-BFGS-B",
    )
    assert result.parameters[parameter.name] == pytest.approx(1.4, abs=1e-4)
    assert fiber.layers[0].refractive_index == 2.0


def test_design_parameter_radius_updates_both_interfaces():
    fiber = FakeFiber()
    parameter = DesignParameter.layer_radius(layer=0, bounds=(0.5 * ureg.meter, 1.5 * ureg.meter))
    parameter.setter(fiber, 1.25 * ureg.meter)
    assert fiber.layers[0].radius_out == 1.25 * ureg.meter
    assert fiber.layers[1].radius_in == 1.25 * ureg.meter


def test_inverse_design_validates_parameters_and_enforces_constraint():
    fiber = FakeFiber()
    with pytest.raises(ValueError, match="at least one"):
        optimize_fiber(fiber=fiber, parameters=[], objective=lambda candidate: 0)
    parameter = DesignParameter.layer_index(layer=0, bounds=(1.1 * ureg.dimensionless, 2.0 * ureg.dimensionless))
    result = optimize_fiber(
        fiber=fiber,
        parameters=[parameter],
        objective=lambda candidate: (candidate.layers[0].refractive_index - 1.2) ** 2,
        constraints=(lambda candidate: candidate.layers[0].refractive_index - 1.6,),
        method="L-BFGS-B",
    )
    assert result.parameters[parameter.name] >= 1.59


def test_longitudinally_varying_coupling_and_input_validation():
    system = CoupledModeSystem(betas=np.array([0, 0]) / ureg.meter, coupling=lambda z: np.array([[0, 0.1 * z.to("meter").magnitude], [0.1 * z.to("meter").magnitude, 0]]) / ureg.meter)
    result = system.propagate(initial=[1, 0], z=np.linspace(0, 1, 10) * ureg.meter)
    assert result.powers[-1, 1] > 0
    with pytest.raises(ValueError, match="same length"):
        system.propagate(initial=[1], z=np.array([0, 1]) * ureg.meter)


class FakeCoordinates:
    x = np.zeros((2, 2))
    dx = 0.5
    dy = 0.5


class FakeField:
    def __init__(self, ex, ey=None, ez=None):
        self._components = (
            np.asarray(ex, dtype=complex),
            np.zeros((2, 2), dtype=complex) if ey is None else np.asarray(ey, dtype=complex),
            np.zeros((2, 2), dtype=complex) if ez is None else np.asarray(ez, dtype=complex),
        )
        self.cartesian_coordinates = FakeCoordinates()

    def Ex(self):
        return self._components[0]

    def Ey(self):
        return self._components[1]

    def Ez(self):
        return self._components[2]

    def get_integrale_square(self, array):
        return float(np.sum(np.abs(array) ** 2) * 0.25)


def test_vector_overlap_normalization_and_grid_validation():
    first = FakeField([[1, 1], [1, 1]])
    second = FakeField([[1j, 1j], [1j, 1j]])
    assert overlap(field_a=first, field_b=first) == pytest.approx(1)
    assert abs(overlap(field_a=first, field_b=second)) == pytest.approx(1)
    second.cartesian_coordinates.x = np.zeros((3, 3))
    with pytest.raises(ValueError, match="same grid"):
        overlap(field_a=first, field_b=second)


def test_coupling_matrix_is_hermitian_and_has_zero_diagonal():
    first = FakeField([[1, 0], [0, 1]])
    second = FakeField([[1j, 0], [0, 1j]])
    matrix = coupling_matrix(fields=[first, second])
    assert np.allclose(matrix, matrix.conjugate().T)
    assert np.allclose(np.diag(matrix), 0)


@pytest.mark.parametrize("positions", [[], [1], [0, 0], [0, 2, 1], [0, np.nan], [0, 1j], [[0, 1]]])
def test_propagation_rejects_invalid_positions(positions):
    """Reject unusable grids before entering the integrator."""
    system = CoupledModeSystem(betas=np.zeros(2) / ureg.meter, coupling=np.zeros((2, 2)) / ureg.meter)
    with pytest.raises(ValueError, match="z "):
        system.propagate(initial=[1, 0], z=np.asarray(positions) * ureg.meter)


@pytest.mark.parametrize("matrix", [0, [0, 1], [[0, 1]], [[0, np.inf], [1, 0]]])
@pytest.mark.parametrize("varying", [False, True])
def test_propagation_rejects_invalid_coupling(matrix, varying):
    """Reject accidental broadcasting and nonfinite entries in either matrix path."""
    value = np.asarray(matrix) / ureg.meter
    with pytest.raises(ValueError, match="coupling"):
        system = CoupledModeSystem(betas=np.zeros(2) / ureg.meter, coupling=(lambda z: value) if varying else value)
        system.propagate(initial=[1, 0], z=np.arange(2) * ureg.meter)


@pytest.mark.parametrize("constants", [[], [[1]], [np.nan], [1 + 1j]])
def test_propagation_rejects_invalid_constants(constants):
    """Require one finite real propagation constant per mode."""
    with pytest.raises(ValueError, match="betas"):
        CoupledModeSystem(betas=np.asarray(constants) / ureg.meter, coupling=np.zeros((1, 1)) / ureg.meter)


def test_propagation_rejects_nonfinite_launch():
    """Reject a nonfinite launch before evaluating the derivative."""
    system = CoupledModeSystem(betas=np.zeros(2) / ureg.meter, coupling=np.zeros((2, 2)) / ureg.meter)
    with pytest.raises(ValueError, match="initial"):
        system.propagate(initial=[np.nan, 1], z=np.arange(2) * ureg.meter)
