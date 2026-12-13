"""Integration checks for scans, exports, diagnostics and the studio workflow."""

import json
import numpy as np
import pytest
from TypedUnit import ureg
from PyFiberModes import Experiment, SolverSettings, LP01, LP11, HE11, ConvergenceError, load_fiber
from PyFiberModes import _solver
from PyFiberModes.studio import Session


def test_strict_cache_failure():
    """A cached failed result must honor strict mode on every read."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    fiber.analysis.settings = SolverSettings(raise_on_failure=True)
    for _ in range(2):
        with pytest.raises(ConvergenceError, match="below cutoff"):
            fiber.get_effective_index(mode=LP11)


def test_iteration_budget():
    """A one-step budget cannot solve this nontrivial bracket."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    fiber.analysis.settings = SolverSettings(max_iterations=1, tolerance=1e-14)
    assert not fiber.solve(mode=LP01).converged


def test_auto_discovery_once():
    """A custom setter runs once per point even with automatic discovery."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    visits = []

    def setter(current, value):
        """Record evaluation and set the trial wavelength."""
        visits.append(value)
        current.update_wavelength(wavelength=value)

    data = fiber.sweep(parameters=[850, 1550] * ureg.nm, setter=setter, max_nu=1, max_m=1)
    assert len(visits) == 2
    assert data.status[1, data.modes.index(LP11)] == "below_cutoff"


def test_experiment_parallel_and_tracking():
    """Compare every labeled point to a fresh independent catalog solve."""
    waves = np.array([1450, 1460, 1470]) * ureg.nm
    scales = [0.95, 1.0]
    data = Experiment(
        fiber="SMF28",
        wavelength=waves,
        modes=[HE11, LP11],
        radius_scale=scales,
        tracking="overlap",
        n_point=31,
    ).compute(metrics=("effective_index", "effective_area"), workers=2)
    assert data["effective_area"].shape == (2, 3, 2)
    assert data["effective_area"].check("meter**2")
    assert np.all(data.overlap[:, 1:, 0] > 0.99)
    for row, scale in enumerate(scales):
        for column, wave in enumerate(waves):
            expected = load_fiber(fiber_name="SMF28", wavelength=wave).scale(factor=scale).get_effective_index(mode=HE11)
            assert abs(data["effective_index"][row, column, 0] - expected).magnitude < 1e-8


def test_complex_assignment_and_subspace():
    """Resolve a phase-shifted permutation and a rotated degenerate basis."""
    basis = np.eye(2, dtype=complex)
    for vectors, values in (
        (basis[::-1] * 1j, [1.44, 1.45]),
        (np.array([[1, 1j], [1j, 1]]) / np.sqrt(2), [1.45, 1.45]),
    ):
        order, aligned, scores, phase = _solver.align(
            previous=basis, current=vectors, indices=np.array(values), tolerance=1e-9
        )
        np.testing.assert_allclose(aligned, basis, atol=1e-14)
        np.testing.assert_allclose(scores, 1)
        if values[0] != values[1]:
            np.testing.assert_array_equal(order, [1, 0])
            np.testing.assert_allclose(phase, -np.pi / 2)


def test_labeled_exports(tmp_path):
    """Round-trip units and cutoff diagnostics through NetCDF."""
    xr = pytest.importorskip("xarray")
    result = Experiment(fiber="SMF28", wavelength=[850, 1550] * ureg.nm, modes=[LP01, LP11]).compute()
    assert len(result.to_dataframe()) == 4
    path = tmp_path / "scan.nc"
    result.to_netcdf(path=path)
    restored = xr.load_dataset(path, engine="scipy")
    assert restored.wavelength.attrs["units"] == "meter"
    np.testing.assert_array_equal(restored.status.values, result.status)
    result.plot(y="effective_index")


@pytest.mark.parametrize("view", ["Field", "Modes", "Taper", "Dispersion", "Propagation", "Optimize"])
def test_studio_views(view, tmp_path):
    """Render the desktop workflow without requiring a window server."""
    from matplotlib.figure import Figure

    session = Session(
        view=view, catalog="SMF28", wavelength=1550 * ureg.nm,
        target_index=1.4475 if view == "Optimize" else None,
        coupling=100 / ureg.m if view == "Propagation" else None,
        propagation_length=50 * ureg.mm if view == "Propagation" else None,
    )
    session.export(path=tmp_path / "model.json")
    restored = Session.from_dict(data=json.loads((tmp_path / "model.json").read_text()))
    assert restored.draw(figure=Figure()).axes
    compile((tmp_path / "model.py").read_text(), "model.py", "exec")


def test_radius_sweep_and_fields():
    """Keep the original template intact across a tracked taper and field plot."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    before = fiber.geometry_signature
    data = fiber.sweep(radius_scale=[1, 0.98, 0.96], modes=[HE11], tracking="overlap", n_point=31)
    assert np.all(np.diff(data["effective_index"].magnitude[:, 0, 0]) < 0)
    assert fiber.geometry_signature == before
    field = fiber.get_mode_field(mode=HE11, n_point=31)
    assert field.plot(components=["Ex", "Hy"], show_interfaces=True, representation="real", show=False).axes
    np.testing.assert_allclose(field.project_onto(basis=[field]).magnitude, [1])


def test_transition_candidates():
    """A local gap minimum is reported separately from mode loss."""
    data = Experiment(fiber="SMF28", wavelength=[850, 900, 950] * ureg.nm, modes=[LP01, LP11]).compute()
    data["effective_index"].magnitude[:] = [[[1.45, 1.44], [1.45, 1.449999], [1.45, 1.445]]]
    assert data.transitions()[0]["kind"] == "gap_minimum"


def test_spectral_metrics_recompute_materials():
    """Recover group index from a separate narrow central difference."""
    wave = 1550 * ureg.nm
    result = Experiment(fiber="SMF28", wavelength=wave, modes=[LP01]).compute(
        metrics=("group_index", "dispersion", "waveguide_dispersion", "material_dispersion")
    )
    left, center, right = [
        load_fiber(fiber_name="SMF28", wavelength=wave * factor).get_effective_index(mode=LP01).magnitude for factor in (0.999, 1, 1.001)
    ]
    assert result["group_index"].magnitude.item() == pytest.approx(center - (right - left) / 0.002, abs=1e-5)
    assert result["material_dispersion"].magnitude.item() > 0
    np.testing.assert_allclose(
        result["dispersion"].magnitude,
        (result["waveguide_dispersion"] + result["material_dispersion"]).magnitude,
    )
