"""Cross-check the native fiber engine against reference solutions."""

from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pytest
from scipy.sparse import diags, kronsum
from scipy.sparse.linalg import eigs
from TypedUnit import ureg
from PyFiberModes import _solver, EH11, HE11, HE12, HE21, LP01, LP02, LP11, TE01, TM01, Experiment, Fiber, load_fiber
from PyFiberModes.resonances import estimate_bend


@pytest.mark.parametrize("mode,reference", [
    (LP11, 2.426444208855774), (LP02, 3.865241401854923),
    (TE01, 2.426444208855774), (TM01, 2.426263793039122),
    (HE21, 2.7812448436785715), (EH11, 3.8654807491918546), (HE12, 7.0786300798609325),
])
def test_three_layer_reference(mode, reference):
    """Preserve pre-migration SMF28 cutoff branches and their V convention."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm, add_air_layer=True)
    assert fiber.get_mode_cutoff_v0(mode=mode).magnitude == pytest.approx(reference, abs=1e-10)
    expected = fiber.wavelength * fiber.V_number / reference
    assert fiber.get_mode_cutoff_wavelength(mode=mode).magnitude == pytest.approx(expected.magnitude, rel=1e-10)


@pytest.mark.parametrize("mode", [LP11, HE21, EH11, TE01, TM01])
def test_redundant_cladding(mode):
    """A fictitious interface in a uniform cladding cannot shift cutoff wavelength."""
    reference = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    split = Fiber(wavelength=reference.wavelength)
    split.add_layer(name="core", radius=reference.radius, index=reference[0].refractive_index)
    split.add_layer(name="ring", radius=12 * ureg.um, index=reference[1].refractive_index)
    split.add_layer(name="outer", radius=np.inf * ureg.m, index=reference[1].refractive_index)
    split.initialize_layers()
    actual = split.get_mode_cutoff_wavelength(mode=mode)
    assert actual.magnitude == pytest.approx(reference.get_mode_cutoff_wavelength(mode=mode).magnitude, rel=1e-12)


@pytest.mark.parametrize("side", [15, 25, 41])
def test_bend_against_sparse_reference(side):
    """Verify the complex absorbing-box eigenpair against sparse ARPACK."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    seed = fiber.get_effective_index(mode=LP01)
    result = estimate_bend(fiber=fiber, bend_radius=1 * ureg.cm, limit=20 * ureg.um, guess=seed, samples=side)
    axis = np.linspace(-2e-5, 2e-5, side + 2)[1:-1]
    x, y = np.meshgrid(axis, axis)
    profile = fiber.get_index_profile(radius=np.hypot(x, y) * ureg.m).magnitude
    sponge = np.maximum(0, 4 * np.maximum(abs(x), abs(y)) / 2e-5 - 3)**2
    potential = (profile * (1 + x / .01) + .02j * sponge)**2
    step = (axis[1] - axis[0]) * 2 * np.pi / 1.55e-6
    laplacian = diags([1, -2, 1], [-1, 0, 1], shape=(side, side)) / step**2
    operator = kronsum(laplacian, laplacian, format="csc") + diags(potential.ravel())
    eigenvalues, _ = eigs(operator, k=1, sigma=seed.magnitude**2, v0=np.ones(side**2))
    index = result.unwrap().magnitude
    np.testing.assert_allclose(index, np.sqrt(eigenvalues[0]), atol=1e-12, rtol=0)
    vector = result.metadata["field"].ravel()
    assert np.linalg.norm(operator @ vector - index**2 * vector) < 2e-12
    assert np.linalg.norm(vector) == pytest.approx(1.)


def test_native_polar_and_singular_projection():
    """Align a complex degenerate multiplet and split a duplicated basis equally."""
    generator = np.random.default_rng(42)
    previous = np.eye(8, dtype=complex)
    current, _ = np.linalg.qr(generator.normal(size=(8, 8)) + 1j * generator.normal(size=(8, 8)))
    _, aligned, scores, _ = _solver.align(
        previous=previous, current=current[::-1], indices=np.ones(8), tolerance=1e-9,
    )
    np.testing.assert_allclose(aligned, previous, atol=1e-13)
    np.testing.assert_allclose(scores, 1, atol=1e-13)
    field = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm).get_mode_field(mode=LP01)
    np.testing.assert_allclose(field.project_onto(basis=[field, field]).magnitude, [.5, .5], atol=1e-13)


@pytest.mark.parametrize("axis", ["radius_scale", "wavelength"])
def test_tracking_lines(axis):
    """Independent scan lines preserve branch order and diagnostics across workers."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    scan = Experiment(fiber=fiber, wavelength=[850, 880, 910] * ureg.nm, modes=[LP01, HE11, TE01],
                      radius_scale=[1., .98, .92, .85], tracking="overlap", axis=axis, n_point=31)
    metrics = ("effective_area", "effective_index", "group_index", "mode_cutoff_v0")
    serial = scan.compute(metrics=metrics)
    parallel = scan.compute(metrics=metrics, workers=4)
    for name in metrics:
        np.testing.assert_array_equal(serial[name].magnitude, parallel[name].magnitude)
    for name in ("assigned_mode", "phase", "overlap", "status"):
        np.testing.assert_array_equal(getattr(serial, name), getattr(parallel, name))
    expected = fiber.get_mode_field(mode=LP01, limit=4 * fiber.radius, n_point=31).effective_area
    assert serial["effective_area"].magnitude[0, 0, 0] == pytest.approx(expected.magnitude, rel=1e-12)


def test_concurrent_cache_and_snapshot():
    """Held native engines remain self-contained when an interface moves."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    engine = fiber._engine
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(engine.value, LP01, "dispersion") for _ in range(12)]
        fiber[0].radius_out = 5 * ureg.um
        values = [future.result() for future in futures]
    assert len(set(values)) == 1
    assert fiber.analysis.cache_size == 0
    assert fiber.get_dispersion(mode=LP01).magnitude != pytest.approx(values[0])
    assert fiber.analysis.cache_size == 1
    fiber.clear_caches()
    assert fiber.analysis.cache_size == 0
