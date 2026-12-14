"""Independent checks for mode solvers, field power and propagation."""

import numpy as np
import pytest
from scipy.linalg import expm
from TypedUnit import ureg
from PyFiberModes import (
    CoupledModeSystem,
    HE11,
    LP01,
    LP11,
    TE01,
    TM01,
    GradedIndex,
    load_fiber,
    solve_profile,
)
from PyFiberModes.propagation import propagate_sections
from PyFiberModes.resonances import solve_resonance, estimate_bend
from PyFiberModes.sensitivity import dispersion_components, perturb_fiber


@pytest.mark.parametrize("mode", [LP01, LP11])
def test_radial_convergence(mode):
    """Halving a cell reduces error for an interface on a cell face."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    exact = fiber.get_effective_index(mode=mode)
    errors = []
    for count in (240, 480, 960):
        result = fiber.solve(mode=mode, backend="radial", samples=count)
        errors.append(abs(result.unwrap() - exact).magnitude)
        assert result.residual < 1e-9
    assert errors[2] < errors[1] < errors[0]
    assert errors[-1] < 2e-7


def test_parabolic_profile():
    """An untruncated parabolic squared index has a Gaussian fundamental."""
    profile = GradedIndex(
        alpha=2,
        radius=25 * ureg.um, core_index=1.48 * ureg.dimensionless, cladding_index=1.44 * ureg.dimensionless
    )
    result = solve_profile(profile=profile, wavelength=1 * ureg.um, mode=LP01, limit=50 * ureg.um)
    expected = np.sqrt(1.48**2 - 2 * np.sqrt(1.48**2 - 1.44**2) / (2 * np.pi * 25))
    assert result.unwrap().magnitude == pytest.approx(expected, abs=2e-7)


@pytest.mark.parametrize("mode", [LP01, HE11, TE01, TM01, LP11])
def test_vector_fields(mode):
    """Compare regional vectorization to scalar samples and integrate both layers."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    radii = [5, 0, 2, 4.1] * ureg.um
    for index, vector in enumerate(fiber.get_radial_fields(mode=mode, radius=radii)):
        for name in ("rho", "phi", "z"):
            expected = [
                getattr(fiber.get_radial_field(mode=mode, radius=radius)[index], name).magnitude for radius in radii
            ]
            np.testing.assert_allclose(getattr(vector, name).magnitude, expected, atol=1e-14)
    field = fiber.get_mode_field(mode=mode, limit=12 * ureg.um, n_point=61)
    field.normalize(power=2 * ureg.mW)
    power = field.integrate(region="core") + field.integrate(region="cladding")
    assert power.to("mW").magnitude == pytest.approx(2)
    assert field.coupling_efficiency(other=field).magnitude == pytest.approx(1)
    assert field.energy_density.check("J/m**3")
    assert field.nonlinear_coefficient(nonlinear_index=2.6e-20 * ureg.meter**2 / ureg.watt).check("1/W/m")
    assert np.min(field.get_stokes_parameters()[0].magnitude) >= 0
    if mode == LP11:
        assert field.Ex().magnitude[30, 30] == pytest.approx(0, abs=1e-8)


@pytest.mark.parametrize("mode", [TE01, TM01])
def test_vector_interface(mode):
    """Tangential E and H and normal electric displacement are continuous."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    electric, magnetic = fiber.get_radial_fields(mode=mode, radius=[4.09999999, 4.10000001] * ureg.um)
    indices = np.array([layer.refractive_index.magnitude for layer in fiber.layers])
    for values in (electric.phi, magnetic.phi, electric.z, magnetic.z, electric.rho * indices**2):
        np.testing.assert_allclose(*values.magnitude, rtol=2e-5, atol=1e-10)


@pytest.mark.parametrize("mode", [LP01, TE01, TM01])
def test_complex_matching_isotropic_limit(mode):
    """Recover real characteristic roots using independent complex matching."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    exact = fiber.get_effective_index(mode=mode)
    indices = np.array([layer.refractive_index.magnitude for layer in fiber.layers])
    solution = solve_resonance(
        wavelength=fiber.wavelength,
        radii=[4.1] * ureg.um,
        indices=indices * ureg.dimensionless,
        guess=exact + 1e-5,
        family=mode.family,
        exterior="decaying",
    )
    assert abs(solution.unwrap() - exact).magnitude < 5e-9
    assert solution.residual < 1e-8


def test_material_and_environment():
    """Check refinement and separate radius and index shifts."""
    wave = 1550 * ureg.nm
    values = dispersion_components(fiber="SMF28", wavelength=wave, mode=LP01)
    assert np.max(values["refinement_difference"].magnitude) < 1e-3
    fiber = load_fiber(fiber_name="SMF28", wavelength=wave)
    frozen = dispersion_components(
        fiber=lambda wavelength: load_frozen(fiber=fiber, wavelength=wavelength), wavelength=wave, mode=LP01
    )
    assert frozen["material"].magnitude == pytest.approx(0)
    changed = perturb_fiber(
        fiber=fiber,
        temperature_change=10 * ureg.K,
        strain=0.001 * ureg.dimensionless,
        thermo_optic=1e-5 / ureg.K,
        strain_optic=0 * ureg.dimensionless,
        expansion=1e-6 / ureg.K,
        poisson=0.2 * ureg.dimensionless,
    )
    assert (
        changed.first_layer.refractive_index - fiber.first_layer.refractive_index
    ).magnitude == pytest.approx(0.0001)
    assert (changed.radius / fiber.radius).magnitude == pytest.approx(0.99981)


def load_frozen(*, fiber, wavelength):
    """Return a fixed-material fiber at the specified wavelength."""
    result = fiber.scale(factor=1)
    result.update_wavelength(wavelength=wavelength)
    return result


@pytest.mark.parametrize("varying", [False, True])
def test_complex_common_phase(varying):
    """Preserve signed amplitudes in an asymmetric complex basis."""
    propagation = np.array([5.85e6, 5.85e6 + 4])
    matrix = np.array([[0, 3j], [-3j, 0]])
    coupling = matrix / ureg.m
    system = CoupledModeSystem(betas=propagation / ureg.m, coupling=(lambda position: coupling) if varying else coupling)
    positions = [0, 1, 2] * ureg.mm
    result = propagate_sections(systems=[system, system], boundaries=positions, initial=[1, 0])
    expected = expm(-0.002j * (np.diag(propagation) + matrix))[:, 0]
    np.testing.assert_allclose(result.amplitudes.magnitude[-1], expected, atol=1e-9)
    np.testing.assert_allclose(result.power_drift.magnitude, 0, atol=1e-9)


def test_absorbing_bend_grid():
    """Check the discrete eigenpair and passive attenuation sign."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    result = estimate_bend(
        fiber=fiber,
        bend_radius=1 * ureg.cm,
        limit=20 * ureg.um,
        guess=fiber.get_effective_index(mode=LP01),
        samples=25,
    )
    assert result.residual < 1e-9
    assert result.metadata["attenuation"].magnitude >= 0


def test_leakage_decreases_with_barrier_width():
    """A wider low-index annulus reduces leakage into the high-index exterior."""
    losses = []
    for outer in (6, 8, 10):
        solution = solve_resonance(
            wavelength=1550 * ureg.nm,
            radii=[4.1, outer] * ureg.um,
            indices=[1.451, 1.444, 1.46] * ureg.dimensionless,
            guess=(1.4476 + 0.0001j) * ureg.dimensionless,
        )
        losses.append(solution.unwrap().magnitude.imag)
    assert losses[0] > losses[1] > losses[2] > 0


def test_complex_uniaxial_modes():
    """TE is insensitive to the axial index while TM responds to it."""
    arguments = dict(
        wavelength=850 * ureg.nm,
        radii=[4.1] * ureg.um,
        indices=np.array([1.46 + 1e-6j, 1.453]) * ureg.dimensionless,
        guess=1.456 * ureg.dimensionless,
        exterior="decaying",
    )
    axial = np.array([1.47 + 1e-6j, 1.453]) * ureg.dimensionless
    for family in ("TE", "TM"):
        isotropic = solve_resonance(family=family, **arguments).unwrap().magnitude
        uniaxial = solve_resonance(family=family, axial_indices=axial, **arguments).unwrap().magnitude
        assert isotropic.imag > 0
        if family == "TE":
            assert isotropic == pytest.approx(uniaxial, abs=1e-12)
        else:
            assert abs(isotropic - uniaxial) > 1e-7


def test_radiation_flux_and_continuity():
    """Incoming and outgoing fluxes must balance in the absence of absorption."""
    from PyFiberModes.resonances import radiation_field

    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    field, reflected = radiation_field(
        fiber=fiber,
        effective_index=1.44 * ureg.dimensionless,
        radius=[0, 4.09999999, 4.10000001] * ureg.um,
        order=1,
    )
    assert abs(reflected.magnitude) == pytest.approx(1, abs=1e-12)
    assert field.magnitude[0] == 0
    assert abs(field.magnitude[1] - field.magnitude[2]) < 1e-7
