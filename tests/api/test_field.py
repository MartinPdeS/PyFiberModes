"""Public field reconstruction, physical units, cache lifetime and power."""

import gc
import matplotlib.pyplot as plt
import numpy as np
import pytest
from scipy.constants import c, epsilon_0, mu_0
from scipy.special import j0, j1, kv
from TypedUnit import ureg
from PyFiberModes import (
    CartesianCoordinates, CylindricalCoordinates, Field, HE11, LP01, LP11, TE01, TM01,
    coupling_matrix, load_fiber, overlap,
)


@pytest.fixture
def field_instance():
    """Sample a guided hybrid field including the origin and both media."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    return Field(fiber=fiber, mode=HE11, limit=10 * ureg.um, n_point=101)


def test_field_initialization(field_instance):
    """Keep the physical axes and the component array order aligned."""
    assert field_instance.limit.to("um").magnitude == pytest.approx(10)
    assert field_instance.n_point == 101
    grid = field_instance.cartesian_coordinates
    assert isinstance(grid, CartesianCoordinates)
    assert isinstance(field_instance.cylindrical_coordinates, CylindricalCoordinates)
    np.testing.assert_allclose(grid.x[:, 0].to("um").magnitude, np.linspace(-10, 10, 101), atol=1e-14)
    np.testing.assert_allclose(grid.y[0, :].to("um").magnitude, np.linspace(-10, 10, 101), atol=1e-14)


def test_get_azimuthal_dependency(field_instance):
    """Check the signs of both angular factors at a nonzero phase."""
    phase = 37 * ureg.degree
    angle = field_instance.cylindrical_coordinates.phi.magnitude + np.deg2rad(37)
    for name, expected in (("f", np.cos(angle)), ("g", -np.sin(angle))):
        np.testing.assert_allclose(field_instance.get_azimuthal_dependency(phi=phase, dependency_type=name).magnitude, expected)
    with pytest.raises(ValueError):
        field_instance.get_azimuthal_dependency(phi=phase, dependency_type="invalid")


@pytest.mark.parametrize("mode", [LP01, LP11, HE11, TE01, TM01])
def test_component_reconstruction(mode):
    """Compare signed Cartesian maps with separately interpolated radial samples."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    field = fiber.get_mode_field(mode=mode, limit=10 * ureg.um, n_point=65)
    rho = field.cylindrical_coordinates.rho.magnitude
    angle = field.cylindrical_coordinates.phi.magnitude
    samples = np.linspace(0, np.sqrt(2)*field.limit.magnitude, 257)
    electric, magnetic = fiber.get_radial_fields(mode=mode, radius=samples * ureg.m)
    phase = .42 * ureg.rad
    f = np.cos(mode.nu*angle+.42)
    g = -np.sin(mode.nu*angle+.42) if mode.nu and mode.family != "LP" else f
    rotation = 0 if mode.family == "LP" else angle
    components = field.get_components(phi=phase)
    for vector, prefix, factors in ((electric, "E", (f, g, f)), (magnetic, "H", (g, f, g))):
        a, b, z = [np.interp(rho, samples, getattr(vector, key).magnitude)*factor
                   for key, factor in zip(("rho", "phi", "z"), factors, strict=True)]
        expected = [a*np.cos(rotation)-b*np.sin(rotation), a*np.sin(rotation)+b*np.cos(rotation), z]
        for axis, values in zip("xyz", expected, strict=True):
            np.testing.assert_allclose(components[prefix+axis].magnitude, values, atol=2e-13, rtol=2e-12)


def test_radial_reference(field_instance):
    """Check two-layer amplitudes against independent SciPy special functions."""
    fiber = field_instance.fiber
    radius = fiber.first_layer.radius_out.magnitude
    core, cladding = [layer.refractive_index.magnitude for layer in fiber.layers]
    k = 2*np.pi/fiber.wavelength.magnitude
    positions = np.array([0., .45, 1., 1.4, 2.])[::-1]
    for mode in (LP01, TE01, TM01):
        index = fiber.get_effective_index(mode=mode).magnitude
        u = k*radius*np.sqrt(core**2-index**2)
        w = k*radius*np.sqrt(index**2-cladding**2)
        order = int(mode != LP01)
        inside = positions < 1
        function = j1 if order else j0
        expected = function(u*positions)/function(u)
        expected[~inside] = kv(order, w*positions[~inside])/kv(order, w)
        if mode == TM01:
            expected[~inside] *= (core/cladding)**2
        electric, _ = fiber.get_radial_fields(mode=mode, radius=positions*radius*ureg.m)
        actual = -electric.phi if mode == TE01 else electric.rho
        np.testing.assert_allclose(actual.magnitude, expected, atol=1e-13, rtol=1e-12)


def test_shared_profile_and_invalidation(field_instance):
    """Share the radial line across angles and reset normalization on mutation."""
    field = field_instance
    field.get_components()
    profile = field._profile
    field.normalize(power=2 * ureg.mW)
    field.Ex(phi=35*ureg.degree)
    assert field._profile is profile
    assert field.get_power().to("mW").magnitude == pytest.approx(2)
    field.fiber.update_wavelength(wavelength=900*ureg.nm)
    fresh = field.fiber.get_mode_field(mode=HE11, limit=field.limit, n_point=field.n_point)
    np.testing.assert_array_equal(field.Ex().magnitude, fresh.Ex().magnitude)
    assert field._profile is not profile


def test_output_ownership(field_instance):
    """Changing an exported component cannot corrupt shared native state."""
    values = field_instance.Ex().magnitude
    expected = values.copy()
    values.fill(0)
    np.testing.assert_array_equal(field_instance.Ex().magnitude, expected)
    field_instance.normalize(power=1*ureg.mW)
    gc.collect()
    assert values.flags.owndata and not values.any()


def test_get_components_rejects_unknown_names(field_instance):
    """Reject unavailable component names and consume generators once."""
    with pytest.raises(ValueError, match="Unknown field component"):
        field_instance.get_components(components=("not_a_component",))
    assert list(field_instance.get_components(components=iter(("Ez", "Hz")))) == ["Ez", "Hz"]


def test_rotation_and_poynting(field_instance):
    """Rotate both transverse vectors while preserving forward power."""
    field = field_instance
    original = field.get_components()
    rotated = field.get_components(theta=90*ureg.degree)
    for prefix in ("E", "H"):
        np.testing.assert_allclose(rotated[prefix+"x"].magnitude, -original[prefix+"y"].magnitude, atol=1e-14)
        np.testing.assert_allclose(rotated[prefix+"y"].magnitude, original[prefix+"x"].magnitude, atol=1e-14)
        np.testing.assert_array_equal(rotated[prefix+"z"].magnitude, original[prefix+"z"].magnitude)
    electric, magnetic = np.array([value.magnitude for value in original.values()]).reshape(2, 3, 101, 101)
    flux = .5*np.cross(electric, magnetic, axis=0)
    np.testing.assert_allclose([value.magnitude for value in field.poynting_vector], flux, atol=1e-16)
    cell = (2*field.limit.magnitude/(field.n_point-1))**2
    assert field.get_power().magnitude == pytest.approx(flux[2].sum()*cell, rel=1e-11, abs=0)
    assert field.get_power(theta=90*ureg.degree).magnitude == pytest.approx(field.get_power().magnitude, rel=1e-12, abs=0)
    assert 0 < field.confinement_factor.magnitude < 1


def test_integrals_and_stokes(field_instance):
    """Check transverse intensity, energy and effective area by direct quadrature."""
    field = field_instance
    x, y, z = [value.magnitude for value in field.electric]
    cell = (2*field.limit.magnitude/(field.n_point-1))**2
    transverse = x*x+y*y
    density = transverse+z*z
    assert field.get_intensity().magnitude == pytest.approx(transverse.sum()*cell, rel=1e-11, abs=0)
    expected = density.sum()**2*cell/(density**2).sum()
    assert field.effective_area.magnitude == pytest.approx(expected, rel=1e-11, abs=0)
    index = field.fiber.get_effective_index(mode=HE11).magnitude
    assert field.get_normalization_constant().magnitude == pytest.approx(
        .5*epsilon_0*c*index*transverse.sum()*cell, rel=1e-11, abs=0
    )
    material = field.fiber.get_index_profile(radius=field.cylindrical_coordinates.rho).magnitude
    magnetic = sum(component.magnitude**2 for component in field.magnetic)
    np.testing.assert_allclose(field.energy_density.magnitude, (epsilon_0*material**2*density+mu_0*magnetic)/4)
    stokes = [component.magnitude for component in field.get_stokes_parameters()]
    np.testing.assert_allclose(stokes, [transverse, x*x-y*y, 2*x*y, np.zeros_like(x)])


def test_weighted_coupling(field_instance):
    """Check spatial weights, conjugation, units and normalized projection."""
    first = field_instance
    second = first.fiber.get_mode_field(mode=LP11, limit=first.limit, n_point=first.n_point)
    weight = np.linspace(-1., 1., first.n_point)[:, None]*(1+2j)
    a, b = [np.stack([value.magnitude for value in field.electric]) for field in (first, second)]
    expected = np.sum(a.conj()*weight*b)/(np.linalg.norm(a)*np.linalg.norm(b))
    result = coupling_matrix(fields=[first, second], perturbation=weight/ureg.m)
    np.testing.assert_allclose(result.to("1/m").magnitude, [[0, expected], [expected.conjugate(), 0]], atol=1e-13)
    cell = (2*first.limit.magnitude/(first.n_point-1))**2
    raw = overlap(field_a=first, field_b=first, normalized=False)
    assert raw.to("volt**2").magnitude == pytest.approx(np.vdot(a, a)*cell, rel=1e-12, abs=0)
    np.testing.assert_allclose(first.project_onto(basis=[first, second]).magnitude, [1, 0], atol=1e-12)


def test_plot(field_instance):
    """Render one or multiple components from the public field."""
    for names in (["Ex", "Ey"], ["Ex"]):
        figure = field_instance.plot(plot_type=names, show=False)
        assert [axis.get_title() for axis in figure.axes if axis.images] == names
        plt.close(figure)


def test_plot_components_and_interfaces(field_instance, tmp_path):
    """Save a multi-row field map with physical labels and interface circles."""
    destination = tmp_path / "field.png"
    names = ["Ex", "Hy", "Ez", "Epol"]
    figure = field_instance.plot(components=names, show_interfaces=True, show=False, save_filename=destination)
    try:
        maps = [axis for axis in figure.axes if axis.images]
        assert [axis.get_title() for axis in maps] == names
        assert all(len(axis.patches) == 1 for axis in maps)
        assert [axis.images[0].colorbar.ax.get_ylabel() for axis in maps] == ["V/m", "A/m", "V/m", "rad"]
        assert destination.stat().st_size > 0
    finally:
        plt.close(figure)
