import gc
from importlib.machinery import EXTENSION_SUFFIXES
import pickle
import numpy as np
import pytest
from pint import DimensionalityError
from TypedUnit import ureg
from PyFiberModes import CartesianCoordinates, CylindricalCoordinates, coordinates


def test_cartesian_to_cylindrical():
    """Test conversion from cartesian to cylindrical coordinates."""
    # Input data
    x = np.array([1, 0, -1])
    y = np.array([0, 1, 0])
    z = np.array([0, 0, 1])
    cartesian = CartesianCoordinates(x=x * ureg.meter, y=y * ureg.meter, z=z * ureg.meter)

    # Conversion
    cylindrical = cartesian.to_cylindrical()

    # Expected results
    rho_expected = np.array([1, 1, 1])
    phi_expected = np.array([0, np.pi / 2, np.pi])

    # Assertions
    np.testing.assert_array_almost_equal(cylindrical.rho.magnitude, rho_expected)
    np.testing.assert_array_almost_equal(cylindrical.phi.magnitude, phi_expected)
    np.testing.assert_array_almost_equal(cylindrical.z.magnitude, z)


def test_cylindrical_to_cartesian():
    """Test conversion from cylindrical to cartesian coordinates."""
    # Input data
    rho = np.array([1, 1, 1])
    phi = np.array([0, np.pi / 2, np.pi])
    z = np.array([0, 0, 1])
    cylindrical = CylindricalCoordinates(rho=rho * ureg.meter, phi=phi * ureg.radian, z=z * ureg.meter)

    # Conversion
    cartesian = cylindrical.to_cartesian()

    # Expected results
    x_expected = np.array([1, 0, -1])
    y_expected = np.array([0, 1, 0])

    # Assertions
    np.testing.assert_array_almost_equal(cartesian.x.magnitude, x_expected)
    np.testing.assert_array_almost_equal(cartesian.y.magnitude, y_expected)
    np.testing.assert_array_almost_equal(cartesian.z.magnitude, z)


def test_generate_from_square():
    """Test generation of structured 2D square coordinates."""
    length = 2.0
    center = (1.0, 1.0)
    n_points = 10

    # Generate square coordinates
    coords = CartesianCoordinates.generate_from_square(length=length * ureg.meter, center=tuple(value * ureg.meter for value in center), n_points=n_points)

    # Assertions
    assert coords.is_structured
    assert not coords.is_3D
    assert coords.x.shape == (n_points, n_points)
    assert coords.y.shape == (n_points, n_points)
    assert np.isclose(coords.x.mean().magnitude, center[0])
    assert np.isclose(coords.y.mean().magnitude, center[1])


def test_generate_from_boundaries():
    """Test generation of cartesian coordinates from boundaries."""
    x_limits = [-1, 1]
    y_limits = [-1, 1]
    z_limits = [-1, 1]
    x_points = 5
    y_points = 5
    z_points = 5

    # Generate coordinates
    coords = CartesianCoordinates.generate_from_boundaries(
        x_limits=np.array(x_limits) * ureg.meter,
        y_limits=np.array(y_limits) * ureg.meter,
        z_limits=np.array(z_limits) * ureg.meter,
        x_points=x_points,
        y_points=y_points,
        z_points=z_points
    )

    # Assertions
    assert coords.is_structured
    assert coords.is_3D
    assert coords.x.size == x_points
    assert coords.y.size == y_points
    assert coords.z.size == z_points


def test_shift_coordinates():
    """Test shifting cartesian coordinates."""
    x = np.array([1, 2, 3])
    y = np.array([4, 5, 6])
    z = np.array([7, 8, 9])
    shift = (1, -1, 2)

    cartesian = CartesianCoordinates(x=x * ureg.meter, y=y * ureg.meter, z=z * ureg.meter)
    cartesian.shift_coordinates(shift=np.array(shift) * ureg.meter)

    # Assertions
    np.testing.assert_array_equal(cartesian.x.magnitude, x + shift[0])
    np.testing.assert_array_equal(cartesian.y.magnitude, y + shift[1])
    np.testing.assert_array_equal(cartesian.z.magnitude, z + shift[2])


def test_scale_coordinates():
    """Test scaling cartesian coordinates."""
    x = np.array([1, 2, 3])
    y = np.array([4, 5, 6])
    z = np.array([7, 8, 9])
    scale = (2, 0.5, 1.5)

    cartesian = CartesianCoordinates(x=x * ureg.meter, y=y * ureg.meter, z=z * ureg.meter)
    cartesian.scale_coordinates(scale=scale)

    # Assertions
    np.testing.assert_array_equal(cartesian.x.magnitude, x * scale[0])
    np.testing.assert_array_equal(cartesian.y.magnitude, y * scale[1])
    np.testing.assert_array_equal(cartesian.z.magnitude, z * scale[2])


def test_centering():
    """Test centering cartesian coordinates."""
    x = np.array([1, 3, 5])
    y = np.array([2, 4, 6])
    z = np.array([3, 5, 7])

    cartesian = CartesianCoordinates(x=x * ureg.meter, y=y * ureg.meter, z=z * ureg.meter)
    cartesian.centering()

    # Assertions
    np.testing.assert_array_almost_equal(cartesian.x.mean().magnitude, 0)
    np.testing.assert_array_almost_equal(cartesian.y.mean().magnitude, 0)
    np.testing.assert_array_almost_equal(cartesian.z.mean().magnitude, 0)


def test_compiled_coordinates_and_keywords():
    """Import the same native classes through the module and package."""
    assert coordinates.__file__.endswith(tuple(EXTENSION_SUFFIXES))
    assert CartesianCoordinates is coordinates.CartesianCoordinates
    assert CylindricalCoordinates is coordinates.CylindricalCoordinates
    with pytest.raises(TypeError):
        CartesianCoordinates(1 * ureg.m, 0 * ureg.m, 0 * ureg.m)
    with pytest.raises(TypeError):
        CartesianCoordinates.generate_from_square(10 * ureg.um)
    with pytest.raises(ValueError):
        CartesianCoordinates.generate_from_square(length=1 * ureg.um, n_points=1)
    with pytest.raises(ValueError):
        CartesianCoordinates.generate_from_square(length=1 * ureg.um, n_points=2**40)


def test_native_array_lifetime_and_broadcasting():
    """Own strided inputs and retain exported arrays after grid deletion."""
    source = np.arange(10.0)[::-2, None]
    source.flags.writeable = False
    grid = CartesianCoordinates(x=source * ureg.m, y=[[1, 2]] * ureg.m, z=0 * ureg.nm)
    view = grid.x.magnitude
    assert view.flags.c_contiguous and view.base is not None
    cylindrical = grid.to_cylindrical()
    assert cylindrical.to_cylindrical() is cylindrical
    np.testing.assert_allclose(cylindrical.rho.magnitude, np.hypot(source, [[1, 2]]))
    restored = cylindrical.to_cartesian()
    np.testing.assert_allclose(restored.x.magnitude, np.broadcast_to(source, (5, 2)))
    grid.scale_coordinates(scale=(2, 1, 1))
    del grid
    gc.collect()
    np.testing.assert_allclose(view, 2 * source)


def test_native_units_and_atomic_edits():
    """Check mixed units, live views and rollback when the final axis is invalid."""
    grid = CartesianCoordinates.generate_from_square(
        length=4 * ureg.um, center=(1 * ureg.um, 500 * ureg.nm), n_points=5
    )
    x = grid.x
    assert grid.dx.m_as("um") == pytest.approx(1)
    assert grid.dy.m_as("um") == pytest.approx(1)
    assert [v.m_as("um") for v in grid.y_boundaries] == pytest.approx([-1.5, 2.5])
    with pytest.raises(DimensionalityError):
        grid.shift_coordinates(shift=(1 * ureg.m, 0 * ureg.m, 1 * ureg.s))
    with pytest.raises(ValueError):
        grid.scale_coordinates(scale=(3, 2, np.inf))
    with pytest.raises(TypeError):
        grid.z = np.zeros(5)
    np.testing.assert_allclose(x.m_as("um")[:, 0], [-1, 0, 1, 2, 3], atol=1e-14)
    grid.shift_coordinates(shift=(1 * ureg.um, 0 * ureg.mm, 0 * ureg.m))
    np.testing.assert_allclose(x.m_as("um")[:, 0], [0, 1, 2, 3, 4], atol=1e-14)
    restored = pickle.loads(pickle.dumps(grid))
    assert restored.is_structured and not restored.is_3D
    np.testing.assert_allclose(restored.x.magnitude, x.magnitude)


def test_native_angle_units():
    """Convert degrees while rejecting bare and dimensionless angles."""
    grid = CylindricalCoordinates(rho=2 * ureg.um, phi=[0, 90] * ureg.degree, z=0 * ureg.m)
    np.testing.assert_allclose(grid.to_cartesian().y.m_as("um"), [0, 2])
    with pytest.raises(ValueError):
        grid.phi = 1 * ureg.dimensionless
    with pytest.raises(TypeError):
        grid.phi = 90
    np.testing.assert_allclose(pickle.loads(pickle.dumps(grid)).phi.magnitude, [0, np.pi / 2])
