"""Unit-aware mode fields and integrated modal observables.

Analytical fields have an arbitrary overall amplitude. Attaching V/m and A/m
expresses the solver's electric/magnetic convention; absolute optical power
requires choosing an amplitude normalization.
"""

import math
from types import SimpleNamespace
import numpy as np
from PyFiberModes import HE11, _solver
from PyFiberModes.coordinates import CartesianCoordinates, CylindricalCoordinates  # noqa: F401
from PyFiberModes.units import Angle, Length, c, epsilon_0, mu_0, quantity, scalar, ureg


def radial_quantities(*, vectors):
    """Attach field units to cylindrical component containers (not positions)."""
    return tuple(
        SimpleNamespace(
            **{name: quantity(value, unit) for name, value in zip(("rho", "phi", "z"), vector, strict=True)}
        )
        for vector, unit in zip(vectors, ("volt / meter", "ampere / meter"), strict=True)
    )


class Field:
    """Sample an optical mode over a grid with a length-valued half-width."""

    def __init__(self, *, fiber, mode, limit: Length, n_point: int = 101):
        """Convert the sampling limit to SI and initialize numerical fields."""
        if n_point < 2:
            raise ValueError("n_point must be at least two")
        limit_si = scalar(limit, "meter", "limit")
        if not math.isfinite(limit_si) or limit_si <= 0:
            raise ValueError("limit must be positive and finite")
        self.fiber = fiber
        self.mode = mode
        self._limit = limit_si
        self._side = n_point
        self._profile = None
        self._signature = None
        self._coordinates = None

    def _cache(self):
        """Share native field data across angles until the engine changes."""
        engine = self.fiber._engine
        signature = (engine, self.mode)
        if self._signature != signature:
            self.fiber.solve_effective_index(mode=self.mode).unwrap()
            self._profile = _solver.FieldCache(engine, self.mode, self._limit, self._side)
            self._signature = signature
        return self._profile

    def _grid(self, *, phi=0., theta=0.):
        """Return the sampled grid at the given phase and rotation in radians."""
        return self._cache().grid(phi, theta)

    @property
    def limit(self):
        """Grid half-width in meters."""
        return quantity(self._limit, "meter")

    @property
    def n_point(self):
        """Number of grid points along each axis."""
        return self._side

    @property
    def cartesian_coordinates(self):
        """Sample positions as length-valued Cartesian coordinates."""
        if self._coordinates is None:
            self._coordinates = CartesianCoordinates.generate_from_square(length=2*self.limit, n_points=self.n_point)
        return self._coordinates

    @property
    def cylindrical_coordinates(self):
        """Sample positions in cylindrical coordinates."""
        return self.cartesian_coordinates.to_cylindrical()

    def get_components(
        self,
        *,
        components=("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"),
        phi: Angle = 0 * ureg.radian,
        theta: Angle = 0 * ureg.radian,
    ):
        """Return independent component arrays with physical units.

        Parameters
        ----------
        components : iterable of str
            Cartesian, cylindrical, magnitude or polarization component names.
        phi : Angle
            Offset of the azimuthal dependence in radians.
        theta : Angle
            Active transverse polarization rotation about the positive z axis.

        Returns
        -------
        dict
            Arrays of shape (n_point, n_point) in V/m, A/m or radians.
        """
        grid = self._grid(phi=scalar(phi, "radian", "phi"), theta=scalar(theta, "radian", "theta"))
        return {name: quantity(grid.component(name), _component_unit(name)) for name in components}

    def get_azimuthal_dependency(self, *, phi: Angle, dependency_type: str):
        """Evaluate dimensionless sine/cosine angular dependencies."""
        if dependency_type not in ("f", "g"):
            raise ValueError("dependency_type must be 'f' or 'g'")
        values = _solver.angular(order=self.mode.nu, angle=self.cylindrical_coordinates.phi.magnitude,
                                 phase=scalar(phi, "radian", "phi"), sine=dependency_type == "g")
        return quantity(values, "dimensionless")

    def get_effective_area(self):
        """Return effective mode area in square meters."""
        return quantity(self._grid().effective_area, "meter ** 2")

    def get_integrale_square(self, *, array):
        """Integrate a quantity-valued squared field over the sample area."""
        if not hasattr(array, "units"):
            raise TypeError("array must be a pint Quantity")
        return quantity(
            _solver.squared_norm(np.asarray(array.magnitude)) * (2*self._limit/(self._side-1))**2,
            array.units**2 * ureg.meter**2,
        )

    def get_intensity(self):
        """Return the solver's integrated electric intensity in square volts."""
        index = self.fiber.get_effective_index(mode=self.mode)
        reference = self.fiber.get_effective_index(mode=HE11)
        return quantity(self._grid().transverse, "volt ** 2") * index/reference

    def get_normalization_constant(self):
        """Return the field's power normalization constant in watts."""
        index = self.fiber.get_effective_index(mode=self.mode).magnitude
        return quantity(.5*epsilon_0*c*index*self._grid().transverse, "watt")

    def get_poynting_vector(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Return Cartesian power flux components in watts per square meter."""
        grid = self._grid(phi=scalar(phi, "radian", "phi"), theta=scalar(theta, "radian", "theta"))
        return tuple(quantity(value, "watt / meter ** 2") for value in grid.poynting())

    def get_power(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Return integrated longitudinal power in watts."""
        grid = self._grid(phi=scalar(phi, "radian", "phi"), theta=scalar(theta, "radian", "theta"))
        return quantity(grid.power, "watt")

    def get_confinement_factor(self, *, radius: Length):
        """Return the dimensionless fraction of electric energy within radius."""
        return quantity(
            self._grid().confinement(scalar(radius, "meter", "radius")), "dimensionless"
        )

    def overlap(self, *, other):
        """Return the dimensionless normalized electric-field overlap."""
        from PyFiberModes.propagation import overlap

        return overlap(field_a=self, field_b=other)

    @property
    def electric(self):
        """Cartesian electric components in V/m, each shaped (n_point, n_point)."""
        return tuple(self.get_components(components=("Ex", "Ey", "Ez")).values())

    @property
    def magnetic(self):
        """Cartesian magnetic components in A/m, each shaped (n_point, n_point)."""
        return tuple(self.get_components(components=("Hx", "Hy", "Hz")).values())

    @property
    def energy_density(self):
        """Time-averaged energy in J/m³ for real, nondispersive media."""
        fiber = self.fiber
        geometry = fiber._snapshot()
        return quantity(self._grid().energy(geometry, epsilon_0, mu_0), "joule/meter**3")

    def normalize(self, *, power):
        """Scale E and H in place to the requested forward power on this grid.

        Parameters
        ----------
        power : Quantity
            Positive optical power. Geometry changes reset normalization.

        Returns
        -------
        Field
            This field with a common real amplitude multiplier.
        """
        target = scalar(power, "watt", "power")
        self._cache().normalize(target)
        return self

    def get_stokes_parameters(self):
        """Return S0 through S3 in V²/m² using S3 = -2 Im(Ex Ey*)."""
        return tuple(quantity(value, "volt**2 / meter**2") for value in self._grid().stokes())

    def integrate(self, *, region="all", density=None):
        """Integrate a sampled density over a layer or the full Cartesian grid.

        Parameters
        ----------
        region : str
            Layer name or "all".
        density : Quantity, optional
            Grid-shaped values. Defaults to longitudinal power flux.

        Returns
        -------
        Quantity
            Integrated density times area, in watts for the default flux.
        """
        if density is None and region == "all":
            return self.get_power()
        if density is None:
            density = self.get_poynting_vector()[2]
        if not hasattr(density, "units") or density.shape != (self._side, self._side):
            raise ValueError("density must be a quantity matching the field grid")
        inner, outer = 0., math.inf
        if region != "all":
            layer = self.fiber[self.fiber.layer_names.index(region)]
            inner, outer = layer.radius_in.magnitude, layer.radius_out.magnitude
        value = self._grid().integrate(density.magnitude, inner, outer)
        return quantity(value if np.iscomplexobj(density.magnitude) else value.real, density.units * ureg.meter**2)

    def coupling_efficiency(self, *, other):
        """Return squared normalized electric overlap in the scalar approximation."""
        return abs(self.overlap(other=other))**2

    def project_onto(self, *, basis):
        """Return least-squares coefficients for normalized electric fields."""
        coefficients = self._grid().project([field._grid() for field in basis])
        return quantity(np.asarray(coefficients, dtype=complex), "dimensionless")

    def nonlinear_coefficient(self, *, nonlinear_index):
        """Return scalar Kerr gamma in 1/(W m) for uniform n2 in m²/W."""
        coefficient = scalar(nonlinear_index, "meter**2/watt", "nonlinear_index")
        return quantity(self._grid().nonlinear(coefficient, self.fiber.wavelength.magnitude), "1/watt/meter")

    @property
    def poynting_vector(self):
        """Cartesian time-averaged flux arrays in W/m²."""
        return self.get_poynting_vector()

    @property
    def effective_area(self):
        """Electric effective area in m²."""
        return self.get_effective_area()

    @property
    def confinement_factor(self):
        """Electric intensity fraction inside the first interface."""
        return self.get_confinement_factor(radius=self.fiber.first_layer.radius_out)

    @property
    def polarization(self):
        """Local transverse electric orientation in radians."""
        return self.Epol()

    def plot(self, *, plot_type=(), show=True, save_filename=None, components=None,
             representation="auto", show_interfaces=False):
        """Plot selected numerical field components using the optional backend."""
        from PyFiberModes.plotting import plot_field
        return plot_field(field=self, plot_type=plot_type if components is None else components,
                          show=show, save_filename=save_filename, representation=representation,
                          show_interfaces=show_interfaces)


def _component_unit(name):
    """Return the SI field or polarization unit for a named component."""
    if name.endswith("pol"):
        return "radian"
    return "volt / meter" if name.startswith("E") else "ampere / meter"


def _component_method(name):
    """Expose one native field component with TypedUnit angles and output."""
    def method(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Evaluate a field component at quantity-valued phase and rotation angles."""
        grid = self._grid(phi=scalar(phi, "radian", "phi"), theta=scalar(theta, "radian", "theta"))
        return quantity(grid.component(name), _component_unit(name))

    method.__name__ = name
    return method


for _name in (
    "Ex",
    "Ey",
    "Ez",
    "Er",
    "Ephi",
    "Et",
    "Epol",
    "Emod",
    "Hx",
    "Hy",
    "Hz",
    "Hr",
    "Hphi",
    "Ht",
    "Hpol",
    "Hmod",
):
    setattr(Field, _name, _component_method(_name))
