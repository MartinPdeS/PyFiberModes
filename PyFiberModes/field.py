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
from PyFiberModes.units import Angle, Length, c, epsilon_0, mu_0, ureg, in_units


def radial_quantities(*, vectors):
    """Attach field units to cylindrical component containers (not positions)."""
    return tuple(
        SimpleNamespace(
            **{name: ureg.Quantity(value, unit) for name, value in zip(("rho", "phi", "z"), vector, strict=True)}
        )
        for vector, unit in zip(vectors, ("volt / meter", "ampere / meter"), strict=True)
    )


class Field:
    """Sample an optical mode over a grid with a length-valued half-width."""

    def __init__(self, *, fiber, mode, limit: Length, n_point: int = 101):
        """Convert the sampling limit to SI and initialize numerical fields."""
        if n_point < 2:
            raise ValueError("n_point must be at least two")
        limit_si = in_units(value=limit, unit="meter", name="limit", shape=(), positive=True).magnitude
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

    def _grid(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Return the sampled grid at the given phase and rotation."""
        return self._cache().grid(
            in_units(value=phi, unit="radian", name="phi", shape=()).magnitude,
            in_units(value=theta, unit="radian", name="theta", shape=()).magnitude,
        )

    @property
    def limit(self):
        """Grid half-width in meters."""
        return ureg.Quantity(self._limit, "meter")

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
        grid = self._grid(phi=phi, theta=theta)
        return {name: ureg.Quantity(grid.component(name), _component_unit(name)) for name in components}

    def get_azimuthal_dependency(self, *, phi: Angle, dependency_type: str):
        """Evaluate dimensionless sine/cosine angular dependencies."""
        if dependency_type not in ("f", "g"):
            raise ValueError("dependency_type must be 'f' or 'g'")
        values = _solver.angular(order=self.mode.nu, angle=self.cylindrical_coordinates.phi.magnitude,
                                 phase=in_units(value=phi, unit="radian", name="phi", shape=()).magnitude, sine=dependency_type == "g")
        return ureg.Quantity(values, "dimensionless")

    def get_effective_area(self):
        """Return effective mode area in square meters."""
        return ureg.Quantity(self._grid().effective_area, "meter ** 2")

    def get_integrale_square(self, *, array):
        """Integrate a quantity-valued squared field over the sample area."""
        if not hasattr(array, "units"):
            raise TypeError("array must be a pint Quantity")
        return ureg.Quantity(
            _solver.squared_norm(np.asarray(array.magnitude)) * (2*self._limit/(self._side-1))**2,
            array.units**2 * ureg.meter**2,
        )

    def get_intensity(self):
        """Return the solver's integrated electric intensity in square volts."""
        index = self.fiber.get_effective_index(mode=self.mode)
        reference = self.fiber.get_effective_index(mode=HE11)
        return ureg.Quantity(self._grid().transverse, "volt ** 2") * index/reference

    def get_normalization_constant(self):
        """Return the field's power normalization constant in watts."""
        index = self.fiber.get_effective_index(mode=self.mode).magnitude
        return ureg.Quantity(.5*epsilon_0*c*index*self._grid().transverse, "watt")

    def get_poynting_vector(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Return Cartesian power flux components in watts per square meter."""
        grid = self._grid(phi=phi, theta=theta)
        return tuple(ureg.Quantity(value, "watt / meter ** 2") for value in grid.poynting())

    def get_power(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Return integrated longitudinal power in watts."""
        grid = self._grid(phi=phi, theta=theta)
        return ureg.Quantity(grid.power, "watt")

    def get_confinement_factor(self, *, radius: Length):
        """Return the dimensionless fraction of electric energy within radius."""
        return ureg.Quantity(
            self._grid().confinement(in_units(value=radius, unit="meter", name="radius", shape=()).magnitude), "dimensionless"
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
        return ureg.Quantity(self._grid().energy(geometry, epsilon_0, mu_0), "joule/meter**3")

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
        target = in_units(value=power, unit="watt", name="power", shape=(), positive=True).magnitude
        self._cache().normalize(target)
        return self

    def get_stokes_parameters(self):
        """Return S0 through S3 in V²/m² using S3 = -2 Im(Ex Ey*)."""
        return tuple(ureg.Quantity(value, "volt**2 / meter**2") for value in self._grid().stokes())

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
        return ureg.Quantity(value if np.iscomplexobj(density.magnitude) else value.real, density.units * ureg.meter**2)

    def coupling_efficiency(self, *, other):
        """Return squared normalized electric overlap in the scalar approximation."""
        return abs(self.overlap(other=other))**2

    def project_onto(self, *, basis):
        """Return least-squares coefficients for normalized electric fields."""
        coefficients = self._grid().project([field._grid() for field in basis])
        return ureg.Quantity(np.asarray(coefficients, dtype=complex), "dimensionless")

    def nonlinear_coefficient(self, *, nonlinear_index):
        """Return scalar Kerr gamma in 1/(W m) for uniform n2 in m²/W."""
        coefficient = in_units(value=nonlinear_index, unit="meter**2/watt", name="nonlinear_index", shape=()).magnitude
        return ureg.Quantity(self._grid().nonlinear(coefficient, self.fiber.wavelength.magnitude), "1/watt/meter")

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

    def plot(
        self,
        *,
        plot_type=(),
        show=True,
        save_filename=None,
        components=None,
        representation="auto",
        show_interfaces=False,
    ):
        """Plot selected field components on the transverse grid.

        Parameters
        ----------
        plot_type : sequence of str, optional
            Component names to plot, such as ("Ex", "Hy").
        show : bool, optional
            Display the figure after rendering.
        save_filename : str or path-like, optional
            Save the figure to this path before displaying it.
        components : sequence of str, optional
            Component names to use in place of plot_type.
        representation : {"auto", "real", "imaginary", "magnitude", "phase"}, optional
            Auto uses magnitude for complex arrays and real values otherwise.
            Phase is expressed in radians.
        show_interfaces : bool, optional
            Draw dashed circles at the layer boundaries.

        Returns
        -------
        matplotlib.figure.Figure
            One map and colorbar per component, with spatial axes in µm.

        Raises
        ------
        ImportError
            If Matplotlib is unavailable.
        ValueError
            If no components are selected or the representation is unknown.
        """
        try:
            import matplotlib.pyplot as plt
            from matplotlib.colors import LinearSegmentedColormap
        except ImportError as error:
            raise ImportError(
                "Field plotting requires the optional plotting dependencies. "
                "Install them with `python -m pip install 'PyFiberModes[plotting]'`."
            ) from error

        names = plot_type if components is None else components
        if not names:
            raise ValueError("plot_type must contain at least one field component")
        transforms = {"real": np.real, "imaginary": np.imag, "magnitude": np.abs, "phase": np.angle}
        if representation not in (*transforms, "auto"):
            raise ValueError("invalid field representation")

        signed_palette = LinearSegmentedColormap.from_list("blue_black_red", ("#2455a4", "#000000", "#d73027"))
        fields = self.get_components(components=names)
        columns = min(3, len(fields))
        rows = math.ceil(len(fields) / columns)
        figure, axes = plt.subplots(
            rows, columns, squeeze=False, figsize=(4.4 * columns, 4 * rows), layout="constrained"
        )
        extent = self.limit.to("micrometer").magnitude
        for axis, (name, component) in zip(axes.flat, fields.items()):
            selected = representation
            if selected == "auto":
                selected = "magnitude" if np.iscomplexobj(component.magnitude) else "real"
            values = transforms[selected](component.magnitude)
            maximum = np.pi if selected == "phase" else float(np.max(np.abs(values))) or 1
            palette = {"phase": "twilight", "magnitude": "viridis"}.get(selected, signed_palette)
            image = axis.imshow(
                values,
                origin="lower",
                extent=(-extent, extent, -extent, extent),
                vmin=0 if selected == "magnitude" else -maximum,
                vmax=maximum,
                cmap=palette,
            )
            if show_interfaces:
                for layer in self.fiber.layers[:-1]:
                    radius = layer.radius_out.to("micrometer").magnitude
                    axis.add_patch(plt.Circle((0, 0), radius, fill=False, color="white", lw=0.8, ls="--"))
            axis.set(xlabel="x (µm)", ylabel="y (µm)", title=name)
            label = "rad" if selected == "phase" else f"{component.units:~}".replace(" ", "")
            figure.colorbar(image, ax=axis, shrink=0.75, label=label)

        for axis in list(axes.flat)[len(fields):]:
            axis.remove()
        if save_filename:
            figure.savefig(save_filename)
        if show:
            plt.show()
        return figure


def _component_unit(name):
    """Return the SI field or polarization unit for a named component."""
    if name.endswith("pol"):
        return "radian"
    return "volt / meter" if name.startswith("E") else "ampere / meter"


def _component_method(name):
    """Expose one native field component with TypedUnit angles and output."""
    def method(self, *, phi: Angle = 0 * ureg.radian, theta: Angle = 0 * ureg.radian):
        """Evaluate a field component at quantity-valued phase and rotation angles."""
        grid = self._grid(phi=phi, theta=theta)
        return ureg.Quantity(grid.component(name), _component_unit(name))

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
