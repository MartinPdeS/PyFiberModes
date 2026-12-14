"""Unit-checked public fiber model backed by numerical SI solvers."""

import math
import numpy as np
from PyFiberModes import _solver, loader
from PyFiberModes.mode import HE11, LP01, Mode
from PyFiberModes.models import SolverSettings
from PyFiberModes.exceptions import ValidationError, ConvergenceError, UnsupportedGeometryError
from PyFiberModes.solver.results import SolverResult
from PyFiberModes.materials import DEFAULT_MATERIALS, MaterialRegistry
from PyFiberModes.units import Length, RefractiveIndex, Quantity, MODAL_UNITS, epsilon_0, mu_0, in_units, ureg


class Layer:
    """Unit-aware view of a numerical step-index layer.

    Radius and index assignments update the owning fiber and invalidate caches.
    """

    def __init__(self, *, fiber, layer):
        """Retain the owning fiber and its numerical layer."""
        self._fiber = fiber
        self._layer = layer

    @property
    def name(self):
        """Name assigned when the layer was added to the fiber."""
        return self._layer.name

    @property
    def position(self):
        """Zero-based radial order of this layer."""
        return self._layer.position

    @property
    def radius_in(self) -> Length:
        """Inner radius as a length quantity."""
        return ureg.Quantity(self._layer.radius_in, "meter")

    @radius_in.setter
    def radius_in(self, value: Length):
        """Update the inner radius in meters."""
        radius = in_units(value=value, unit="meter", name="radius_in", shape=(), nonnegative=True).magnitude
        self._layer.radius_in = radius

    @property
    def radius_out(self) -> Length:
        """Outer radius as a length quantity."""
        return ureg.Quantity(self._layer.radius_out, "meter")

    @radius_out.setter
    def radius_out(self, value: Length):
        """Update the outer radius in meters."""
        radius = in_units(value=value, unit="meter", name="radius_out", shape=(), positive=True, finite=False).magnitude
        if math.isnan(radius):
            raise ValueError("radius_out must be positive")
        self._layer.radius_out = radius

    @property
    def refractive_index(self) -> RefractiveIndex:
        """Dimensionless refractive index."""
        return ureg.Quantity(self._layer.refractive_index, "dimensionless")

    @refractive_index.setter
    def refractive_index(self, value: RefractiveIndex):
        """Update the refractive index."""
        index = in_units(value=value, unit="dimensionless", name="refractive_index", shape=(), positive=True).magnitude
        self._layer.refractive_index = index

    @property
    def wavelength(self) -> Length:
        """Wavelength shared with the owning fiber."""
        return self._fiber.wavelength

    @property
    def is_first_layer(self):
        """Whether this is the innermost layer."""
        return self._layer.is_first_layer

    @property
    def is_last_layer(self):
        """Whether this is the unbounded outer layer."""
        return self._layer.is_last_layer


class Fiber:
    """Multilayer fiber with explicit quantities for all physical parameters.

    Parameters
    ----------
    wavelength : TypedUnit.Length
        Positive finite vacuum wavelength, for example ``1550 * ureg.nanometer``.
    """

    def __init__(self, *, wavelength: Length):
        """Validate wavelength and initialize an empty numerical fiber."""
        wave = in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True)
        self._geometry = _solver.FiberGeometry(wave.magnitude)
        self._settings = SolverSettings()

    def __deepcopy__(self, memo):
        """Copy the geometry and settings with an independent empty cache."""
        return self.scale(factor=1.)

    @property
    def _engine(self):
        """Get the native engine for this geometry and solver configuration."""
        settings = self._settings
        return self._geometry.engine(math.sqrt(epsilon_0 / mu_0), settings.tolerance,
                                     settings.effective_index_step, settings.max_iterations)

    def _snapshot(self, *, wavelength: Length | None = None):
        """Copy the SI geometry before a GIL-free calculation."""
        wave = self._geometry.wavelength
        if wavelength is not None:
            wave = in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True).magnitude
        return self._geometry.snapshot(wave, math.sqrt(epsilon_0 / mu_0))

    @property
    def analysis(self):
        """Return modal analysis with unit-aware results and solver settings."""
        return ModalAnalysis(fiber=self)

    @property
    def fields(self):
        """Return a unit-aware field-construction service."""
        return FieldAnalysis(fiber=self)

    @property
    def geometry_signature(self):
        """Return an immutable numerical signature used for cache diagnostics."""
        return self._geometry.signature

    @property
    def wavelength(self) -> Length:
        """Vacuum wavelength in meters."""
        return ureg.Quantity(self._geometry.wavelength, "meter")

    @wavelength.setter
    def wavelength(self, value: Length):
        """Update wavelength consistently across all layers."""
        self.update_wavelength(wavelength=value)

    def update_wavelength(self, *, wavelength: Length) -> None:
        """Validate and update the wavelength, clearing numerical caches."""
        value = in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True).magnitude
        self._geometry.wavelength = value

    def add_layer(self, *, name: str, radius: Length, index: RefractiveIndex) -> None:
        """Add a layer with a length radius and a dimensionless index quantity."""
        radius_si = in_units(value=radius, unit="meter", name="radius", shape=(), positive=True, finite=False).magnitude
        if np.isnan(radius_si):
            raise ValueError(
                "radius must be positive; use infinity * ureg.meter for the outer layer"
            )
        index_si = in_units(value=index, unit="dimensionless", name="index", shape=(), positive=True).magnitude
        try:
            self._geometry.append(name, radius_si, index_si)
        except ValueError as error:
            raise ValidationError(str(error)) from error

    def initialize_layers(self) -> None:
        """Mark inner and outer layers and finalize solver geometry."""
        try:
            self._geometry.finish()
        except ValueError as error:
            raise ValidationError(str(error)) from error

    def clear_caches(self) -> None:
        """Invalidate cached numerical solutions."""
        self._geometry.invalidate()

    @property
    def layers(self):
        """Ordered unit-aware views of the step-index layers."""
        return [self[i] for i in range(self.n_layer)]

    def __getitem__(self, index):
        """Return a layer by its radial order."""
        return self.layers[index] if isinstance(index, slice) else Layer(fiber=self, layer=self._geometry.layer(index))

    @property
    def first_layer(self):
        """Innermost fiber layer."""
        return self[0]

    @property
    def last_layer(self):
        """Unbounded outermost fiber layer."""
        return self[-1]

    @property
    def penultimate_layer(self):
        """Layer immediately inside the outermost layer."""
        return self[-2]

    @property
    def n_layer(self):
        """Number of layers."""
        return len(self._geometry)

    @property
    def n_interface(self):
        """Number of interfaces."""
        return self.n_layer - 1

    @property
    def layer_names(self):
        """Names of the fiber layers."""
        return self._geometry.names

    @property
    def layer_radius(self):
        """Layer radii as a length array."""
        return ureg.Quantity(self._geometry.boundaries, "meter")

    @property
    def index_list(self):
        """Layer refractive indices as a dimensionless array."""
        return ureg.Quantity(self._geometry.indices, "dimensionless")

    @property
    def radius(self) -> Length:
        """Largest finite interface radius."""
        return ureg.Quantity(self._geometry.radius, "meter")

    @property
    def maximum_index(self) -> RefractiveIndex:
        """Largest material refractive index."""
        return ureg.Quantity(self._geometry.maximum_index, "dimensionless")

    @property
    def minimum_index(self) -> RefractiveIndex:
        """Smallest material refractive index."""
        return ureg.Quantity(self._geometry.minimum_index, "dimensionless")

    @property
    def V_number(self):
        """Dimensionless normalized frequency."""
        return ureg.Quantity(self._geometry.V_number, "dimensionless")

    @property
    def M_number(self):
        """Dimensionless approximate guided-mode count."""
        return ureg.Quantity(self._geometry.M_number, "dimensionless")

    def get_NA(self):
        """Return the dimensionless numerical aperture."""
        return ureg.Quantity(self._geometry.aperture, "dimensionless")

    def scale(self, *, factor: float):
        """Return an independent fiber scaled by a dimensionless factor."""
        scaled = type(self).__new__(type(self))
        scaled._geometry = self._geometry.scaled(float(factor))
        scaled._settings = self._settings
        return scaled

    def iterate_interfaces(self):
        """Yield adjacent unit-aware layer pairs."""
        from itertools import pairwise

        yield from pairwise(self.layers)

    def get_layer_at_radius(self, *, radius: Length):
        """Find the layer containing a length-valued radial position."""
        position = in_units(value=radius, unit="meter", name="radius", shape=(), finite=False)
        return self[self._geometry.locate(position.magnitude)]

    def get_index_at_radius(self, *, radius: Length):
        """Return the dimensionless refractive index at a radial position."""
        return self.get_layer_at_radius(radius=radius).refractive_index

    def get_index_profile(self, *, radius: Length):
        """Evaluate a dimensionless index profile at length-valued positions."""
        return ureg.Quantity(
            self._geometry.profile(in_units(value=radius, unit="meter", name="radius", finite=False).magnitude), "dimensionless"
        )

    def solve(self, *, mode, backend="analytical", limit: Length | None = None, samples=1200):
        """Return effective-index diagnostics for analytical or radial LP solves.

        Parameters
        ----------
        mode : Mode
            Candidate guided mode.
        backend : {"analytical", "radial"}
            Use the exact layer solver or scalar finite volumes.
        limit : Length, optional
            Outer radial boundary, defaulting to six finite fiber radii.
        samples : int
            Radial cell count.

        Returns
        -------
        SolverResult
            Effective index and numerical diagnostics.
        """
        if backend == "analytical":
            if limit is not None:
                in_units(value=limit, unit="meter", name="limit", shape=(), positive=True)
            return self.solve_effective_index(mode=mode)
        if backend != "radial":
            raise ValueError("unknown solver backend")
        from PyFiberModes.profiles import solve_profile
        return solve_profile(profile=lambda radius: self.get_index_profile(radius=radius), wavelength=self.wavelength,
                             mode=mode, limit=6*self.radius if limit is None else limit, samples=samples)

    def solve_effective_index(self, *, mode):
        """Return solver diagnostics with a quantity-valued effective index."""
        if not isinstance(mode, Mode):
            raise ValidationError("mode must be a Mode instance")
        root = self._engine.solve(mode=mode)
        if self._settings.raise_on_failure and root.status != "converged":
            raise ConvergenceError(f"{mode} {root.status.replace('_', ' ')}")
        return _result(root=root, mode=mode)

    def get_propagation_constant_from_omega(self, *, mode, omega: Quantity):
        """Evaluate propagation at a trial frequency with frozen indices.

        Parameters
        ----------
        mode : Mode
            Guided branch.
        omega : Quantity
            Positive angular frequency in radians per second.

        Returns
        -------
        Quantity
            Propagation constant in inverse meters.
        """
        beta = self._engine.beta_at(mode, in_units(value=omega, unit="radian / second", name="omega", shape=()).magnitude)
        return ureg.Quantity(beta, "1/meter")

    def get_wavelength_from_V0(self, *, normalized_frequency):
        """Convert a dimensionless V-number to a vacuum wavelength.

        Parameters
        ----------
        normalized_frequency : float
            Nonnegative V-number. Zero gives an infinite wavelength.

        Returns
        -------
        Length
            Vacuum wavelength for the current indices.
        """
        value = float(normalized_frequency)
        if value < 0 or math.isnan(value):
            raise ValueError("V-number must be nonnegative")
        return ureg.Quantity(self._engine.from_v(value), "meter")

    def get_U_parameter(self, *, mode):
        """Return the dimensionless transverse core parameter for two layers."""
        if self.n_layer != 2:
            raise UnsupportedGeometryError("U-parameter calculations require exactly two layers")
        return ureg.Quantity(self._engine.u(mode), "dimensionless")

    def get_mode_field(self, *, mode, limit: Length = None, n_point: int = 101):
        """Sample a field on a grid with an optional length-valued half-width."""
        from PyFiberModes.field import Field

        return Field(
            fiber=self,
            mode=mode,
            limit=self.radius * 5.5 if limit is None else limit,
            n_point=n_point,
        )

    def get_radial_field(self, *, mode, radius: Length):
        """Return electric (V/m) and magnetic (A/m) cylindrical components."""
        return self.get_radial_fields(mode=mode, radius=in_units(value=radius, unit="meter", name="radius", shape=()))

    def get_radial_fields(self, *, mode, radius: Length):
        """Return electric and magnetic components over a length-valued array."""
        from PyFiberModes.field import radial_quantities

        positions = np.asarray(in_units(value=radius, unit="meter", name="radius").magnitude, dtype=float)
        try:
            fields = self._engine.fields(mode, positions.ravel())
        except RuntimeError as error:
            raise ConvergenceError(str(error)) from error
        return radial_quantities(vectors=fields.reshape((2, 3, *positions.shape)))

    def get_radial_field_norm(self, *, mode, radius: Length):
        """Return the electric-field norm in volts per meter."""
        electric, _ = self.get_radial_field(mode=mode, radius=radius)
        return np.sqrt(electric.rho**2 + electric.phi**2 + electric.z**2)

    def does_mode_exist(self, *, mode_list):
        """Return existence flags for the supplied modes."""
        return [self.solve_effective_index(mode=mode).converged for mode in mode_list]

    def find_modes(self, *, families=("LP",), max_nu=6, max_m=6):
        """Discover guided modes within the requested search bounds."""
        from PyFiberModes.analysis import find_modes

        return find_modes(fiber=self, families=families, max_nu=max_nu, max_m=max_m)

    def print_data(self, *, data_type_list: list[str], mode_list: list):
        """Print modal quantities including their output units."""
        for data_type in data_type_list:
            print(f"{data_type} @ wavelength: {self.wavelength}")
            for mode in mode_list:

                try:
                    value = getattr(self, "get_" + data_type.lower())(mode=mode)
                except ConvergenceError:
                    value = ureg.Quantity(float("nan"), MODAL_UNITS[data_type.lower()])
                print(f"{mode}: {value}")

    def sweep(self, *, parameters=None, **kwargs):
        """Sweep wavelengths or a custom parameter, optionally tracking a taper.

        Parameters
        ----------
        parameters : Quantity, optional
            Original single-axis sweep values.
        **kwargs
            Pass radius_scale or tracking with explicit modes to request an
            ExperimentResult. Other calls retain the original sweep API.

        Returns
        -------
        ModeSweepResult or ExperimentResult
            Single-axis data or labeled scale, wavelength and branch arrays.
        """
        from PyFiberModes.analysis import sweep_modes
        from PyFiberModes.experiment import Experiment
        if "radius_scale" in kwargs or "tracking" in kwargs:
            if "radius_scale" in kwargs:
                kwargs.setdefault("axis", "radius_scale")
            metrics = kwargs.pop("metrics", ("effective_index", "propagation_constant"))
            workers = kwargs.pop("workers", 1)
            experiment = Experiment(fiber=self, wavelength=self.wavelength if parameters is None else parameters, **kwargs)
            return experiment.compute(metrics=metrics, workers=workers)
        if parameters is None:
            raise ValueError("supply parameters or radius_scale")
        return sweep_modes(fiber=self, parameters=parameters, **kwargs)


def _result(*, root, mode=None):
    """Translate native diagnostics into a solver result.

    Parameters
    ----------
    root : _solver.Root
        Native root and convergence diagnostics.
    mode : Mode, optional
        Mode associated with the search.

    Returns
    -------
    SolverResult
        Root location and absolute residual when available.
    """
    metadata = {"status": root.status}
    if math.isfinite(root.error):
        metadata["error_estimate"] = root.error
    message = root.status.replace("_", " ")
    return SolverResult(
        value=ureg.Quantity(root.value, "dimensionless") if root.status == "converged" else None,
        converged=root.status == "converged", iterations=root.iterations,
        residual=root.residual if math.isfinite(root.residual) else None,
        bracket=(root.lower, root.upper) if math.isfinite(root.lower) else None,
        message=f"{mode} {message}" if mode else message, metadata=metadata,
    )


def _modal_method(name, unit):
    """Expose a native scalar metric in its documented reporting unit."""
    def method(self, *, mode) -> Quantity:
        """Evaluate the requested modal property."""
        if not isinstance(mode, Mode):
            raise ValidationError("mode must be a Mode instance")
        if name.startswith("mode_cutoff") and self.n_layer > 3 and mode not in (LP01, HE11):
            raise UnsupportedGeometryError("cutoff requires two or three layers")
        value = self._engine.value(mode, name)
        if math.isnan(value):
            if self._settings.raise_on_failure and not name.startswith("mode_cutoff"):
                self.solve_effective_index(mode=mode)
            if name.startswith("group_") or name in ("dispersion", "S_parameter"):
                raise ConvergenceError(f"{name.replace('_', '-')} derivative failed for {mode}")
        return ureg.Quantity(value, unit)

    method.__name__ = f"get_{name}"
    method.__qualname__ = f"Fiber.{method.__name__}"
    method.__doc__ = f"""Calculate {name.replace('_', ' ')} for one mode.

    Parameters
    ----------
    mode : Mode
        Circular-fiber mode identifier.

    Returns
    -------
    Quantity
        Modal result in {unit}.
    """
    return method


for _name, _unit in MODAL_UNITS.items():
    setattr(Fiber, f"get_{_name}", _modal_method(_name, _unit))


def load_fiber(
    *,
    fiber_name: str,
    wavelength: Length,
    add_air_layer: bool = False,
    materials: MaterialRegistry = DEFAULT_MATERIALS,
) -> Fiber:
    """Load YAML geometry (stored in SI) at a length-valued vacuum wavelength."""
    fiber = Fiber(wavelength=wavelength)
    config = loader.load_fiber_as_dict(fiber_name=fiber_name, wavelength=wavelength, order="out-to-in", materials=materials)
    for layer in config["layers"].values():
        radius = layer.get("radius", 0)
        fiber.add_layer(name=layer["name"], radius=ureg.Quantity(radius if radius > 0 else math.inf, "meter"),
                        index=ureg.Quantity(layer["index"], "dimensionless"))
    if add_air_layer:
        fiber.add_layer(name="air", radius=ureg.Quantity(math.inf, "meter"), index=ureg.Quantity(1., "dimensionless"))
    fiber.initialize_layers()
    return fiber


def get_fiber_from_delta_and_V0(*, delta, V0, wavelength: Length, cladding_index: RefractiveIndex) -> Fiber:
    """Construct a two-layer step-index fiber.

    Parameters
    ----------
    delta, V0 : float
        Relative squared-index contrast and normalized frequency.
    wavelength : Length
        Vacuum wavelength.
    cladding_index : RefractiveIndex
        Dimensionless index of the unbounded exterior.

    Returns
    -------
    Fiber
        Fiber with the core index and radius determined by the inputs.
    """
    fiber = Fiber(wavelength=wavelength)
    index = in_units(value=cladding_index, unit="dimensionless", name="cladding_index", shape=(), positive=True)
    fiber._geometry.initialize_contrast(delta=float(delta), v=float(V0), cladding_index=index.magnitude)
    return fiber


class ModalAnalysis:
    """Unit-aware view of a fiber's cached numerical modal-analysis service."""

    def __init__(self, *, fiber):
        """Retain the owning fiber."""
        self.fiber = fiber

    @property
    def settings(self):
        """Numerical solver settings."""
        return self.fiber._settings

    @settings.setter
    def settings(self, value):
        """Update numerical solver settings and invalidate cached results."""
        if not isinstance(value, SolverSettings):
            raise TypeError("settings must be a SolverSettings instance")
        self.fiber._settings = value
        self.clear()

    @property
    def cache_size(self):
        """Number of cached modal results."""
        return self.fiber._geometry.cache_size

    def clear(self):
        """Discard cached modal results."""
        self.fiber.clear_caches()

    def effective_index(self, *, mode):
        """Return a dimensionless effective-index quantity."""
        return self.fiber.get_effective_index(mode=mode)

    def effective_index_result(self, *, mode):
        """Return unit-bearing effective-index solver diagnostics."""
        return self.fiber.solve_effective_index(mode=mode)

    def cutoff_result(self, *, mode):
        """Return unit-bearing normalized-cutoff solver diagnostics."""
        value = self.fiber.get_mode_cutoff_v0(mode=mode)
        valid = math.isfinite(value.magnitude)
        return SolverResult(value=value if valid else None, converged=valid,
                            message="converged" if valid else f"no cutoff solution for {mode}")


class FieldAnalysis:
    """Unit-aware field-construction service."""

    def __init__(self, *, fiber):
        """Retain the owning fiber."""
        self.fiber = fiber

    def mode_field(self, *, mode, limit: Length = None, n_point: int = 101):
        """Construct a field with a length-valued sampling limit."""
        return self.fiber.get_mode_field(mode=mode, limit=limit, n_point=n_point)
