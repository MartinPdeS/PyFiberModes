"""Constrained inverse design for layered fibers."""

from dataclasses import dataclass
from typing import Callable, Sequence
from copy import deepcopy
from secrets import randbits
import numpy as np
from PyFiberModes import _solver
from PyFiberModes.units import MODAL_UNITS, Quantity, in_units, ureg
from PyFiberModes.exceptions import ConvergenceError


@dataclass(frozen=True, kw_only=True)
class _LayerVariable:
    """Identify a built-in index or shared interface setter."""

    layer: int
    radius: bool

    def __call__(self, fiber, value):
        """Apply one quantity-valued parameter to a candidate."""
        if self.radius:
            fiber.layers[self.layer].radius_out = value
            fiber.layers[self.layer + 1].radius_in = value
        else:
            fiber.layers[self.layer].refractive_index = value


@dataclass(frozen=True, kw_only=True)
class DesignParameter:
    """Describe one bounded scalar fiber design variable.

    Parameters
    ----------
    name : str
        Stable name used in optimization results.
    bounds : tuple of float
        Inclusive lower and upper bounds.
    setter : callable
        Function accepting ``(fiber, value)`` and mutating a candidate fiber.
    """

    name: str
    bounds: tuple[float | Quantity, float | Quantity]
    setter: Callable[[object, float], None]

    @classmethod
    def layer_radius(cls, *, layer: int, bounds: tuple[float | Quantity, float | Quantity]):
        """Create a parameter controlling a layer interface radius.

        Parameters
        ----------
        layer : int
            Inner layer index whose outer radius is varied.
        bounds : tuple of float
            Lower and upper radius bounds as length quantities.

        Returns
        -------
        DesignParameter
            Radius design variable that keeps adjacent interfaces continuous.
        """

        for bound in bounds:
            in_units(value=bound, unit="meter", name="bounds", shape=(), finite=False)
        return cls(name=f"layer_{layer}_radius", bounds=bounds, setter=_LayerVariable(layer=layer, radius=True))

    @classmethod
    def layer_index(cls, *, layer: int, bounds: tuple[float | Quantity, float | Quantity]):
        """Create a parameter controlling one layer refractive index.

        Parameters
        ----------
        layer : int
            Layer index to modify.
        bounds : tuple of float
            Lower and upper bounds as dimensionless index quantities.

        Returns
        -------
        DesignParameter
            Refractive-index design variable.
        """
        for bound in bounds:
            in_units(value=bound, unit="dimensionless", name="bounds", shape=(), finite=False)
        return cls(
            name=f"layer_{layer}_index",
            bounds=bounds,
            setter=_LayerVariable(layer=layer, radius=False),
        )


@dataclass(frozen=True, kw_only=True)
class DesignResult:
    """Store the outcome of a fiber optimization.

    Parameters
    ----------
    fiber : Fiber
        Optimized copy of the input fiber.
    parameters : dict of str to float
        Best value for each named design parameter.
    objective : float
        Final penalized objective value.
    success : bool
        Whether the numerical optimizer reported convergence.
    message : str
        Optimizer termination message.
    evaluations : int
        Number of objective evaluations.
    """

    fiber: object
    parameters: dict[str, float | Quantity]
    objective: float
    success: bool
    message: str
    evaluations: int


def _minimize(*, loss, bounds, method, options, native_loss=None):
    """Select a native box optimizer or preserve unsupported SciPy options.

    Parameters
    ----------
    loss : callable
        Penalized objective in physical coordinates.
    native_loss : _solver.ModalLoss, optional
        Fully native objective on the normalized unit cube.
    bounds : sequence of pairs
        Lower and upper magnitudes in each parameter's original unit.
    method : str
        Requested optimization algorithm.
    options : dict
        Solver controls. Native tolerances use the corresponding bound units.

    Returns
    -------
    tuple
        Best coordinates, loss, convergence status, message and evaluation count.
    """
    supported = {
        "bounded": {"maxiter", "xatol"},
        "Nelder-Mead": {"maxiter", "xatol", "fatol"},
        "differential_evolution": {"maxiter", "popsize", "seed", "tol", "atol", "polish",
                                   "recombination", "mutation", "strategy"},
    }
    limits = np.asarray(bounds, dtype=float)
    lower, upper = limits.T
    if np.any(lower > upper) or np.any(np.isnan(limits)):
        raise ValueError("invalid design bounds")
    if method == "bounded" and (len(bounds) != 1 or not np.isfinite(limits).all()
                                or options.keys() - supported["bounded"]):
        raise ValueError("bounded requires one finite interval and accepts xatol and maxiter")
    seed = options.get("seed")
    if (method not in supported or options.keys() - supported[method]
            or options.get("strategy", "best1bin") != "best1bin"
            or (seed is not None and not isinstance(seed, (int, np.integer)))
            or not np.isfinite(limits).all()):
        try:
            from scipy.optimize import differential_evolution, minimize
        except ModuleNotFoundError as error:
            if error.name != "scipy":
                raise
            raise ImportError("This optimizer configuration requires PyFiberModes[scipy]") from error

        if method == "differential_evolution":
            result = differential_evolution(loss, bounds=bounds, **options)
        else:
            result = minimize(loss, x0=limits.mean(axis=1), bounds=bounds, method=method, options=options)
        return result.x, result.fun, result.success, result.message, result.nfev

    active = upper > lower
    if not active.any():
        value = loss(lower)
        return lower, value, np.isfinite(value), "All coordinates fixed", 1
    width = (upper - lower)[active]
    if not np.isfinite(width).all():
        raise ValueError("design intervals exceed floating point range")

    def physical(point):
        """Map normalized free coordinates into physical bounds including fixed axes."""
        coordinates = lower.copy()
        coordinates[active] += width * point
        return np.clip(coordinates, lower, upper)

    mutation = options.get("mutation", (0.5, 1.0))
    low, high = (mutation, mutation) if np.isscalar(mutation) else sorted(mutation)
    tolerance = (float(options["xatol"])/width if "xatol" in options
                 else np.full(width.size, 1e-8))
    point, value, success, evaluations = _solver.minimize(
        objective=native_loss if native_loss is not None else lambda point: loss(physical(point)), method=method,
        tolerance=tolerance, iterations=options.get("maxiter", 1000),
        ftol=options.get("fatol", 1e-8), population=options.get("popsize", 15),
        seed=randbits(32) if seed is None else int(seed),
        relative=options.get("tol", 0.01), absolute=options.get("atol", 0.0),
        crossover=options.get("recombination", 0.7), low=low, high=high,
        polish=options.get("polish", True),
    )
    message = "Converged" if success else "Iteration budget exhausted"
    if not np.isfinite(value):
        message = "No finite objective found"
    return physical(point), value, success, message, evaluations


def optimize_fiber(
    *,
    fiber,
    parameters: Sequence[DesignParameter],
    objective: Callable[[object], float],
    constraints: Sequence[Callable[[object], float]] = (),
    method: str = "differential_evolution",
    penalty: float = 1e12,
    options: dict | None = None,
) -> DesignResult:
    """Minimize an arbitrary fiber objective with inequality constraints.

    Parameters
    ----------
    fiber : Fiber
        Fiber used as an immutable design template.
    parameters : sequence of DesignParameter
        Variables exposed to the optimizer.
    objective : callable
        Scalar function evaluated on each candidate fiber.
    constraints : sequence of callable, optional
        Inequality functions that are non-negative when satisfied.
    method : str, optional
        Native differential_evolution, Nelder-Mead or bounded (one variable).
        Other minimize methods and extended options use SciPy.
    penalty : float, optional
        Quadratic penalty multiplier for constraint violations.
    options : dict, optional
        Native methods accept maxiter. Local methods accept xatol in the
        units of the first bound of each parameter. Nelder-Mead accepts
        fatol. Differential evolution accepts seed, popsize, mutation,
        recombination, tol, atol and polish (local simplex refinement).

    Returns
    -------
    DesignResult
        Optimized fiber and numerical termination information.

    Raises
    ------
    ValueError
        If no design parameters are supplied.

    Notes
    -----
    The input fiber is never modified.
    """
    if not parameters:
        raise ValueError("at least one design parameter is required")
    template = deepcopy(fiber)
    shared_geometry = isinstance(getattr(template, "_geometry", None), _solver.FiberGeometry)
    built_in = shared_geometry and all(isinstance(parameter.setter, _LayerVariable) for parameter in parameters)

    def build(values):
        """Construct a candidate fiber from optimizer coordinates."""
        candidate = deepcopy(template)
        if built_in:
            # Validate the final stack together. A valid outward move may cross
            # the old position of an interface that is also moving outward.
            geometry = candidate._geometry
            radii, indices = geometry.boundaries, geometry.indices
            for parameter, value in zip(parameters, values):
                variable = parameter.setter
                unit = "meter" if variable.radius else "dimensionless"
                axis = radii if variable.radius else indices
                if variable.radius and variable.layer in (-1, len(radii) - 1):
                    raise ValueError("the exterior has no finite outer interface")
                axis[variable.layer] = ureg.Quantity(float(value), parameter.bounds[0].units).m_as(unit)
            updated = _solver.FiberGeometry(geometry.wavelength)
            for name, radius, index in zip(geometry.names, radii, indices):
                updated.append(name, radius, index)
            candidate._geometry = updated
            return candidate
        for parameter, value in zip(parameters, values):
            parameter.setter(
                candidate,
                ureg.Quantity(float(value), parameter.bounds[0].units)
                if isinstance(parameter.bounds[0], Quantity)
                else float(value),
            )
        return candidate

    def loss(values):
        """Evaluate the penalized objective for optimizer coordinates."""
        candidate = build(values)
        margins = [float(rule(candidate)) for rule in constraints]
        if not all(np.isfinite(margins)):
            return np.inf
        violation = sum(max(0.0, -margin) ** 2 for margin in margins)
        value = float(objective(candidate)) + penalty * violation
        return value if np.isfinite(value) else np.inf

    bounds = [
        tuple(
            in_units(value=bound, unit=parameter.bounds[0].units, name="bounds", shape=(), finite=False).magnitude
            for bound in parameter.bounds
        )
        if isinstance(parameter.bounds[0], Quantity)
        else parameter.bounds
        for parameter in parameters
    ]
    if not np.isfinite(penalty) or penalty < 0:
        raise ValueError("penalty must be finite and nonnegative")
    native_loss = None
    if isinstance(objective, _ModalObjective) and not constraints:
        native_loss = objective.compile(fiber=template, parameters=parameters)
    coordinates, value, success, message, evaluations = _minimize(
        loss=loss, bounds=bounds, method=method, options=dict(options or {}), native_loss=native_loss
    )
    best = build(coordinates)
    if success and any(not float(rule(best)) >= -1e-9 for rule in constraints):
        success = False
        message = "Best design violates an inequality constraint"
    return DesignResult(
        fiber=best,
        parameters={
            parameter.name: ureg.Quantity(float(value), parameter.bounds[0].units)
            if isinstance(parameter.bounds[0], Quantity)
            else float(value)
            for parameter, value in zip(parameters, coordinates)
        },
        objective=float(value),
        success=bool(success and np.isfinite(value)),
        message=str(message),
        evaluations=int(evaluations),
    )


@dataclass(frozen=True, kw_only=True)
class ModalTarget:
    """One unit-aware design target with a strictly positive error scale.

    Parameters
    ----------
    mode : Mode
        Guided mode to optimize.
    metric : str
        Fiber modal method suffix.
    value, tolerance : Quantity
        Desired value and scale used to nondimensionalize the error.
    """

    mode: object
    metric: str
    value: Quantity
    tolerance: Quantity

    def __post_init__(self):
        """Check target dimensions against the public modal API."""
        unit = MODAL_UNITS[self.metric]
        in_units(value=self.tolerance, unit=unit, name="tolerance", shape=(), positive=True)
        in_units(value=self.value, unit=unit, name="value", shape=())


@dataclass(frozen=True, kw_only=True)
class _ModalObjective:
    """Prepare dimensionless residuals for native or custom design parameters."""

    targets: tuple[ModalTarget, ...]

    def compile(self, *, fiber, parameters):
        """Snapshot SI bounds and target tolerances once for a built-in fit."""
        if not hasattr(fiber, "_geometry") or not all(isinstance(p.setter, _LayerVariable) for p in parameters):
            return None
        model = fiber
        if model.n_layer > 3 and any(t.metric.startswith("mode_cutoff") for t in self.targets):
            return None
        variables = []
        for parameter in parameters:
            variable = parameter.setter
            if variable.layer < 0:
                return None
            unit = "meter" if variable.radius else "dimensionless"
            lower, upper = (bound.m_as(unit) for bound in parameter.bounds)
            variables.append((variable.layer, variable.radius, lower, upper))
        targets = [
            (target.mode, target.metric, target.value.m_as(MODAL_UNITS[target.metric]),
             target.tolerance.m_as(MODAL_UNITS[target.metric]))
            for target in self.targets
        ]
        settings = model.analysis.settings
        return _solver.ModalLoss(
            fiber=model._snapshot(), variables=variables,
            targets=targets, tolerance=settings.tolerance, spacing=settings.effective_index_step,
            budget=settings.max_iterations, wavelength=model._geometry.wavelength,
        )

    def __call__(self, candidate):
        """Evaluate custom candidates and independently check the final fiber."""
        try:
            errors = [((getattr(candidate, "get_" + target.metric)(mode=target.mode)-target.value)
                       /target.tolerance).to("dimensionless").magnitude for target in self.targets]
        except ConvergenceError:
            return np.inf
        return float(np.sum(np.square(errors)))


def fit_modes(*, fiber, parameters, targets, **options):
    """Minimize summed squared normalized residuals of several modal targets.

    Parameters
    ----------
    fiber : Fiber
        Template at the design wavelength.
    parameters : sequence of DesignParameter
        Geometry or index variables.
    targets : sequence of ModalTarget
        Desired observables and their error scales.
    **options
        Additional optimize_fiber arguments.

    Returns
    -------
    DesignResult
        Best fiber and optimizer diagnostics. Unguided final targets fail.
    """
    targets = tuple(targets)
    if not targets:
        raise ValueError("at least one target is required")

    objective = _ModalObjective(targets=targets)
    result = optimize_fiber(fiber=fiber, parameters=parameters, objective=objective, **options)
    if not np.isfinite(objective(result.fiber)):
        raise ConvergenceError("no design supports all targets")
    return result
