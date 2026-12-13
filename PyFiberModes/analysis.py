"""Mode discovery and parameter-sweep utilities."""

from dataclasses import dataclass
from copy import deepcopy
from typing import Callable, Iterable, Sequence
import numpy as np
from PyFiberModes import _solver
from PyFiberModes.exceptions import ConvergenceError, ValidationError
from PyFiberModes.mode import Mode
from PyFiberModes.units import Length, MODAL_UNITS, Quantity, in_units, ureg


_LENGTH_AXES = {"wavelength", "radius", "length"}


@dataclass(frozen=True, kw_only=True)
class ModeSweepResult:
    """Store modal quantities evaluated over a parameter sweep.

    Rows correspond to ``parameters`` and columns to ``modes``.  Missing or
    unguided solutions are represented by NaN.

    Parameters
    ----------
    parameter_name : str
        Name of the swept parameter.
    parameters : Quantity or numpy.ndarray
        One-dimensional values. Physical length axes require quantities.
    modes : tuple of Mode
        Modes represented by the columns of every value array.
    values : dict of str to numpy.ndarray
        Modal metrics shaped ``(n_parameters, n_modes)``.
    status : numpy.ndarray, optional
        Outcome for each parameter and mode, with the same shape as each metric.
    """

    parameter_name: str
    parameters: np.ndarray | Quantity
    modes: tuple[Mode, ...]
    values: dict[str, np.ndarray | Quantity]
    status: np.ndarray | None = None

    def __post_init__(self):
        """Validate physical axes even when constructing results directly."""
        if self.parameter_name in _LENGTH_AXES:
            in_units(value=self.parameters, unit="meter", name="parameters")

    def __getitem__(self, metric: str) -> np.ndarray:
        """Return the array associated with a metric name.

        Parameters
        ----------
        metric : str
            Metric key stored in :attr:`values`.

        Returns
        -------
        numpy.ndarray
            Metric values shaped ``(n_parameters, n_modes)``.
        """
        return self.values[metric]

    def for_mode(self, *, mode: Mode) -> dict[str, np.ndarray]:
        """Extract every metric for one mode.

        Parameters
        ----------
        mode : Mode
            Mode whose column is requested.

        Returns
        -------
        dict of str to numpy.ndarray
            Mapping from metric names to one-dimensional sweep values.
        """
        index = self.modes.index(mode)
        return {name: value[:, index] for name, value in self.values.items()}

    def as_records(self) -> list[dict[str, float | Mode]]:
        """Convert the dense result into row-oriented records.

        Returns
        -------
        list of dict
            One record for every parameter and mode combination.
        """
        return [
            {
                self.parameter_name: parameter,
                "mode": mode,
                **{name: array[i, j] for name, array in self.values.items()},
            }
            for i, parameter in enumerate(self.parameters)
            for j, mode in enumerate(self.modes)
        ]


def candidate_modes(
    *,
    families: Sequence[str] = ("LP",), max_nu: int = 6, max_m: int = 6
) -> tuple[Mode, ...]:
    """Generate a deterministic bounded set of mode candidates.

    Parameters
    ----------
    families : sequence of str, optional
        Mode families to enumerate.
    max_nu : int, optional
        Largest azimuthal order to include.
    max_m : int, optional
        Largest radial order to include.

    Returns
    -------
    tuple of Mode
        Candidates ordered by family, azimuthal order, and radial order.
    """
    if max_nu < 0 or max_m < 1:
        raise ValidationError("max_nu must be non-negative and max_m must be positive")
    modes = []
    for family in families:
        nus = (0,) if family in ("TE", "TM") else range(max_nu + 1)
        for nu in nus:
            if family in ("HE", "EH") and nu == 0:
                continue
            modes.extend(Mode(family=family, nu=nu, m=m) for m in range(1, max_m + 1))
    return tuple(modes)


def find_modes(*, fiber, families=("LP",), max_nu=6, max_m=6) -> tuple[Mode, ...]:
    """Find guided modes supported by a fiber.

    Parameters
    ----------
    fiber : Fiber
        Fiber on which effective indices are evaluated.
    families : sequence of str, optional
        Mode families to search.
    max_nu : int, optional
        Largest azimuthal order to test.
    max_m : int, optional
        Largest radial order to test.

    Returns
    -------
    tuple of Mode
        Candidates with finite effective indices between the cladding and
        maximum material indices.
    """
    candidates = candidate_modes(families=families, max_nu=max_nu, max_m=max_m)
    if isinstance(getattr(fiber, "_geometry", None), _solver.FiberGeometry):
        settings = fiber.analysis.settings
        selected = _solver.discover(
            fiber._snapshot(), candidates,
            settings.tolerance, settings.effective_index_step, settings.max_iterations,
        )
        return tuple(candidates[i] for i in selected)
    found = []
    for mode in candidates:
        try:
            effective_index = fiber.get_effective_index(mode=mode)
            guided = fiber.last_layer.refractive_index < effective_index <= fiber.maximum_index
            if np.isfinite(effective_index) and guided:
                found.append(mode)
        except ConvergenceError:
            continue
    return tuple(found)


def sweep_modes(
    *,
    fiber,
    parameters: Iterable[float],
    modes: Sequence[Mode] | None = None,
    parameter_name: str = "wavelength",
    setter: Callable | None = None,
    metrics: Sequence[str] = ("effective_index", "propagation_constant"),
    families=("LP",),
    max_nu=6,
    max_m=6,
    workers: int = 1,
) -> ModeSweepResult:
    """Evaluate modal metrics over wavelength or another scalar parameter.

    Parameters
    ----------
    fiber : Fiber
        Fiber used as the immutable sweep template.
    parameters : pint.Quantity or iterable of pint.Quantity
        Ordered parameter values with explicit units for public fibers.
    modes : sequence of Mode, optional
        Modes to evaluate. When omitted, modes are discovered automatically.
    parameter_name : str, optional
        Name recorded in the returned result.
    setter : callable, optional
        Function accepting ``(fiber, value)`` for non-wavelength sweeps.
    metrics : sequence of str, optional
        Suffixes of ``Fiber.get_<metric>`` methods to evaluate.
    families : sequence of str, optional
        Families used during automatic discovery.
    max_nu : int, optional
        Maximum discovered azimuthal order.
    max_m : int, optional
        Maximum discovered radial order.
    workers : int, optional
        Maximum native concurrency for wavelength sweeps. Custom setters
        and metrics outside the native solver use serial Python evaluation.

    Returns
    -------
    ModeSweepResult
        Dense arrays for each requested metric.

    Raises
    ------
    ValueError
        If ``parameters`` is empty or not one-dimensional, or when a custom
        parameter is requested without a setter.
    """
    if not isinstance(workers, (int, np.integer)) or workers < 1:
        raise ValueError("workers must be a positive integer")
    metrics = tuple(metrics)
    unit_aware = hasattr(fiber, "_geometry")
    parameter_unit = None
    length_axis = parameter_name in _LENGTH_AXES
    if unit_aware or length_axis:
        if isinstance(parameters, Quantity):
            parameter_unit = parameters.units
            if length_axis:
                in_units(value=parameters, unit="meter", name="parameters")
            parameters = np.asarray(parameters.magnitude, dtype=float)
        else:
            items = tuple(parameters)
            if not items:
                raise ValueError("parameters must be a non-empty one-dimensional sequence")
            parameter_unit = items[0].units if isinstance(items[0], Quantity) else "meter"
            parameters = np.asarray(
                [in_units(value=item, unit=parameter_unit, name="parameters").magnitude for item in items], dtype=float
            )
            if length_axis:
                ureg.Quantity(parameters, parameter_unit).to("meter")
    else:
        parameters = np.asarray(tuple(parameters), dtype=float)
    if parameters.ndim != 1 or not len(parameters):
        raise ValueError("parameters must be a non-empty one-dimensional sequence")
    if setter is None:
        if parameter_name != "wavelength":
            raise ValueError("a setter is required for non-wavelength sweeps")

        if unit_aware and GRID_METRICS.issuperset(metrics):
            requested = tuple(modes) if modes is not None else candidate_modes(families=families, max_nu=max_nu, max_m=max_m)
            if requested:
                coordinates = ureg.Quantity(parameters, parameter_unit)
                data = _sweep(
                    fiber=fiber, wavelengths=coordinates,
                    modes=requested, metrics=metrics, workers=workers,
                )
                selected = np.arange(len(requested))
                if modes is None:
                    # Preserve discovery order even for decreasing or repeated wavelengths.
                    guided = np.isfinite(data["effective_index"][0])
                    selected = np.flatnonzero(guided.any(axis=0))
                    selected = selected[np.argsort(guided[:, selected].argmax(axis=0), kind="stable")]
                values = {
                    metric: ureg.Quantity(data[metric][0][:, selected], MODAL_UNITS[metric]) for metric in metrics
                }
                return ModeSweepResult(parameter_name=parameter_name, parameters=coordinates, modes=tuple(requested[i] for i in selected),
                                       values=values, status=data["status"][0][:, selected])

        def setter(current_fiber, value):
            """Update wavelength for the default sweep behavior."""
            current_fiber.update_wavelength(wavelength=value)

    parameter_fibers = tuple(deepcopy(fiber) for _ in parameters)
    for parameter_fiber, parameter in zip(parameter_fibers, parameters, strict=True):
        setter(parameter_fiber, ureg.Quantity(parameter, parameter_unit) if parameter_unit is not None else parameter)

    if modes is None:
        discovered = []
        for parameter_fiber in parameter_fibers:
            for mode in find_modes(fiber=parameter_fiber, families=families, max_nu=max_nu, max_m=max_m):
                if mode not in discovered:
                    discovered.append(mode)
        modes = discovered
    modes = tuple(modes)
    values = {metric: np.full((len(parameters), len(modes)), np.nan) for metric in metrics}
    status = np.full((len(parameters), len(modes)), "converged", dtype="U32")
    for i, parameter_fiber in enumerate(parameter_fibers):
        if unit_aware:
            for j, mode in enumerate(modes):
                try:
                    status[i,j] = parameter_fiber.solve_effective_index(mode=mode).status
                except ConvergenceError:
                    status[i,j] = "failed"
        metric_functions = {metric: getattr(parameter_fiber, f"get_{metric}") for metric in metrics}
        for metric, metric_function in metric_functions.items():
            for j, mode in enumerate(modes):
                try:
                    value = metric_function(mode=mode)
                    values[metric][i, j] = (
                        (value.to(MODAL_UNITS[metric]).magnitude if unit_aware else value)
                        if np.isfinite(value)
                        else np.nan
                    )
                except ConvergenceError:
                    if status[i,j] == "converged":
                        status[i,j] = "metric_failed"
    if parameter_unit is not None:
        parameters = ureg.Quantity(parameters, parameter_unit)
    if unit_aware:
        values = {metric: ureg.Quantity(array, MODAL_UNITS[metric]) for metric, array in values.items()}
    return ModeSweepResult(parameter_name=parameter_name, parameters=parameters, modes=modes, values=values, status=status)


GRID_METRICS = frozenset({
    "effective_index", "normalized_beta", "propagation_constant", "phase_velocity",
    "group_index", "group_velocity", "group_velocity_dispersion", "dispersion", "S_parameter",
})


def _sweep(
    *, fiber, wavelengths: Length, modes, metrics, workers, scales=(1.,), spectral=False,
    relative_step=0.005, tracking="label", radial=False, side=81, limit=None, degeneracy=1e-9,
):
    """Prepare immutable SI inputs before releasing the GIL for a grid solve.

    Parameters
    ----------
    fiber : Fiber or callable
        Fixed fiber or a factory accepting a length quantity
        and returning a Fiber. Factory settings must be uniform.
    wavelengths, scales : Length, array-like
        One-dimensional vacuum wavelength quantities and radius multipliers.
    modes, metrics : sequence
        Mode identifiers and requested metric names.
    workers : int
        Maximum concurrent native workers, including the calling thread.
    spectral : bool
        Use wavelength derivatives with material reevaluation instead of
        frozen-index angular frequency derivatives.
    relative_step : float
        Coarse fractional wavelength spacing for material derivatives.
    tracking : str
        Label, index or overlap tracking.
    radial : bool
        Follow the radius scale axis when true.
    side : int
        Samples along each Cartesian field axis.
    limit : Length, optional
        Fixed field half-width.
    degeneracy : float
        Index tolerance for jointly aligned branches.

    Returns
    -------
    dict
        Owned arrays in scale, wavelength, mode order. Numerical values
        follow MODAL_UNITS. Failed roots have NaN values and a status.
    """
    if not 0 < relative_step < 0.25:
        raise ValueError("relative_step must be between zero and 0.25")
    wavelengths = np.asarray(in_units(value=wavelengths, unit="meter", name="wavelengths", positive=True).magnitude, dtype=float)
    if wavelengths.ndim != 1 or not wavelengths.size:
        raise ValueError("wavelengths must be a nonempty vector of positive finite lengths")
    snapshots = []
    if callable(fiber):
        offsets = (-4, -2, -1, 0, 1, 2, 4) if spectral else (0,)
        for wavelength in wavelengths:
            for offset in offsets:
                wave = ureg.Quantity(wavelength * (1 + offset * relative_step / 2), "meter")
                candidate = fiber(wave)
                snapshots.append(candidate._snapshot(wavelength=wave))
    else:
        candidate = fiber
        snapshots.append(fiber._snapshot())
    settings = candidate.analysis.settings
    data = _solver.sweep(
        fibers=snapshots, wavelengths=wavelengths, scales=scales, modes=modes,
        metrics=metrics, tolerance=settings.tolerance, spacing=settings.effective_index_step,
        budget=settings.max_iterations, workers=workers, spectral=spectral, relative_step=relative_step,
        tracking=tracking, radial=radial, side=side, degeneracy=degeneracy,
        limit=0. if limit is None else in_units(value=limit, unit="meter", name="limit", shape=(), positive=True).magnitude,
    )
    indices = data["effective_index"]
    status = np.asarray(data["status"], dtype="U32").reshape(indices.shape)
    for name in metrics:
        invalid = np.isnan(data[name]) if name == "mode_cutoff_wavelength" else ~np.isfinite(data[name])
        status[np.isfinite(indices) & invalid] = "metric_failed"
    data["status"] = status
    return data
