"""Labeled radius and wavelength scans with optional electric-field tracking."""

from dataclasses import dataclass
import numpy as np
from PyFiberModes.exceptions import ConvergenceError
from PyFiberModes.fiber import load_fiber
from PyFiberModes.analysis import _sweep
from PyFiberModes.units import Length, MODAL_UNITS, in_units, ureg


@dataclass(frozen=True, kw_only=True)
class ExperimentResult:
    """Store quantities and diagnostics in (radius scale, wavelength, branch) order."""

    radius_scale: np.ndarray
    wavelength: Length
    modes: tuple
    values: dict
    status: np.ndarray
    assigned_mode: np.ndarray
    error_estimate: np.ndarray
    residual: np.ndarray
    iterations: np.ndarray
    overlap: np.ndarray
    phase: np.ndarray

    def __post_init__(self):
        """Require physical wavelengths on the result axis."""
        in_units(value=self.wavelength, unit="meter", name="wavelength", positive=True)

    def __getitem__(self, metric):
        """Return a quantity array for a computed metric."""
        return self.values[metric]

    def transitions(self, *, axis="wavelength", gap=1e-5):
        """Locate label changes, cutoffs and candidate avoided crossings.

        Parameters
        ----------
        axis : {"wavelength", "radius_scale"}
            Direction along which to compare neighboring samples.
        gap : float
            Largest index separation retained for local gap minima.

        Returns
        -------
        list of dict
            Grid locations and branch numbers. A minimum alone cannot
            distinguish a crossing from an avoided crossing.
        """
        if axis not in ("wavelength", "radius_scale") or not np.isfinite(gap) or gap < 0:
            raise ValueError("invalid scan direction or index gap")
        dimension = int(axis == "wavelength")
        indices = self.values["effective_index"].magnitude
        events = []
        for line in range(indices.shape[1 - dimension]):
            points = [(line, step) if dimension else (step, line) for step in range(indices.shape[dimension])]
            for step, point in enumerate(points[1:], 1):
                prior = points[step - 1]
                for branch in range(len(self.modes)):
                    key = (*point, branch)
                    previous = (*prior, branch)
                    if self.status[key] != self.status[previous]:
                        events.append(
                            dict(point=point, branches=(branch,), kind="status", status=self.status[key])
                        )
                    if self.assigned_mode[key] != self.assigned_mode[previous]:
                        events.append(dict(point=point, branches=(branch,), kind="assignment"))
                    if step + 1 == len(points):
                        continue
                    for other in range(branch):
                        before, current, after = [
                            abs(indices[location][branch] - indices[location][other])
                            for location in (prior, point, points[step + 1])
                        ]
                        if current <= gap and current < before and current <= after:
                            events.append(
                                dict(
                                    point=point,
                                    branches=(other, branch),
                                    kind="gap_minimum",
                                    gap=float(current),
                                )
                            )
        return events

    def to_xarray(self):
        """Return a labeled Dataset with units stored as variable attributes."""
        import xarray as xr

        dims = ("radius_scale", "wavelength", "mode")
        dataset = xr.Dataset(
            coords={
                "radius_scale": self.radius_scale,
                "wavelength": self.wavelength.magnitude,
                "mode": list(map(str, self.modes)),
            }
        )
        dataset.wavelength.attrs["units"] = str(self.wavelength.units)
        for name, value in self.values.items():
            dataset[name] = (dims, value.magnitude, {"units": str(value.units)})
        for name in (
            "status",
            "assigned_mode",
            "error_estimate",
            "residual",
            "iterations",
            "overlap",
            "phase",
        ):
            dataset[name] = (dims, getattr(self, name))
        dataset.phase.attrs["units"] = "radian"
        return dataset

    def to_dataframe(self):
        """Return a pandas table indexed by scale, wavelength and branch."""
        dataset = self.to_xarray()
        frame = dataset.to_dataframe()
        frame.attrs["units"] = {
            name: variable.attrs["units"]
            for name, variable in dataset.variables.items()
            if "units" in variable.attrs
        }
        return frame

    def to_netcdf(self, *, path):
        """Write labeled numerical values, units and status to NetCDF."""
        self.to_xarray().to_netcdf(path=path, engine="scipy")

    def plot(self, *, y, x="wavelength", color="mode", **options):
        """Draw mode curves, faceting over any remaining nonsingleton dimension."""
        data = self.to_xarray()[y]
        (other,) = set(data.dims) - {x, color}
        if data.sizes[other] == 1:
            data = data.isel({other: 0})
        else:
            options.setdefault("col", other)
            options.setdefault("col_wrap", 3)
        return data.plot.line(x=x, hue=color, **options)


class Experiment:
    """Scan catalog fibers or a fixed-index Fiber over geometry and wavelength.

    Parameters
    ----------
    fiber : str or Fiber
        Catalog name re-evaluated at each wavelength, or fixed material indices.
    wavelength : Length
        Vacuum wavelength scalar or vector.
    modes : sequence of Mode
        Ordered candidate modes. Tracking can only assign these candidates.
    radius_scale : array_like
        Positive dimensionless radial multipliers.
    tracking : {'label', 'index', 'overlap'}
        Follow labels, sort by descending index or maximize successive overlaps.
    axis : {'wavelength', 'radius_scale'}
        Sequential direction. Other lines can run concurrently.
    limit : Length, optional
        Fixed grid half-width for areas and overlaps.
    n_point : int
        Number of Cartesian samples per axis.
    degeneracy : float
        Absolute effective-index separation for joint subspace alignment.
    """

    def __init__(
        self,
        *,
        fiber,
        wavelength: Length,
        modes,
        radius_scale=(1.0,),
        tracking="label",
        axis="wavelength",
        limit: Length | None = None,
        n_point=81,
        degeneracy=1e-9,
    ):
        """Validate independent axes before starting any solves."""
        self.fiber = fiber
        self.wavelength = np.atleast_1d(in_units(value=wavelength, unit="meter", name="wavelength", positive=True))
        self.radius_scale = np.atleast_1d(np.asarray(radius_scale, dtype=float))
        self.modes = tuple(modes)
        if not self.modes or len(set(self.modes)) != len(self.modes):
            raise ValueError("supply distinct modes")
        if self.wavelength.ndim != 1 or not self.wavelength.size:
            raise ValueError("wavelength must be a nonempty vector")
        if self.radius_scale.ndim != 1 or not self.radius_scale.size or not np.all(
            np.isfinite(self.radius_scale) & (self.radius_scale > 0)
        ):
            raise ValueError("radius_scale must be a nonempty vector of positive finite values")
        if tracking not in ("label", "overlap", "index") or axis not in ("wavelength", "radius_scale"):
            raise ValueError("unknown tracking method or axis")
        if not np.isfinite(degeneracy) or degeneracy < 0:
            raise ValueError("invalid degeneracy tolerance")
        self.tracking, self.axis, self.degeneracy = tracking, axis, degeneracy
        if limit is not None:
            in_units(value=limit, unit="meter", name="limit", shape=(), positive=True)
        self.limit, self.n_point = limit, n_point

    def compute(self, *, metrics=("effective_index",), workers=1):
        """Compute requested modal metrics using independent parallel scan lines.

        Parameters
        ----------
        metrics : sequence of str
            Modal method suffixes or effective_area. Defaults to effective_index.
        workers : int
            Maximum concurrent native solves and independent field tracking lines.

        Returns
        -------
        ExperimentResult
            Missing solutions have NaN metrics and a status for each branch.
        """
        if not isinstance(workers, (int, np.integer)) or workers < 1:
            raise ValueError("workers must be a positive integer")
        if isinstance(metrics, str) or not metrics:
            raise ValueError("metrics must be a non-empty sequence of metric names")
        units = {**MODAL_UNITS, "effective_area": "meter ** 2"}
        units.update(material_dispersion=units["dispersion"], waveguide_dispersion=units["dispersion"])
        spectral = {"dispersion", "material_dispersion", "waveguide_dispersion", "group_index",
                    "group_velocity", "group_velocity_dispersion"}

        def catalog(wave):
            """Evaluate the material registry once per wavelength sample."""
            return load_fiber(fiber_name=self.fiber, wavelength=wave)

        data = _sweep(
            fiber=catalog if isinstance(self.fiber, str) else self.fiber,
            wavelengths=self.wavelength, scales=self.radius_scale, modes=self.modes, metrics=metrics,
            workers=workers, spectral=not spectral.isdisjoint(metrics), tracking=self.tracking,
            radial=self.axis == "radius_scale", limit=self.limit, side=self.n_point, degeneracy=self.degeneracy,
        )
        if not isinstance(self.fiber, str) and self.fiber.analysis.settings.raise_on_failure:
            if not np.isfinite(data["effective_index"]).all():
                raise ConvergenceError("a mode failed during the wavelength scan")
        shape = data["effective_index"].shape
        labels = np.asarray([str(mode) for mode in self.modes])
        assigned = labels[data["order"]] if "order" in data else np.broadcast_to(labels, shape).copy()
        return ExperimentResult(
            radius_scale=self.radius_scale, wavelength=self.wavelength, modes=self.modes,
            values={name: ureg.Quantity(data[name], units[name]) for name in metrics},
            status=data["status"], assigned_mode=assigned, error_estimate=data["error_estimate"],
            residual=data["residual"], iterations=data["iterations"],
            overlap=data["overlap"] if "overlap" in data else np.full(shape, np.nan),
            phase=data["phase"] if "phase" in data else np.full(shape, np.nan),
        )
