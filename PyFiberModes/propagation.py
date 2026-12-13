"""Mode overlaps and coupled-mode longitudinal propagation."""

from dataclasses import dataclass
from typing import Sequence
import numpy as np
from PyFiberModes import _solver
from PyFiberModes.field import Field
from PyFiberModes.units import Length, magnitude, quantity, scalar


def _sampled_vectors(*, fields):
    """Pack external complex field samples in Cartesian component order."""
    first = fields[0].cartesian_coordinates
    vectors = []
    for field in fields:
        grid = field.cartesian_coordinates
        if first.x.shape != grid.x.shape or not np.allclose(
            (first.dx, first.dy), (grid.dx, grid.dy), rtol=1e-12, atol=0
        ):
            raise ValueError("fields must use the same grid shape and spacing")
        components = np.stack((field.Ex(), field.Ey(), field.Ez()))
        if components.shape[1:] != first.x.shape:
            raise ValueError("components must match the sampling grid")
        vectors.append(components.ravel())
    return np.stack(vectors)


def overlap(*, field_a, field_b, normalized: bool = True) -> complex:
    """Calculate the electric-field overlap on a shared Cartesian grid.

    Parameters
    ----------
    field_a, field_b : Field
        Field objects sampled on grids with identical shapes and spacing.
    normalized : bool, optional
        Divide the inner product by both field norms when true.

    Returns
    -------
    complex
        Complex overlap integral or normalized overlap coefficient.

    Raises
    ------
    ValueError
        If the two field grids have different shapes or spacings.
    """
    if isinstance(field_a, Field) and isinstance(field_b, Field):
        value = field_a._grid().overlap(field_b._grid(), normalized)
        return quantity(value, "dimensionless" if normalized else "volt ** 2")
    vectors = _sampled_vectors(fields=(field_a, field_b))
    value = _solver.products(left=vectors[:1], right=vectors[1:], normalized=normalized)[0, 0]
    if normalized:
        return value
    grid = field_a.cartesian_coordinates
    return value * grid.dx * grid.dy


def coupling_matrix(*, fields: Sequence, perturbation=None) -> np.ndarray:
    """Build a Hermitian coupling matrix from sampled mode fields.

    Parameters
    ----------
    fields : sequence of Field
        Mode fields defined on a common Cartesian grid.
    perturbation : scalar or numpy.ndarray, optional
        Spatial weighting applied to each overlap integrand.

    Returns
    -------
    numpy.ndarray
        Complex Hermitian matrix with a zero diagonal.
    """
    fields = tuple(fields)
    if not fields:
        return np.empty((0, 0), dtype=complex)
    unit = getattr(perturbation, "units", "dimensionless")
    weight = getattr(perturbation, "magnitude", perturbation)
    native_fields = all(isinstance(field, Field) for field in fields)
    if weight is None:
        weights = np.empty(0)
    else:
        shape = (fields[0].n_point,)*2 if native_fields else fields[0].cartesian_coordinates.x.shape
        weights = np.broadcast_to(weight, shape)
    if native_fields:
        values = _solver.gram(fields=[field._grid() for field in fields], weights=weights, coupling=True)
        return quantity(values, unit)
    vectors = _sampled_vectors(fields=fields)
    products = _solver.products(left=vectors, right=vectors, weights=weights, normalized=True)
    upper = np.triu(products, 1)
    return upper + upper.conj().T


@dataclass(frozen=True, kw_only=True)
class PropagationResult:
    """Store longitudinal coupled-mode propagation results.

    Parameters
    ----------
    z : Length
        Longitudinal sample positions.
    amplitudes : numpy.ndarray
        Complex modal amplitudes shaped ``(n_positions, n_modes)``.
    """

    z: Length
    amplitudes: np.ndarray

    def __post_init__(self):
        """Require physical longitudinal positions on the output grid."""
        magnitude(self.z, "meter", "z")

    @property
    def power_drift(self):
        """Return signed changes in total dimensionless power since launch."""
        total = self.powers.sum(axis=1)
        return total - total[0]

    @property
    def powers(self):
        """Return modal powers at every longitudinal position.

        Returns
        -------
        numpy.ndarray
            Squared amplitude magnitudes with the same shape as
            :attr:`amplitudes`.
        """
        return np.abs(self.amplitudes) ** 2


class CoupledModeSystem:
    r"""Represent a longitudinal coupled-mode system.

    Parameters
    ----------
    betas : array-like
        Propagation constants for each mode.
    coupling : array-like or callable
        Constant coupling matrix or function ``coupling(z)``.

    Notes
    -----
    Amplitudes satisfy :math:`dA/dz = -i(\beta + \kappa)A`.
    """

    def __init__(self, *, betas, coupling):
        """Initialize propagation constants and modal coupling.

        Parameters
        ----------
        betas : array-like
            Finite real inverse-length quantities, one per mode.
        coupling : array-like or callable
            Square inverse-length matrix, or a function mapping a length
            quantity to such a matrix. Mode order must match ``betas``.
        """
        constants = np.asarray(magnitude(betas, "1 / meter", "betas"))
        if constants.ndim != 1 or not constants.size or not np.all(np.isfinite(constants)):
            raise ValueError("betas must be a non-empty vector of finite propagation constants")
        if np.any(np.imag(constants)):
            raise ValueError("betas must be real")
        self.betas = quantity(np.asarray(constants.real, dtype=float), "1 / meter")
        self.coupling = coupling if callable(coupling) else quantity(
            self._coupling_matrix(value=coupling), "1 / meter"
        )

    def _coupling_matrix(self, *, value):
        """Return a finite square coupling matrix in inverse meters."""
        matrix = np.asarray(magnitude(value, "1 / meter", "coupling"), dtype=complex)
        if matrix.shape != (self.betas.size, self.betas.size):
            raise ValueError("coupling must have shape (n_modes, n_modes)")
        if not np.all(np.isfinite(matrix)):
            raise ValueError("coupling must contain only finite values")
        return matrix

    def propagate(self, *, initial, z: Length, **solve_options) -> PropagationResult:
        """Propagate initial modal amplitudes over longitudinal positions.

        Parameters
        ----------
        initial : array-like
            Complex modal amplitudes at ``z[0]``.
        z : array-like
            At least two finite length samples in strictly increasing or decreasing order.
        **solve_options
            Native variable-coupling integration accepts scalar rtol, atol,
            max_step and first_step (length quantities). Requested external methods or
            advanced options such as events use SciPy's solve_ivp.

        Returns
        -------
        PropagationResult
            Positions and propagated modal amplitudes.

        Raises
        ------
        ValueError
            If the position grid, amplitude vector, or coupling matrix is invalid.
        RuntimeError
            If numerical integration fails.
        """
        positions = np.asarray(magnitude(z, "meter", "z"))
        if np.any(np.imag(positions)):
            raise ValueError("z positions must be real")
        z = np.asarray(positions.real, dtype=float)
        if z.ndim != 1 or z.size < 2 or not np.all(np.isfinite(z)):
            raise ValueError("z must be a vector of at least two finite positions")
        if not (np.all(z[1:] > z[:-1]) or np.all(z[1:] < z[:-1])):
            raise ValueError("z positions must be strictly monotonic")
        initial = np.asarray(initial, dtype=complex)
        if initial.shape != self.betas.shape:
            raise ValueError("initial amplitudes and betas must have the same length")

        if not np.all(np.isfinite(initial)):
            raise ValueError("initial amplitudes must be finite")
        for name in ("first_step", "max_step"):
            if name in solve_options and not (name == "first_step" and solve_options[name] is None):
                step = scalar(solve_options[name], "meter", name)
                if not step > 0 or (name == "first_step" and not np.isfinite(step)):
                    raise ValueError(f"{name} must be a positive length")
                solve_options[name] = step

        def coupling_at(position):
            """Sample a user coupling matrix at a position in meters."""
            local = self.coupling(quantity(position, "meter"))
            return self._coupling_matrix(value=local).ravel()

        native_options = {"method", "rtol", "atol", "first_step", "max_step"}
        if (solve_options.get("method", "RK45") == "RK45" and solve_options.keys() <= native_options
                and np.ndim(solve_options.get("atol", 1e-10)) == 0):
            solve_options.pop("method", None)
            if solve_options.get("first_step") is None:
                solve_options.pop("first_step", None)
            varying = callable(self.coupling)
            amplitudes = _solver.propagate(
                beta=self.betas.magnitude, positions=z, initial=initial,
                constant=[] if varying else self.coupling.magnitude.ravel(),
                varying=coupling_at if varying else None, **solve_options,
            )
            return PropagationResult(z=quantity(z, "meter"), amplitudes=quantity(amplitudes, "dimensionless"))

        try:
            from scipy.integrate import solve_ivp
        except ModuleNotFoundError as error:
            if error.name != "scipy":
                raise
            raise ImportError("This integration configuration requires PyFiberModes[scipy]") from error

        # User events and supplied Jacobians refer to the original amplitudes.
        carrier = 0.0 if {"events", "jac"} & solve_options.keys() else self.betas.magnitude.mean()
        diagonal = np.diag(self.betas.magnitude - carrier)

        def derivative(position, amplitudes):
            """Integrate only relative phases in the moving reference frame."""
            local = (self._coupling_matrix(value=self.coupling(quantity(position, "meter")))
                     if callable(self.coupling) else self.coupling.magnitude)
            return -1j * (diagonal + local) @ amplitudes

        solution = solve_ivp(
            derivative,
            (z[0], z[-1]),
            initial,
            t_eval=z,
            rtol=solve_options.pop("rtol", 1e-8),
            atol=solve_options.pop("atol", 1e-10),
            **solve_options,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        return PropagationResult(
            z=quantity(solution.t, "meter"), amplitudes=quantity(np.exp(-1j * carrier * (solution.t - z[0])[:, None]) * solution.y.T, "dimensionless")
        )


def propagate_sections(*, systems, boundaries: Length, initial):
    """Propagate through consecutive coupled-mode sections in a common basis.

    Parameters
    ----------
    systems : sequence of CoupledModeSystem
        One system per interval, in propagation order.
    boundaries : Length
        Strictly monotonic positions, one longer than systems.
    initial : array_like
        Complex launch amplitudes in the shared basis.

    Returns
    -------
    PropagationResult
        Amplitudes at each interface, retaining absolute phase.
    """
    positions = np.asarray(magnitude(boundaries, "meter", "boundaries"))
    if (positions.ndim != 1 or not len(systems) or positions.size != len(systems)+1
            or not (np.all(np.diff(positions)>0) or np.all(np.diff(positions)<0))):
        raise ValueError("supply one monotonic interval per system")
    amplitudes = [np.asarray(initial, complex)]
    for index, system in enumerate(systems):
        result = system.propagate(initial=amplitudes[-1], z=boundaries[index:index+2])
        amplitudes.append(result.amplitudes.magnitude[-1])
    return PropagationResult(z=boundaries, amplitudes=quantity(np.stack(amplitudes), "dimensionless"))
