"""Mode overlaps and coupled-mode longitudinal propagation."""

from dataclasses import dataclass
from typing import Sequence
import numpy as np
from PyFiberModes import _solver
from PyFiberModes.field import Field
from PyFiberModes.units import Length, in_units, ureg


def _launch_amplitudes(*, initial):
    """Convert dimensionless launch amplitudes to finite complex values."""
    if hasattr(initial, "units"):
        initial = in_units(value=initial, unit="dimensionless", name="initial").magnitude
    amplitudes = np.asarray(initial, dtype=complex)
    if not np.all(np.isfinite(amplitudes)):
        raise ValueError("initial amplitudes must be finite")
    return amplitudes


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
        return ureg.Quantity(value, "dimensionless" if normalized else "volt ** 2")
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
        return ureg.Quantity(values, unit)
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
        Complex dimensionless amplitudes shaped ``(n_positions, n_modes)``
        or ``(n_positions, n_launches, n_modes)`` for a batch.
    """

    z: Length
    amplitudes: np.ndarray

    def __post_init__(self):
        """Require physical longitudinal positions on the output grid."""
        in_units(value=self.z, unit="meter", name="z")

    @property
    def power_drift(self):
        """Return signed changes in total dimensionless power since launch."""
        total = self.powers.sum(axis=-1)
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
        constants = np.asarray(in_units(value=betas, unit="1 / meter", name="betas").magnitude)
        if constants.ndim != 1 or not constants.size:
            raise ValueError("betas must be a non-empty vector of finite propagation constants")
        if np.any(np.imag(constants)):
            raise ValueError("betas must be real")
        self.betas = ureg.Quantity(np.asarray(constants.real, dtype=float), "1 / meter")
        self.coupling = coupling if callable(coupling) else ureg.Quantity(
            self._coupling_matrix(value=coupling), "1 / meter"
        )

    def _coupling_matrix(self, *, value):
        """Return a finite square coupling matrix in inverse meters."""
        shape = (self.betas.size, self.betas.size)
        matrix = in_units(value=value, unit="1 / meter", name="coupling", shape=shape)
        return np.asarray(matrix.magnitude, dtype=complex)

    @staticmethod
    def _positions(*, z):
        """Return a strictly monotonic vector of longitudinal positions in meters."""
        positions = np.asarray(in_units(value=z, unit="meter", name="z").magnitude)
        if np.any(np.imag(positions)):
            raise ValueError("z positions must be real")
        z = np.asarray(positions.real, dtype=float)
        if z.ndim != 1 or z.size < 2:
            raise ValueError("z must be a vector of at least two finite positions")
        if not (np.all(z[1:] > z[:-1]) or np.all(z[1:] < z[:-1])):
            raise ValueError("z positions must be strictly monotonic")
        return z

    def _is_lossless_constant(self):
        """Require exact Hermitian symmetry so small loss terms are retained."""
        if callable(self.coupling):
            return False
        matrix = self.coupling.magnitude
        return np.array_equal(matrix, matrix.conj().T)

    def _spectral_amplitudes(self, *, initial, positions):
        """Evolve rows of launch amplitudes in the orthogonal eigenmode basis.

        Parameters
        ----------
        initial : ndarray
            Dimensionless complex amplitudes shaped (launches, modes).
        positions : ndarray
            Longitudinal positions in meters.

        Returns
        -------
        ndarray
            Complex amplitudes shaped (positions, launches, modes).
        """
        # Remove the common optical phase before resolving small mode splittings.
        carrier = self.betas.magnitude.mean()
        operator = self.coupling.magnitude + np.diag(self.betas.magnitude - carrier)
        rates, basis = np.linalg.eigh(operator)
        coefficients = initial @ basis.conj()
        amplitudes = np.empty((positions.size, *initial.shape), dtype=complex)
        amplitudes[0] = initial
        # Bound the temporary array of weighted coefficients to about 4 MiB.
        block_size = max(1, (4 * 1024**2) // coefficients.nbytes)
        for start in range(1, positions.size, block_size):
            block = slice(start, start + block_size)
            distance = positions[block, None] - positions[0]
            phases = np.exp(-1j * distance * rates)
            phases *= np.exp(-1j * distance * carrier)
            weighted = phases[:, None, :] * coefficients
            np.matmul(weighted.reshape(-1, rates.size), basis.T,
                      out=amplitudes[block].reshape(-1, rates.size))
        if not np.all(np.isfinite(amplitudes)):
            raise RuntimeError("nonfinite propagated amplitude")
        return amplitudes

    def propagate_many(self, *, initial, z: Length) -> PropagationResult:
        """Propagate independent launches on one longitudinal grid.

        Parameters
        ----------
        initial : array_like
            Dimensionless complex amplitudes shaped (launches, modes).
        z : Length
            At least two strictly monotonic positions, in either direction.

        Returns
        -------
        PropagationResult
            Amplitudes and powers shaped (positions, launches, modes).
            Power drift has shape (positions, launches).

        Notes
        -----
        Constant Hermitian coupling shares one eigendecomposition. Other
        systems use the default single-launch solver for each row.
        """
        positions = self._positions(z=z)
        launches = _launch_amplitudes(initial=initial)
        if launches.ndim != 2 or not launches.shape[0] or launches.shape[1] != self.betas.size:
            raise ValueError("initial must have shape (n_launches, n_modes) with at least one launch")
        if self._is_lossless_constant():
            amplitudes = self._spectral_amplitudes(initial=launches, positions=positions)
        else:
            amplitudes = np.empty((positions.size, *launches.shape), dtype=complex)
            for index, launch in enumerate(launches):
                amplitudes[:, index] = self.propagate(initial=launch, z=z).amplitudes.magnitude
        return PropagationResult(
            z=ureg.Quantity(positions, "meter"), amplitudes=ureg.Quantity(amplitudes, "dimensionless")
        )

    def transfer_matrix(self, *, z: Length):
        """Compute the complex transfer matrix from launch to each position.

        Parameters
        ----------
        z : Length
            At least two strictly monotonic positions, starting at launch.

        Returns
        -------
        Quantity
            Dimensionless array shaped (positions, output modes, input modes).
            Multiplying each matrix by a launch vector retains absolute phase.
        """
        result = self.propagate_many(initial=np.eye(self.betas.size), z=z)
        return result.amplitudes.swapaxes(-1, -2)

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
        z = self._positions(z=z)
        initial = _launch_amplitudes(initial=initial)
        if initial.shape != self.betas.shape:
            raise ValueError("initial amplitudes and betas must have the same length")

        # Short traces are cheap to step directly with the native solver.
        if not solve_options and z.size >= 32 and self._is_lossless_constant():
            amplitudes = self._spectral_amplitudes(initial=initial[None, :], positions=z)
            return PropagationResult(
                z=ureg.Quantity(z, "meter"), amplitudes=ureg.Quantity(amplitudes[:, 0], "dimensionless")
            )
        for name in ("first_step", "max_step"):
            if name in solve_options and not (name == "first_step" and solve_options[name] is None):
                step = in_units(
                    value=solve_options[name], unit="meter", name=name, shape=(), positive=True, finite=name != "max_step"
                ).magnitude
                if np.isnan(step):
                    raise ValueError(f"{name} must be a positive length")
                solve_options[name] = step

        def coupling_at(position):
            """Sample a user coupling matrix at a position in meters."""
            local = self.coupling(ureg.Quantity(position, "meter"))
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
            return PropagationResult(z=ureg.Quantity(z, "meter"), amplitudes=ureg.Quantity(amplitudes, "dimensionless"))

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
            local = (self._coupling_matrix(value=self.coupling(ureg.Quantity(position, "meter")))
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
            z=ureg.Quantity(solution.t, "meter"), amplitudes=ureg.Quantity(np.exp(-1j * carrier * (solution.t - z[0])[:, None]) * solution.y.T, "dimensionless")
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
        Complex amplitudes in the shared basis, shaped (modes,) or (launches, modes).

    Returns
    -------
    PropagationResult
        Amplitudes at each interface, retaining absolute phase.
    """
    positions = np.asarray(in_units(value=boundaries, unit="meter", name="boundaries").magnitude)
    if (positions.ndim != 1 or not len(systems) or positions.size != len(systems)+1
            or not (np.all(np.diff(positions)>0) or np.all(np.diff(positions)<0))):
        raise ValueError("supply one monotonic interval per system")
    amplitudes = [_launch_amplitudes(initial=initial)]
    for index, system in enumerate(systems):
        propagate = system.propagate_many if amplitudes[0].ndim == 2 else system.propagate
        result = propagate(initial=amplitudes[-1], z=boundaries[index:index+2])
        amplitudes.append(result.amplitudes.magnitude[-1])
    return PropagationResult(z=boundaries, amplitudes=ureg.Quantity(np.stack(amplitudes), "dimensionless"))
