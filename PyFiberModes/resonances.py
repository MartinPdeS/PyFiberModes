"""Experimental complex cylindrical resonances and weak-guidance bend estimates."""

import numpy as np
from PyFiberModes import _solver
from PyFiberModes.exceptions import UnsupportedGeometryError
from PyFiberModes.solver.results import SolverResult
from PyFiberModes.units import Length, in_units, ureg


def solve_resonance(
    *,
    wavelength: Length,
    radii: Length,
    indices,
    guess,
    family="LP",
    order=0,
    axial_indices=None,
    exterior="outgoing",
    tolerance=1e-10,
):
    """Refine one complex root for fields proportional to exp(i beta z - i omega t).

    Parameters
    ----------
    wavelength : Length
        Vacuum wavelength.
    radii : Length
        Increasing vector of finite interface radii.
    indices : Quantity
        Transverse indices, one per layer including the infinite exterior.
    guess : Quantity
        Complex dimensionless effective index near the desired resonance.
    family : {"LP", "TE", "TM"}
        Scalar LP or exact axisymmetric TE/TM. No hybrid anisotropic modes.
    order : int
        Nonnegative azimuthal order for LP.
    axial_indices : Quantity, optional
        Axial indices for uniaxial TM with optic axis along the fiber.
    exterior : {"outgoing", "decaying"}
        Hankel radiation condition or modified Bessel tail.
    tolerance : float
        Root solver relative step tolerance.

    Returns
    -------
    SolverResult
        Local root and normalized matching residual. The initial guess selects
        the branch. Thick evanescent shells can make transfer matrices singular.
    """
    boundaries = np.asarray(in_units(value=radii, unit="meter", name="radii", positive=True).magnitude, float)
    shape = (boundaries.size + 1,)
    transverse = np.asarray(in_units(value=indices, unit="dimensionless", name="indices", shape=shape).magnitude, complex)
    axial = transverse
    if axial_indices is not None:
        axial_values = in_units(value=axial_indices, unit="dimensionless", name="axial_indices", shape=shape)
        axial = np.asarray(axial_values.magnitude, complex)
    seed = complex(in_units(value=guess, unit="dimensionless", name="guess", shape=()).magnitude)
    wave = in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True).magnitude
    if (
        family not in ("LP", "TE", "TM")
        or (family != "LP" and order != 0)
        or (family == "LP" and axial_indices is not None)
    ):
        raise UnsupportedGeometryError("expected scalar LP or axisymmetric TE/TM")
    if exterior not in ("outgoing", "decaying") or not isinstance(order, int) or order < 0:
        raise ValueError("invalid exterior or order")
    if (
        boundaries.ndim != 1
        or not boundaries.size
        or not np.all(np.diff(boundaries) > 0)
        or tolerance <= 0
        or not np.isfinite(tolerance)
        or np.any(transverse.real <= 0)
        or np.any(axial.real <= 0)
    ):
        raise ValueError("invalid wavelength, interfaces, indices or seed")
    value, residual, iterations, evaluations, valid = _solver.resonance(
        wavelength=wave, radii=boundaries, indices=transverse, axial=axial, seed=seed,
        family=family, order=order, decaying=exterior == "decaying", tolerance=tolerance,
    )
    return SolverResult(
        value=ureg.Quantity(value, "dimensionless") if valid else None,
        converged=valid, residual=residual, iterations=iterations,
        message="converged" if valid else "complex matching failed to converge",
        metadata={"evaluations": evaluations},
    )


def estimate_bend(*, fiber, bend_radius: Length, limit: Length, guess, samples=81, absorption=0.02):
    """Estimate scalar bend attenuation using a complex absorbing boundary.

    Parameters
    ----------
    fiber : Fiber
        Real circular index model.
    bend_radius, limit : Length
        Bend radius and transverse half-width. Assumes limit much smaller than bend radius.
    guess : Quantity
        Dimensionless effective index near the desired mode.
    samples : int
        Interior Cartesian points per side.
    absorption : float
        Positive imaginary index added quadratically in the outer 25 percent.

    Returns
    -------
    SolverResult
        Complex index and power attenuation in inverse meters. Exploratory
        only. Compare several widths, grids and absorbers against a straight
        control before interpreting loss. Box modes can be selected.
    """
    radius = in_units(value=bend_radius, unit="meter", name="bend_radius", shape=(), positive=True)
    window = in_units(value=limit, unit="meter", name="limit", shape=(), positive=True)
    seed = in_units(value=guess, unit="dimensionless", name="guess", shape=())
    value, residual, iterations, axis, field, attenuation = _solver.bend(
        fiber._snapshot(), radius.magnitude, window.magnitude, seed.magnitude, samples, absorption,
    )
    return SolverResult(
        value=ureg.Quantity(value, "dimensionless"), converged=True, residual=residual, iterations=iterations,
        metadata={"attenuation": ureg.Quantity(attenuation, "1/meter"), "field": field, "axis": ureg.Quantity(axis, "meter")},
    )


def radiation_field(*, fiber, effective_index, radius: Length, order=0):
    """Sample a scalar radiation state with unit incoming Hankel amplitude.

    Parameters
    ----------
    fiber : Fiber
        Two-layer lossless step-index fiber.
    effective_index : Quantity
        Positive real index below the outer material index.
    radius : Length
        Nonnegative sampling positions of any shape.
    order : int
        Nonnegative azimuthal order.

    Returns
    -------
    tuple of Quantity
        Complex radial amplitude and outgoing coefficient for exp(-i omega t).
        This continuum state is not square integrable.
    """
    if fiber.n_layer != 2:
        raise UnsupportedGeometryError("radiation states require two layers")
    index = in_units(value=effective_index, unit="dimensionless", name="effective_index", shape=()).magnitude
    positions = np.asarray(in_units(value=radius, unit="meter", name="radius").magnitude, dtype=float)
    field, reflected = _solver.radiation(fiber._snapshot(), index, order, positions.ravel())
    return ureg.Quantity(field.reshape(positions.shape), "dimensionless"), ureg.Quantity(reflected, "dimensionless")
