"""Experimental complex cylindrical resonances and weak-guidance bend estimates."""

import numpy as np
from PyFiberModes import _solver
from PyFiberModes.exceptions import UnsupportedGeometryError
from PyFiberModes.solver.results import SolverResult
from PyFiberModes.units import Length, magnitude, scalar, quantity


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
    boundaries = np.asarray(magnitude(radii, "meter", "radii"), float)
    transverse = np.asarray(magnitude(indices, "dimensionless", "indices"), complex)
    axial = (
        transverse
        if axial_indices is None
        else np.asarray(magnitude(axial_indices, "dimensionless", "axial_indices"), complex)
    )
    seed = complex(magnitude(guess, "dimensionless", "guess"))
    wave = scalar(wavelength, "meter", "wavelength")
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
        or transverse.shape != (boundaries.size + 1,)
        or axial.shape != transverse.shape
        or not np.all(np.diff(boundaries) > 0)
        or not np.all(boundaries > 0)
        or wave <= 0
        or tolerance <= 0
        or not np.isfinite([wave, tolerance, seed]).all()
        or not all(np.isfinite(array).all() for array in (boundaries, transverse, axial))
        or np.any(transverse.real <= 0)
        or np.any(axial.real <= 0)
    ):
        raise ValueError("invalid wavelength, interfaces, indices or seed")
    value, residual, iterations, evaluations, valid = _solver.resonance(
        wavelength=wave, radii=boundaries, indices=transverse, axial=axial, seed=seed,
        family=family, order=order, decaying=exterior == "decaying", tolerance=tolerance,
    )
    return SolverResult(
        value=quantity(value, "dimensionless") if valid else None,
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
    value, residual, iterations, axis, field, attenuation = _solver.bend(
        fiber._snapshot(), scalar(bend_radius, "meter", "bend_radius"),
        scalar(limit, "meter", "limit"), scalar(guess, "dimensionless", "guess"), samples, absorption,
    )
    return SolverResult(
        value=quantity(value, "dimensionless"), converged=True, residual=residual, iterations=iterations,
        metadata={"attenuation": quantity(attenuation, "1/meter"), "field": field, "axis": quantity(axis, "meter")},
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
    index = scalar(effective_index, "dimensionless", "effective_index")
    positions = np.asarray(magnitude(radius, "meter", "radius"), dtype=float)
    field, reflected = _solver.radiation(fiber._snapshot(), index, order, positions.ravel())
    return quantity(field.reshape(positions.shape), "dimensionless"), quantity(reflected, "dimensionless")
