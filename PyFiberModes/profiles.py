"""Finite-volume scalar LP modes for sampled radial refractive indices."""

from dataclasses import dataclass
import numpy as np
from PyFiberModes import _radial
from PyFiberModes.exceptions import UnsupportedGeometryError
from PyFiberModes.solver.results import SolverResult
from PyFiberModes.units import Length, RefractiveIndex, in_units, ureg


@dataclass(frozen=True, kw_only=True)
class GradedIndex:
    """Power-law profile in squared index with a constant exterior.

    Parameters
    ----------
    radius : Length
        Core radius.
    core_index, cladding_index : RefractiveIndex
        Positive on-axis and exterior indices.
    alpha : float
        Positive exponent of normalized radius.
    """

    radius: Length
    core_index: RefractiveIndex
    cladding_index: RefractiveIndex
    alpha: float

    def __post_init__(self):
        """Validate the core geometry and index contrast at construction."""
        core = in_units(value=self.core_index, unit="dimensionless", name="core_index", shape=(), positive=True).magnitude
        clad = in_units(value=self.cladding_index, unit="dimensionless", name="cladding_index", shape=(), positive=True).magnitude
        in_units(value=self.radius, unit="meter", name="radius", shape=(), positive=True)
        if not (core > clad and self.alpha > 0 and np.isfinite(self.alpha)):
            raise ValueError("expected finite positive parameters and core_index > cladding_index")

    def __call__(self, radius: Length):
        """Return dimensionless indices at the requested radial positions."""
        core = self.core_index.m_as("dimensionless")
        clad = self.cladding_index.m_as("dimensionless")
        size = self.radius.m_as("meter")
        fraction = np.minimum(abs(in_units(value=radius, unit="meter", name="radius").magnitude) / size, 1)
        return ureg.Quantity(np.sqrt(core**2 + (clad**2 - core**2) * fraction**self.alpha), "dimensionless")


def solve_profile(*, profile, wavelength: Length, mode, limit: Length, samples=1200):
    """Solve a weak-guidance scalar radial eigenproblem with a zero outer field.

    Parameters
    ----------
    profile : callable
        Maps a length vector to a real index vector with a uniform exterior.
    wavelength, limit : Length
        Vacuum wavelength and truncation radius.
    mode : Mode
        LP family and orders.
    samples : int
        Number of equal radial cells. Align sharp interfaces with cell faces.

    Returns
    -------
    SolverResult
        Effective index with cell radii and radial field in metadata. Check
        convergence in both truncation radius and cell spacing near cutoff.
    """
    in_units(value=wavelength, unit="meter", name="wavelength", shape=(), positive=True)
    in_units(value=limit, unit="meter", name="limit", shape=(), positive=True)
    if mode.family != "LP":
        raise UnsupportedGeometryError("the radial backend solves scalar LP modes only")
    if not isinstance(samples, int) or samples < max(3, mode.m):
        raise ValueError("insufficient radial samples")
    spacing = limit / samples
    radius = (np.arange(samples) + 0.5) * spacing
    index = in_units(value=profile(radius), unit="dimensionless", name="index", shape=(samples,), positive=True)
    squared, residual, field = _radial.assemble(
        index=index, wavelength=wavelength, spacing=spacing, order=mode.nu, radial=mode.m
    )
    guided = squared > index.magnitude[-1] ** 2
    return SolverResult(
        value=ureg.Quantity(np.sqrt(squared), "dimensionless") if guided else None,
        converged=bool(guided),
        residual=residual,
        message="converged" if guided else "no guided solution on this grid",
        metadata={"radius": radius, "field": ureg.Quantity(field, "dimensionless"), "samples": samples},
    )
