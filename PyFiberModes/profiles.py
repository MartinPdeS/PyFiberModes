"""Finite-volume scalar LP modes for sampled radial refractive indices."""

from dataclasses import dataclass
import numpy as np
from PyFiberModes import _radial
from PyFiberModes.exceptions import UnsupportedGeometryError
from PyFiberModes.solver.results import SolverResult
from PyFiberModes.units import Length, RefractiveIndex, magnitude, positive_length, quantity, scalar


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
        core = scalar(self.core_index, "dimensionless", "core_index")
        clad = scalar(self.cladding_index, "dimensionless", "cladding_index")
        positive_length(value=self.radius, name="radius")
        if not (core > clad > 0 and self.alpha > 0 and np.isfinite([core, self.alpha]).all()):
            raise ValueError("expected finite positive parameters and core_index > cladding_index")

    def __call__(self, radius: Length):
        """Return dimensionless indices at the requested radial positions."""
        core = scalar(self.core_index, "dimensionless", "core_index")
        clad = scalar(self.cladding_index, "dimensionless", "cladding_index")
        size = scalar(self.radius, "meter", "radius")
        fraction = np.minimum(abs(magnitude(radius, "meter", "radius")) / size, 1)
        return quantity(np.sqrt(core**2 + (clad**2 - core**2) * fraction**self.alpha), "dimensionless")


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
    positive_length(value=wavelength, name="wavelength")
    positive_length(value=limit, name="limit")
    if mode.family != "LP":
        raise UnsupportedGeometryError("the radial backend solves scalar LP modes only")
    if not isinstance(samples, int) or samples < max(3, mode.m):
        raise ValueError("insufficient radial samples")
    spacing = limit / samples
    radius = (np.arange(samples) + 0.5) * spacing
    index = profile(radius)
    if np.shape(index) != (samples,):
        raise ValueError("profile must provide one index per radial cell")
    squared, residual, field = _radial.assemble(
        index=index, wavelength=wavelength, spacing=spacing, order=mode.nu, radial=mode.m
    )
    guided = squared > magnitude(index, "dimensionless", "index")[-1] ** 2
    return SolverResult(
        value=quantity(np.sqrt(squared), "dimensionless") if guided else None,
        converged=bool(guided),
        residual=residual,
        message="converged" if guided else "no guided solution on this grid",
        metadata={"radius": radius, "field": quantity(field, "dimensionless"), "samples": samples},
    )
