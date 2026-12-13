"""Material-aware dispersion decomposition and linear environmental response."""

import numpy as np
from PyFiberModes.exceptions import ConvergenceError
from PyFiberModes.analysis import _sweep, GRID_METRICS
from PyFiberModes.fiber import load_fiber
from PyFiberModes.units import Length, scalar, quantity, magnitude


def dispersion_components(*, fiber, wavelength: Length, mode, relative_step=0.005):
    """Separate frozen-index waveguide dispersion from the material contribution.

    Parameters
    ----------
    fiber : str or callable
        Catalog name or factory taking vacuum wavelength and returning a Fiber.
    wavelength : Length
        Central vacuum wavelength.
    mode : Mode
        Guided branch throughout the stencil.
    relative_step : float
        Fractional wavelength step of the coarse five-point stencil.

    Returns
    -------
    dict
        Dispersion in ps/(nm km). Material includes the interaction with
        confinement. Refinement differences estimate sensitivity to step size.
        Group index, group velocity and beta2 use wavelength-dependent indices.
    """
    center = scalar(wavelength, "meter", "wavelength")

    def build(trial):
        """Resolve the material model at a trial wavelength in meters."""
        return (load_fiber(fiber_name=fiber, wavelength=trial) if isinstance(fiber, str) else fiber(trial))

    data = _sweep(
        fiber=build, wavelengths=quantity([center], "meter"), modes=[mode], workers=1, spectral=True, relative_step=relative_step,
        metrics=["dispersion", "group_index", "group_velocity", "group_velocity_dispersion",
                 "waveguide_dispersion", "material_dispersion", "total_error", "frozen_error"],
    )
    if data["status"].item() != "converged":
        raise ConvergenceError(f"dispersion stencil failed for {mode}")
    units = "picosecond/nanometer/kilometer"
    return {
        "total": quantity(data["dispersion"].item(), units),
        "group_index": quantity(data["group_index"].item(), "dimensionless"),
        "group_velocity": quantity(data["group_velocity"].item(), "meter/second"),
        "group_velocity_dispersion": quantity(data["group_velocity_dispersion"].item(), "second**2/meter"),
        "waveguide": quantity(data["waveguide_dispersion"].item(), units),
        "material": quantity(data["material_dispersion"].item(), units),
        "refinement_difference": quantity([data["total_error"].item(), data["frozen_error"].item()], units),
    }


def perturb_fiber(*, fiber, temperature_change, strain, thermo_optic, strain_optic, expansion, poisson):
    """Apply first-order thermal and axial strain changes to a fiber copy.

    Parameters
    ----------
    fiber : Fiber
        Unperturbed geometry.
    temperature_change : Quantity
        Temperature increment in kelvin.
    strain, poisson : Quantity
        Dimensionless axial strain and Poisson ratio.
    thermo_optic, strain_optic : Quantity
        Layerwise dn/dT and dn/dstrain, scalar or one entry per layer.
    expansion : Quantity
        Uniform radial thermal expansion coefficient in inverse kelvin.

    Returns
    -------
    Fiber
        Modified geometry and real indices assuming uniform temperature and strain.
    """
    delta = scalar(temperature_change, "kelvin", "temperature_change")
    deformation = scalar(strain, "dimensionless", "strain")
    factor = (
        1
        + delta * scalar(expansion, "1/kelvin", "expansion")
        - deformation * scalar(poisson, "dimensionless", "poisson")
    )
    if not np.isfinite(factor) or factor <= 0:
        raise ValueError("invalid radial scaling")
    result = fiber.scale(factor=factor)
    shifts = np.broadcast_to(
        np.asarray(magnitude(thermo_optic, "1/kelvin", "thermo_optic")) * delta
        + np.asarray(magnitude(strain_optic, "dimensionless", "strain_optic")) * deformation,
        (fiber.n_layer,),
    )
    for layer, shift in zip(result.layers, shifts, strict=True):
        layer.refractive_index += quantity(shift, "dimensionless")
    return result
