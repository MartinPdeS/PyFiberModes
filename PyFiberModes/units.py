"""TypedUnit registry, SI conversions and modal output units."""

from pint import DimensionalityError
from TypedUnit import (
    Angle, Area, Dimensionless, Frequency, Length, Quantity, RefractiveIndex,
    Time, Velocity, ureg, validate_quantity,
)
from PyFiberModes.exceptions import ValidationError

__all__ = [
    "Angle", "Area", "Dimensionless", "Frequency", "Length", "Quantity",
    "RefractiveIndex", "Time", "Velocity", "ureg",
]

# The native solvers use SI magnitudes for the vacuum constants.
c = ureg.Quantity(1, "speed_of_light").m_as("m/s")
epsilon_0 = ureg.Quantity(1, "vacuum_permittivity").m_as("F/m")
mu_0 = ureg.Quantity(1, "vacuum_permeability").m_as("H/m")


def in_units(*, value: Quantity, unit: str, name: str, **constraints) -> Quantity:
    """Validate with TypedUnit and convert to the requested numerical units.

    Parameters
    ----------
    value : Quantity
        Input quantity, preserved without mutation.
    unit : str or Unit
        Target unit for the calculation.
    name : str
        Parameter name used in validation errors.
    **constraints
        Shape, sign and finiteness checks passed to TypedUnit.

    Returns
    -------
    Quantity
        Converted quantity with the original shape.
    """
    try:
        validate_quantity(value, unit=unit, name=name, **constraints)
    except ValueError as error:
        # Preserve the documented exceptions for bare and incompatible inputs.
        if not isinstance(value, Quantity):
            raise TypeError(str(error)) from error
        if isinstance(error.__cause__, DimensionalityError):
            raise error.__cause__ from None
        raise ValidationError(str(error)) from error
    return value.to(unit)


MODAL_UNITS = {
    "effective_index": "dimensionless",
    "normalized_beta": "dimensionless",
    "mode_cutoff_v0": "dimensionless",
    "mode_cutoff_wavelength": "meter",
    "propagation_constant": "1 / meter",
    "phase_velocity": "meter / second",
    "group_index": "dimensionless",
    "group_velocity": "meter / second",
    "group_velocity_dispersion": "second ** 2 / meter",
    "dispersion": "picosecond / nanometer / kilometer",
    "S_parameter": "picosecond / nanometer ** 2 / kilometer",
}
