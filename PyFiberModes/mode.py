"""Mode-family definitions and immutable mode identifiers."""

from enum import Enum
from functools import partial
from PyFiberModes import _solver
from PyFiberModes.exceptions import ValidationError


class Family(str, Enum):
    """Supported scalar and vector mode families."""

    LP = "LP"
    HE = "HE"
    EH = "EH"
    TE = "TE"
    TM = "TM"


class Mode(_solver.Mode):
    """Identify one circular-fiber propagation mode.

    Parameters
    ----------
    family : {'LP', 'HE', 'EH', 'TE', 'TM'}
        Electromagnetic mode family.
    nu : int
        Non-negative azimuthal order.
    m : int
        Positive radial order.
    """
    __slots__ = ()

    def __init__(self, *, family, nu, m):
        """Validate a family label and initialize immutable native orders."""
        try:
            label = Family(family).value
        except (TypeError, ValueError) as error:
            raise ValidationError(f"unknown mode family {family!r}") from error
        if not isinstance(nu, int) or isinstance(nu, bool) or nu < 0:
            raise ValidationError("nu must be a non-negative integer")
        if not isinstance(m, int) or isinstance(m, bool) or m < 1:
            raise ValidationError("m must be a positive integer")
        super().__init__(label, nu, m)

    def __reduce__(self):
        """Reconstruct a mode from its immutable native identity."""
        return partial(Mode, family=self.family, nu=self.nu, m=self.m), ()


#: Predefined HE modes
HE11 = Mode(family='HE', nu=1, m=1)
HE12 = Mode(family='HE', nu=1, m=2)
HE21 = Mode(family='HE', nu=2, m=1)
HE22 = Mode(family='HE', nu=2, m=2)
HE31 = Mode(family='HE', nu=3, m=1)
HE32 = Mode(family='HE', nu=3, m=2)

#: Predefined EH modes
EH11 = Mode(family='EH', nu=1, m=1)

#: Predefined TE - TM modes
TE01 = Mode(family='TE', nu=0, m=1)
TM01 = Mode(family='TM', nu=0, m=1)

#: Predefined LP modes
LP01 = Mode(family='LP', nu=0, m=1)
LP11 = Mode(family='LP', nu=1, m=1)
LP21 = Mode(family='LP', nu=2, m=1)
LP02 = Mode(family='LP', nu=0, m=2)
LP31 = Mode(family='LP', nu=3, m=1)
LP12 = Mode(family='LP', nu=1, m=2)
LP22 = Mode(family='LP', nu=2, m=2)
LP03 = Mode(family='LP', nu=0, m=3)
LP32 = Mode(family='LP', nu=3, m=2)
LP41 = Mode(family='LP', nu=4, m=1)
