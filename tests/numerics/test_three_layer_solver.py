#!/usr/bin/env python
# -*- coding: utf-8 -*-

from PyFiberModes.units import ureg

import numpy
import pytest
from PyFiberModes.fiber import load_fiber
from PyFiberModes import HE11, TE01, TM01, EH11, LP01
from tests.numerics.helpers import get_mode_beta


def test_three_layer_solver():
    fiber = load_fiber(fiber_name='SMF28', wavelength=1550e-9 * ureg.meter, add_air_layer=True)

    itr_list = numpy.linspace(1.0, 0.3, 2)

    get_mode_beta(fiber=fiber, mode_list=[LP01, HE11, TE01, TM01, EH11], itr_list=itr_list)


@pytest.mark.parametrize("mode", [TE01, TM01])
def test_multilayer_axisymmetric_fields_are_finite_in_every_region(mode):
    """Evaluate completed TE/TM branches across core, cladding, and air."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter, add_air_layer=True)
    solution = fiber.solve_effective_index(mode=mode)
    assert solution.converged
    for radius in (0.0, 2e-6, 5e-6, 70e-6):
        electric, magnetic = fiber.get_radial_field(mode=mode, radius=radius * ureg.meter)
        for vector in (electric, magnetic):
            assert all(numpy.isfinite(component.magnitude) for component in vars(vector).values())
    assert (electric if mode.family == "TE" else magnetic).z.magnitude == 0
