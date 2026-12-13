#!/usr/bin/env python
# -*- coding: utf-8 -*-

from PyFiberModes.units import ureg

import numpy
import pytest

from PyFiberModes import HE11, TE01, TM01, HE21, EH11, HE31, HE12, LP01
from PyFiberModes import ConvergenceError, UnsupportedGeometryError, ValidationError
from PyFiberModes.fiber import get_fiber_from_delta_and_V0
from PyFiberModes.fiber import load_fiber
from tests.numerics.helpers import get_mode_beta


def test_validation_cutoff_wavelength():
    """ Validation data are from Table 3.6 of Jacques Bures """
    fiber = get_fiber_from_delta_and_V0(delta=0.3, V0=5, cladding_index=1.444 * ureg.dimensionless, wavelength=1310e-9 * ureg.meter)

    mode_list = [HE11, TE01, TM01, HE21, EH11, HE31, HE12]
    val_list = [0, 2.405, 2.405, 2.853, 3.832, 4.342, 3.832]

    for mode, val in zip(mode_list, val_list):
        cutoff_V0 = fiber.get_mode_cutoff_v0(mode=mode)
        assert numpy.isclose(cutoff_V0, val, atol=1e-3), f"Mode {mode} cutoff V0 do not match validation data."


def test_two_and_three_layer_solver():
    kwargs = dict(fiber_name='SMF28', wavelength=1550e-9 * ureg.meter)

    fiber_2L = load_fiber(**kwargs, add_air_layer=False)
    fiber_3L = load_fiber(**kwargs, add_air_layer=True)

    itr_list = numpy.linspace(1.0, 0.3, 50)

    kwargs = dict(mode_list=[LP01], itr_list=itr_list)

    data_3L = get_mode_beta(fiber=fiber_3L, **kwargs)
    data_2L = get_mode_beta(fiber=fiber_2L, **kwargs)

    beta_3L = data_3L['LP01']
    beta_2L = data_2L['LP01']

    # Once LP01 propagates in the cladding the outer air interface is
    # essential. Compare those four samples to the full complex matching
    # solution with a decaying exterior, not an infinite cladding.
    numpy.testing.assert_allclose(beta_3L[:-4], beta_2L[:-4], atol=1e-4, rtol=0)
    numpy.testing.assert_allclose(
        beta_3L[-4:],
        [1.443998621225744, 1.443957053294626, 1.443915108353214, 1.443871729135905],
        atol=1e-10, rtol=0,
    )
    assert numpy.all(beta_3L[-4:] < fiber_3L.layers[1].refractive_index.magnitude)


def test_unsupported_geometry_raises_a_domain_error():
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter, add_air_layer=True)
    with pytest.raises(UnsupportedGeometryError, match="exactly two"):
        fiber.get_U_parameter(mode=LP01)


def test_invalid_mode_and_derivative_failure_are_not_silenced():
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)
    with pytest.raises(ValidationError, match="Mode instance"):
        fiber.solve_effective_index(mode="LP01")

    with pytest.raises(ConvergenceError, match="group-index derivative"):
        fiber.get_group_index(mode=TE01)
