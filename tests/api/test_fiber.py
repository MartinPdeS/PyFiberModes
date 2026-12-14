#!/usr/bin/env python
# -*- coding: utf-8 -*-

from PyFiberModes.units import ureg

import pytest
import numpy


from PyFiberModes.fiber import load_fiber
from PyFiberModes import FiberFactory


def test_fiber_factory():
    factory = FiberFactory(wavelength=1550e-9 * ureg.meter)

    factory.add_layer(
        name="core",
        radius=4e-6 * ureg.meter,
        index=(numpy.linspace(1.464, 1.494, 10)) * ureg.dimensionless
    )

    factory.add_layer(name="cladding", radius=float("inf") * ureg.m, index=1.4444 * ureg.dimensionless)

    print(factory)


def test_fiber_loader():
    smf28 = load_fiber(fiber_name='SMF28', wavelength=1310e-9 * ureg.meter)

    print(smf28)


if __name__ == "__main__":
    pytest.main(["-W error", __file__])

# -
