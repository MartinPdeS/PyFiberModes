"""Public Python checks for C++ array layout, lifetime and unit validation."""

import gc
import numpy as np
import pytest
from TypedUnit import ureg
from PyFiberModes import _radial


def test_strided_quantity_and_owned_storage():
    """A reversed, read-only view must be read in logical order."""
    values = np.array([1.44, 9, 1.45, 8, 1.46], dtype=np.float32)[::-2]
    values.flags.writeable = False
    diagonal, upper = _radial.assemble(
        index=values * ureg.dimensionless, wavelength=2 * np.pi * ureg.um, spacing=1000 * ureg.nm, order=0
    )
    expected = values.astype(float) ** 2 - [2, 2, 3.2]
    del values
    gc.collect()
    for array in (diagonal, upper):
        assert array.flags.owndata and array.dtype == np.float64
    np.testing.assert_allclose(diagonal, expected, atol=1e-14)
    np.testing.assert_allclose(upper, [1 / np.sqrt(0.75), 2 / np.sqrt(3.75)])


@pytest.mark.parametrize("index", [[], [1], [[1, 2]], [1, np.nan], [-1, 1], [1j, 1]])
def test_invalid_indices(index):
    """Reject malformed vectors before the native kernel."""
    with pytest.raises((ValueError, TypeError)):
        _radial.assemble(
            index=np.asarray(index) * ureg.dimensionless, wavelength=1 * ureg.um, spacing=1 * ureg.nm, order=0
        )


def test_native_length_boundary():
    """Reject unitless or incompatible wavelength values."""
    for wave in (1, 1 * ureg.second, 0 * ureg.meter):
        with pytest.raises((TypeError, ValueError)):
            _radial.assemble(index=[1, 2] * ureg.dimensionless, wavelength=wave, spacing=1 * ureg.nm, order=0)
