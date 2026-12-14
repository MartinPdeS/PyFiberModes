"""Check the AMOS bindings against SciPy and cylindrical identities."""

from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pytest
from scipy import special
from PyFiberModes import _bessel


@pytest.mark.parametrize("name", ["jn", "yn", "iv", "kn", "hankel1", "jvp", "yvp", "ivp", "kvp", "h1vp"])
@pytest.mark.parametrize("order", [-2, -1, 0, 1, 7])
def test_bessel_values(name, order):
    """Cover strided real and complex arrays and the scalar paths used by root solvers."""
    function = getattr(_bessel, name)
    reference = getattr(special, {"kn": "kv", "yn": "yv"}.get(name, name))
    grid = np.geomspace(1e-4, 90, 24).reshape(4, 6)
    for values in (grid, grid + 0.4j, -grid - 0.2j):
        argument = values[::-1, ::2]
        argument.flags.writeable = False
        actual = function(order, argument)
        assert actual.flags.owndata
        np.testing.assert_allclose(actual, reference(order, argument), rtol=2e-12, atol=1e-13)
        scalar = argument[2, 1].item()
        np.testing.assert_allclose(function(order, scalar), reference(order, scalar), rtol=2e-12, atol=1e-13)


@pytest.mark.parametrize("order", [0, 1, 2, 7, 45])
def test_cutoff_roots(order):
    """Count only positive zeros even for orders with a zero at the origin."""
    actual = _bessel.jn_zeros(order, 16)
    np.testing.assert_allclose(actual, special.jn_zeros(order, 16), atol=4e-14, rtol=1e-15)
    np.testing.assert_allclose(_bessel.jn(order, actual), 0, atol=1e-14)


def test_axis_and_invalid_arguments():
    """Handle the exact origin and preserve invalid samples as nonfinite."""
    assert _bessel.j0(0) == _bessel.i0(0) == 1
    assert _bessel.j1(0) == _bessel.i1(0) == 0
    assert _bessel.jvp(1, 0) == _bessel.ivp(1, 0) == 0.5
    assert _bessel.k0(0) == np.inf
    assert _bessel.y0(0) == -np.inf
    assert np.isnan(_bessel.k1(-1))
    assert np.isnan(_bessel.jn(2, np.nan))
    assert _bessel.j1(np.empty((0, 3))).shape == (0, 3)
    with pytest.raises(ValueError):
        _bessel.jn_zeros(1, 0)
    with pytest.raises(TypeError):
        _bessel.kn(0, ["x"])


def test_parallel_wronskian():
    """Check independent calls with concurrent Fortran workspaces."""
    arguments = np.linspace(0.01, 50, 2048)
    with ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(wronskian, [arguments] * 8):
            np.testing.assert_allclose(result, 2 / (np.pi * arguments), rtol=2e-12)


def wronskian(arguments):
    """Compute J Y' - J' Y at order two."""
    return _bessel.jn(2, arguments) * _bessel.yvp(2, arguments) - _bessel.jvp(2, arguments) * _bessel.yn(2, arguments)
