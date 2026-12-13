"""Public workloads for optical phases, fresh fields and automatic discovery."""

import numpy as np
import pytest
from TypedUnit import ureg
from PyFiberModes import CoupledModeSystem, HE11, HE21, LP01, LP11, TE01, TM01, coupling_matrix, load_fiber


def test_constant_propagation(benchmark):
    """Propagate a pair of matched modes across 100 micrometers."""
    system = CoupledModeSystem(betas=np.full(2, 5.85e6) / ureg.m, coupling=np.array([[0, 100], [100, 0]]) / ureg.m)
    benchmark(lambda: system.propagate(initial=[1, 0], z=np.linspace(0, 1e-4, 51) * ureg.m))


def test_fresh_field(benchmark):
    """Include loading and the first solve for every six-component field."""
    benchmark(
        lambda: load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
        .get_mode_field(mode=HE11, limit=12 * ureg.um, n_point=101)
        .get_components()
    )


def test_automatic_discovery(benchmark):
    """Discover LP modes and evaluate two metrics at 21 wavelengths."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    benchmark(lambda: fiber.sweep(parameters=np.linspace(850, 1550, 21) * ureg.nm, max_nu=2, max_m=2))


@pytest.mark.parametrize("workers", [1, 2, 4])
def test_spectral_grid(benchmark, workers):
    """Time the same 384 dispersion solves across native worker counts."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    waves = np.linspace(800, 1000, 128) * ureg.nm
    benchmark(fiber.sweep, parameters=waves, modes=[LP01, HE11, TE01],
              metrics=["effective_index", "group_index", "dispersion"], workers=workers)


def test_cached_coupling(benchmark):
    """Measure all 15 distinct pairs after the six field grids are sampled."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    fields = [fiber.get_mode_field(mode=mode, limit=12 * ureg.um, n_point=161)
              for mode in (LP01, LP11, HE11, TE01, TM01, HE21)]
    coupling_matrix(fields=fields)
    benchmark(coupling_matrix, fields=fields)


def test_overlap_tracking(benchmark):
    """Track three modes over five wavelengths on 41 by 41 field grids."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
    waves = np.linspace(840, 880, 5) * ureg.nm
    benchmark(fiber.sweep, parameters=waves, modes=[LP01, HE11, TE01], tracking="overlap", n_point=41)


def test_radial_mode(benchmark):
    """Solve the fundamental radial LP mode on the default finite-volume grid."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    result = benchmark(fiber.solve, mode=LP01, backend="radial")
    assert result.converged
