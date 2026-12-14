"""Microbenchmarks for modal caching and vectorized field evaluation."""
from PyFiberModes.units import ureg

import numpy as np

from PyFiberModes import HE11, LP01
from PyFiberModes.fiber import load_fiber


def test_cached_effective_index(benchmark):
    """Benchmark the cached effective-index public API."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)
    fiber.get_effective_index(mode=LP01)
    benchmark(fiber.get_effective_index, mode=LP01)


def test_vectorized_index_profile(benchmark):
    """Benchmark vectorized layer lookup over a dense radial grid."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)
    radius = np.linspace(0, 100e-6, 100_000) * ureg.meter
    benchmark(fiber.get_index_profile, radius=radius)


def test_batched_field_components(benchmark):
    """Benchmark one shared radial pass for all Cartesian components."""
    fiber = load_fiber(fiber_name="SMF28", wavelength=1550e-9 * ureg.meter)

    def evaluate():
        """Build a fresh field and evaluate six components together."""
        field = fiber.get_mode_field(mode=HE11, limit=12e-6 * ureg.meter, n_point=101)
        return field.get_components()

    benchmark(evaluate)
