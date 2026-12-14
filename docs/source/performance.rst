Performance
===========

Field maps exploit cylindrical symmetry: analytical radial fields are solved
once on a radial line, interpolated over the two-dimensional grid, and cached.
Request several components through ``Field.get_components`` so they share the
same radial pass and azimuthal factors.

Practical guidance
------------------

* Reuse a ``Field`` instance when evaluating several derived quantities.
* Request only the components required by an analysis.
* Use modest grids while exploring, then verify final results at higher
  resolution.
* Bound ``max_nu`` and ``max_m`` during automatic mode discovery.
* Prefer ``fiber.sweep`` to hand-written mutation loops; it restores state and
  returns dense, structured arrays.

See :doc:`examples` for reproducible scaling examples.

Comparing several launches
--------------------------

Use one row per launch to compare inputs on a common longitudinal grid.
For example, the first two rows below excite individual modes. The third
excites both modes in quadrature with unit total power.

.. code-block:: python

    import numpy as np
    from TypedUnit import ureg
    from PyFiberModes import CoupledModeSystem

    system = CoupledModeSystem(
        betas=np.full(2, 5.85e6) / ureg.m,
        coupling=np.array([[0, 100], [100, 0]]) / ureg.m,
    )
    positions = np.linspace(0, np.pi / 200, 101) * ureg.m
    launches = np.array([[1, 0], [0, 1], [1, 1j]])
    launches[2] /= np.sqrt(2)
    result = system.propagate_many(initial=launches, z=positions)
    assert result.powers.shape == (101, 3, 2)
    np.testing.assert_allclose(result.powers.magnitude[-1, 0], [0, 1], atol=1e-12)
    np.testing.assert_allclose(result.power_drift.magnitude, 0, atol=1e-12)

    transfer = system.transfer_matrix(z=positions)
    predicted = transfer.magnitude[-1] @ launches.T
    np.testing.assert_allclose(predicted.T, result.amplitudes.magnitude[-1], atol=1e-12)

Each transfer matrix maps a column of input amplitudes to output amplitudes
at one position, including the optical carrier phase. Its first matrix is the
identity. For an end-to-end transfer matrix, supply only the two endpoints
to avoid storing intermediate matrices. For consecutive sections in the
same basis, pass the launch rows to
``PyFiberModes.propagation.propagate_sections``.

Constant Hermitian coupling allows all launches and positions to share one
eigendecomposition per call. Single launches use this approach by default
from 32 samples onward. Variable or non-Hermitian coupling uses independent
solves for each launch. Use ``propagate`` for custom integration options.
