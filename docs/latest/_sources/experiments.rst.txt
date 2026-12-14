Experiments and numerical validation
====================================

Install the plotting and experiment extras to use the desktop application,
labeled exports and plots. Building from source needs CMake 3.20 or newer
with C++20 and Fortran compilers (for example, gfortran). The build backend provides pybind11. TypedUnit supplies
the shared quantity registry.

.. code-block:: bash

   python -m pip install "PyFiberModes[experiment,plotting]"
   pyfibermodes-studio

Studio uses Tk and Matplotlib. Enter a wavelength in nm. Select a catalog entry or supply custom
layers as a JSON list, for example ``[[4.1, 1.451], [null, 1.444]]``.
Radii are in micrometers and the exterior extends indefinitely. A string
such as ``"main/SiO2/Malitson"`` selects a material from a local PyOptik
snapshot when PyOptik is installed. The propagation view assumes two
identical guides. Specify the coupling in inverse meters and the propagation
length in mm. Optimization needs a target effective index. Save the
settings and a runnable Python script with **Save JSON and Python**.

Tracking branches
-----------------

.. code-block:: python

   import numpy as np
   from TypedUnit import ureg
   from PyFiberModes import Experiment, HE11, HE12

   scan = Experiment(
       fiber="SMF28",
       wavelength=np.linspace(800, 1550, 51) * ureg.nm,
       radius_scale=[1.0, 1.5, 2.0],
       modes=[HE11, HE12],
       tracking="overlap",
       limit=30 * ureg.um,
   )
   result = scan.compute(metrics=("effective_index", "effective_area"), workers=2)
   print(result.status, result.overlap)
   result.plot(y="effective_index")
   result.to_netcdf(path="modes.nc")

Arrays follow radius scale, wavelength and branch order. Catalog names
re-evaluate material indices at every wavelength. Supplying an existing
Fiber holds layer indices fixed. Use ``axis="radius_scale"`` for independent
tapers at each wavelength. Overlap tracking assigns independent scan lines to worker threads.

The default follows mode labels. Use ``tracking="index"`` to sort by descending
effective index. Overlap tracking compares normalized electric samples on a
common Cartesian grid and uses a global one-to-one assignment. Include all
candidate modes of interest. Check convergence in both window and grid size.
A small overlap or unavailable solution makes the assignment ambiguous.
Degenerate groups are aligned as subspaces. A single phase is undefined for
such a group. The returned metrics refer to the assigned eigenmodes, with
phase corrections recorded in radians. A change of assignment can indicate
a crossing. Call result.transitions() to flag changes and local gap minima. Inspect the spectra before interpreting it as an avoided crossing.

``error_estimate`` is a numerical root-location tolerance where available.
It excludes model errors, discretization error and uncertainty in mode identity.
Residuals use the backend's characteristic equation. Missing diagnostics are
NaN. Ordinary single-axis sweeps also expose a status matrix.

Native wavelength sweeps
------------------------

.. code-block:: python

   import numpy as np
   from TypedUnit import ureg
   from PyFiberModes import HE11, LP01, TE01, load_fiber

   fiber = load_fiber(fiber_name="SMF28", wavelength=850 * ureg.nm)
   sweep = fiber.sweep(
       parameters=np.linspace(800, 1000, 128) * ureg.nm,
       modes=[LP01, HE11, TE01],
       metrics=["effective_index", "group_index", "dispersion"],
       workers=4,
   )
   print(sweep["dispersion"], sweep.status)

The native grid evaluates effective index, normalized beta, propagation
constant, velocities, group index, group velocity dispersion, dispersion
and S parameter. Wavelength sweeps keep the input fiber's indices fixed.
The default is one worker. Larger worker counts distribute independent
points and modes across C++ threads, capped by hardware concurrency and
the number of tasks. Each thread writes separate output slots. Inputs
are copied before releasing the GIL and NumPy owns the result arrays.
Use one worker when distributing many sweeps across external processes.

The scalar methods and ordinary sweeps use fourth-order central differences
of the propagation constant with a fractional angular frequency step of
0.001. The first two derivatives share five samples. The third uses seven.
Near cutoff, a missing stencil sample can leave the central index available
while the derivative is NaN and the status is ``metric_failed``.

For material dispersion, use ``Experiment`` with a catalog name. Python
evaluates the material model at seven wavelength samples per point.
The native grid reuses them across modes and radius scales. It compares
the resulting dispersion with the frozen-index calculation. The fine and
coarse fractional wavelength steps are 0.0025 and 0.005. The S parameter
retains the frozen-index angular frequency convention. Custom setters,
cutoff metrics and field-dependent scans retain Python orchestration.

Alternative solvers
-------------------

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import GradedIndex, LP01, solve_profile

   profile = GradedIndex(radius=25 * ureg.um, core_index=1.48 * ureg.dimensionless,
                         cladding_index=1.44 * ureg.dimensionless, alpha=2)
   solution = solve_profile(profile=profile, wavelength=1 * ureg.um,
                            mode=LP01, limit=50 * ureg.um, samples=1200)
   print(solution.unwrap(), solution.residual)

Arbitrary profile callables take a radius vector and return a dimensionless
index vector. The scalar weak-guidance approximation requires a uniform
exterior. Check both cell spacing and outer radius. The C++ extension builds
the symmetric radial operator. Input
arrays are copied to contiguous float64 storage, including strided views.
NumPy owns the outputs. The solvers use the same bundled AMOS Fortran
routines as PyMieSim through ISO C and pybind11. They evaluate J, Y, I, K,
outgoing Hankel functions and their first derivatives for integer orders.
A native bracketed search finds the positive zeros of J for modal cutoffs.
The C++ solver brackets guided modes and applies Brent's method to real
characteristic equations. For concentric layers it propagates decaying
solutions inward and reuses the matched coefficients across a radial grid.
A finite cladding surrounded by air can guide modes below the cladding
index. This distinction matters for thin tapers. For radial LP modes, C++
uses Sturm counts and bisection to isolate the requested eigenvalue.
It reconstructs the field from both ends of the mesh and checks the
residual before converting back to cylindrical coordinates.

Native sweeps use fixed blocks of up to eight samples. Each block starts
with an independent solve. For two layers, previous roots guide the next
bracket search. The solver searches the full mode interval if the prediction
fails. Block boundaries are independent of the worker count.

For constant coupled-mode systems, C++ evaluates the matrix exponential
by scaling and squaring. For variable coupling it integrates with adaptive
Dormand–Prince steps and calls the supplied coupling function at each
stage. Both paths remove the common propagation phase and restore it at
the output positions. Advanced integration options such as events use SciPy.

The experimental resonance solver in ``PyFiberModes.resonances`` refines
one complex root from an initial guess using damped Newton steps in C++. It supports outgoing LP resonances
and axisymmetric TE and TM modes with axial uniaxial indices. With the
exp(i beta z - i omega t) convention positive imaginary index means loss.
Check the residual and repeat with different seeds. This method does not
enumerate the radiation continuum. Use radiation_field to sample a scalar
two-layer state normalized to unit incoming Hankel amplitude. The bend estimator uses a scalar
equivalent index and absorbing box. Its eigenpair residual cannot certify
physical attenuation. Compare a straight guide and vary mesh, aperture and
absorber before drawing conclusions.

The native solver factors a shifted, complex symmetric band matrix and
uses inverse iteration near the supplied index. For N samples per axis,
factor storage grows as N cubed. A singular shift or failure to converge
raises an error. Start with a coarse mesh and check several seeds.

Fields, propagation and design
------------------------------

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import HE11, LP01, load_fiber
   from PyFiberModes.sensitivity import dispersion_components

   fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
   field = fiber.get_mode_field(mode=HE11, limit=20 * ureg.um, n_point=161)
   field.normalize(power=1 * ureg.mW)
   print(field.integrate(region="core"))
   print(field.nonlinear_coefficient(nonlinear_index=2.6e-20 * ureg.m**2 / ureg.W))
   field.plot(components=["Ex", "Ey", "Ez", "Hx", "Hy", "Hz"], show_interfaces=True)
   print(dispersion_components(fiber="SMF28", wavelength=fiber.wavelength, mode=LP01))

Normalization scales both fields on the sampled window. Geometry updates
reset the amplitude. Electric overlap and Stokes observables use the solver's
sampled components. The real amplitude convention does not reconstruct
arbitrary relative longitudinal phases. Energy density assumes nondispersive
media. Use ``dispersion_components`` to compare wavelength-dependent materials
with a frozen-index guide. The material remainder includes interactions with
confinement. A catalog Experiment uses a shared wavelength stencil for dispersion,
material_dispersion, waveguide_dispersion, group_index, group_velocity and
group_velocity_dispersion. The original Fiber methods and the historical
S_parameter metric hold indices fixed.

``propagate_sections`` in ``PyFiberModes.propagation`` retains complex phase
across intervals in a common modal basis. Its evolution convention is
exp(-i beta z) with real propagation constants. Supply any changes of basis
separately. ``power_drift`` measures the signed total power change since launch.
Use ``ModalTarget`` and ``fit_modes`` in ``PyFiberModes.optimization`` for
weighted inverse design, and ``perturb_fiber`` in ``PyFiberModes.sensitivity``
for linear thermal and axial strain perturbations.


Native optimization
-------------------

For one bounded variable with a single minimum, use Brent minimization.
The following example estimates a core radius from an effective index.

.. code-block:: python

    from TypedUnit import ureg
    from PyFiberModes import LP01, load_fiber
    from PyFiberModes.optimization import DesignParameter, ModalTarget, fit_modes

    fiber = load_fiber(fiber_name="SMF28", wavelength=1550 * ureg.nm)
    radius = DesignParameter.layer_radius(layer=0, bounds=(3 * ureg.um, 5 * ureg.um))
    target = ModalTarget(mode=LP01, metric="effective_index",
                         value=1.4475 * ureg.dimensionless,
                         tolerance=1e-6 * ureg.dimensionless)
    fit = fit_modes(fiber=fiber, parameters=[radius], targets=[target],
                    method="bounded", options={"xatol": 1e-6})
    print(fit.success, fit.parameters)

The native search scales each free variable to the unit interval. The local
methods interpret ``xatol`` in the unit of each variable's lower bound.
``Nelder-Mead`` starts at the midpoint. The default ``differential_evolution``
uses best1bin and optionally refines the best point with Nelder-Mead.
Set ``options={"seed": 42}`` for repeatable runs on the same build.
Evaluation counts and trajectories can differ from SciPy. For standard layer
radii and indices, C++ evaluates supported modal targets directly and
Python verifies the final design. Custom setters, constraints, custom
objectives use Python for candidate evaluation. Other methods such as
``L-BFGS-B`` and extended SciPy options continue to use SciPy.
