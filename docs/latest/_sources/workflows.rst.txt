From a fiber model to a design
==============================

The bundled SMF28 definition specifies a 4.1 µm core radius, numerical
aperture 0.14 and fused-silica cladding. The outer material extends to
infinity in the guided-mode calculation. These assumptions matter when
comparing the predictions with a real cable.

Which modes survive a wavelength sweep?
---------------------------------------

At 850 nm the core spans more wavelengths than it does at 1550 nm.
The normalized frequency :math:`V=2\pi a\,\mathrm{NA}/\lambda` falls from
4.24 to 2.33. Each higher-order mode reaches cutoff as the propagation
constant approaches the cladding limit.

.. figure:: _static/figures/mode_cutoff.png
   :alt: LP21 and LP02 stop near 941 nm. LP11 stops near 1500 nm. LP01 spans the scan.

   **191 wavelengths, 5 nm apart.** The shaded region starts at the
   calculated LP11 cutoff. Each curve ends at its last guided sample.

In :doc:`the cutoff example <gallery/analysis/plot_mode_cutoff>`, the
normalized propagation constant has shape ``(1, 191, 4)``. The dimensions
are radius scale, wavelength and mode. Indexing with ``[0, :, 1]`` retrieves
LP11 at the original radius. Preserve missing roots as gaps. Check
``result.status`` before interpreting a gap as cutoff, then compare against
``fiber.get_mode_cutoff_wavelength(mode=LP11)``.

How much dispersion does a pulse see?
-------------------------------------

Use ``fiber.sweep(parameters=...)`` to keep the indices of an existing
fiber fixed. Use ``Experiment(fiber="SMF28", ...)`` to reevaluate the
material model at each spectral sample.

.. figure:: _static/figures/dispersion_budget.png
   :alt: LP01 total dispersion crosses zero near 1278 nm. The waveguide contribution is negative at 1550 nm.

   **At 1550 nm**, the material contribution is approximately +22.08
   and the waveguide contribution is −3.37 ps/(nm km). Together they
   give +18.71 ps/(nm km).

The :doc:`dispersion example <gallery/analysis/plot_dispersion_budget>`
brackets the zero between 1275 and 1280 nm and estimates 1278.2 nm by
linear interpolation. For a resolution check, halve the spacing of the
wavelength samples and compare the two crossings. To inspect derivative
sensitivity separately, see :doc:`experiments`.

What core radius fits a target index?
-------------------------------------

Suppose the measured LP01 effective index were 1.4478 at 1550 nm.
Hold the refractive indices fixed and vary the radius from 3 to 5 µm.
A bounded search gives a candidate. A second calculation over the
interval checks whether the residual crosses zero more than once.

.. figure:: _static/figures/radius_fit.png
   :alt: The signed effective-index residual increases across 81 radii and crosses zero at about 4.43 micrometers.

   **One crossing at 4.4302 µm.** The residual is the predicted effective
   index minus the target. The dot shows the bounded fit and the curve
   shows a separate grid of trial radii.

Run :doc:`the radius fit <gallery/analysis/plot_radius_fit>` to inspect
the fitted fiber. A smaller numerical residual does not improve the
precision of the measurement. Repeat the fit at the limits of your
measurement uncertainty to estimate the corresponding radius range.

How much manufacturing margin remains?
---------------------------------------

A nominal radius can pass a cutoff check while the largest permitted
core supports a second mode. For example, take the bundled numerical
aperture of 0.14 and require single-mode operation over 1530–1565 nm.

.. figure:: _static/figures/radius_tolerance.png
   :alt: The 4.10 micrometer tolerance box crosses into the LP11 region. The 4.04 micrometer box stays below cutoff.

   **The shortest wavelength sets the limit at fixed NA.** Each box
   spans the operating band and a ±0.12 µm radius tolerance. The dot
   marks the largest core at the shortest wavelength.

The :doc:`tolerance calculation <gallery/analysis/plot_radius_tolerance>`
gives a radius margin of −37 nm for the original design and +23 nm after
reducing the nominal radius to 4.04 µm. Both estimates assume exact NA.
Use the largest allowed NA when testing a production tolerance.

Further checks
--------------

* :doc:`Compare window size and spacing <getting_started>` before reporting a mode area.
* :doc:`Check power conservation <gallery/analysis/plot_coupled_mode_exchange>` for two coupled modes.
* :doc:`Record the inputs <user_guide/reproducibility>` before comparing devices.
