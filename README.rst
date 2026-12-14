PyFiberModes
============

.. image:: https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: PyFiberModes logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: PyFiberModes logo
   :width: 100%

Guided-mode analysis and design for circular optical fibers.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

**Which modes will your fiber guide, and where does the light go?**

PyFiberModes solves circular optical fibers in Python. Load a catalog model or
define concentric layers, then calculate effective indices, vector fields,
dispersion and power transfer. The C++ solvers work in SI. The Python API
accepts and returns quantities through TypedUnit.

`Getting started <https://martinpdes.github.io/PyFiberModes/docs/latest/getting_started.html>`__ ·
`Example gallery <https://martinpdes.github.io/PyFiberModes/docs/latest/examples.html>`__ ·
`API reference <https://martinpdes.github.io/PyFiberModes/docs/latest/code.html>`__ ·
`Migration guide <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/source/migration_guide.rst>`__

|mps-docs| |mps-python|

.. figure:: https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/HEAD/docs/source/_static/figures/mode_atlas.png

   **Four ways to guide light at 850 nm.** The dashed circle marks the core.
   Orange and teal show opposite signs of the horizontal electric field.
   Each mode is scaled to its own peak.
   `Reproduce the maps <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/examples/fields/plot_mode_atlas.py>`__.

Installation
------------

Requires Python ``>=3.11``.

**PyPI**

.. code-block:: bash

   python -m pip install PyFiberModes

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes pyfibermodes

When does the fiber become single mode?
---------------------------------------

Compare the same SMF28 model at three wavelengths. The search counts distinct
LP labels, so it groups equivalent orientations and polarizations together.

.. code-block:: python

   from TypedUnit import ureg
   from PyFiberModes import LP11, load_fiber

   for wavelength_nm in (850, 1310, 1550):
       fiber = load_fiber(fiber_name="SMF28", wavelength=wavelength_nm * ureg.nm)
       modes = fiber.find_modes(families=("LP",), max_nu=3, max_m=2)
       print(wavelength_nm, "nm", *modes)

   cutoff = fiber.get_mode_cutoff_wavelength(mode=LP11)
   print(f"LP11 cutoff = {cutoff.to('nm').magnitude:.1f} nm")

.. figure:: https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/HEAD/docs/source/_static/figures/mode_cutoff.png

   **Four labels at 850 nm, two at 1310 nm, one at 1550 nm.** The LP11 branch
   ends at 1499.7 nm for this idealized 4.1 µm core radius and 0.14 numerical
   aperture. A measured cable can have a different cutoff.
   `Run the sweep <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/examples/analysis/plot_mode_cutoff.py>`__.

`View the example source <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/quickstart.py>`__.

Documentation
-------------

Use the `PyFiberModes documentation <https://martinpdes.github.io/PyFiberModes/>`__ to work through
examples and look up the inputs and return values of individual functions.

From a mode to a measurement
----------------------------

At the final wavelength above, the fundamental mode extends into the
cladding. Sample a 40 µm square to estimate the effective area.

.. code-block:: python

   from PyFiberModes import LP01

   field = fiber.get_mode_field(mode=LP01, limit=20 * ureg.um, n_point=401)
   area = field.get_effective_area().to("um**2")
   print(f"{area.magnitude:.2f} µm²")  # 64.51 µm²

Double the window at fixed spacing, then refine the spacing at fixed
width. This separates missing field tails from grid sampling error.

Explore the model
-----------------

* `Locate zero dispersion <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/examples/analysis/plot_dispersion_budget.py>`__ by separating waveguide and material contributions.
* `Fit a core radius <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/examples/analysis/plot_radius_fit.py>`__ to a target effective index and inspect the signed residual.
* `Follow power exchange <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/examples/analysis/plot_coupled_mode_exchange.py>`__ between two coupled modes.

Install ``PyFiberModes[plotting]`` for the figures. For interactive exploration,
install ``PyFiberModes[experiment,plotting]`` and launch ``pyfibermodes-studio``
on a desktop with Tk. The `usage guide <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/USAGE.rst>`__
covers custom fibers and unit conventions.

Citation
--------

Cite the version used in your calculations with the `software citation metadata <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/CITATION.cff>`__.

Contributing
------------

|mps-ci| |mps-coverage|

For an editable source installation:

.. code-block:: bash

   git clone https://github.com/MartinPdeS/PyFiberModes.git
   cd PyFiberModes
   python -m pip install -e .

For development setup, tests, and pull requests, see the `contributing guide <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/CONTRIBUTING.md>`__.

Contact
-------

For questions, contact `Martin Poinsinet de Sivry-Houle <mailto:martin.poinsinet.de.sivry@gmail.com?subject=PyFiberModes>`__.

License
-------

Read the `PyFiberModes license <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/pyfibermodes.svg?style=flat&labelColor=282D35&logoColor=white&label=Python&logo=python&color=505E70
   :height: 22px
   :alt: Supported Python versions
   :target: https://pypi.org/project/pyfibermodes/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/pyfibermodes.svg?style=flat&labelColor=282D35&logoColor=white&label=PyPI&logo=pypi&color=23679C
   :width: 110px
   :height: 22px
   :alt: PyPI version
   :target: https://pypi.org/project/pyfibermodes/

.. |mps-downloads| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpepy.tech%2Fbadge%2Fpyfibermodes&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=23679C
   :width: 165px
   :height: 22px
   :alt: Total PyPI downloads
   :target: https://pepy.tech/projects/pyfibermodes

.. |mps-pypi-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpypi.org%2Frss%2Fproject%2Fpyfibermodes%2Freleases.xml&query=substring%28%2Frss%2Fchannel%2Fitem%5B1%5D%2FpubDate%2C+6%2C+11%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=pypi&color=23679C
   :width: 167px
   :height: 22px
   :alt: Latest PyPI release date
   :target: https://pypi.org/project/pyfibermodes/#history

.. |mps-docs| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/PyFiberModes/deploy_documentation.yml?style=flat&labelColor=282D35&logoColor=white&label=Docs&logo=readthedocs
   :height: 22px
   :alt: Documentation
   :target: https://martinpdes.github.io/PyFiberModes/

.. |mps-ci| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/PyFiberModes/tests.yml?style=flat&labelColor=282D35&logoColor=white&label=Tests&logo=githubactions
   :height: 22px
   :alt: Tests
   :target: https://github.com/MartinPdeS/PyFiberModes/actions/workflows/tests.yml

.. |mps-coverage| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FPyFiberModes%2Fpython-coverage-comment-action-data%2Fbadge.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Coverage&logo=codecov&color=505E70
   :height: 22px
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyFiberModes/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://img.shields.io/conda/vn/martinpdes/pyfibermodes?style=flat&labelColor=282D35&logoColor=white&label=Conda&logo=anaconda&color=286A50
   :width: 110px
   :height: 22px
   :alt: Conda version
   :target: https://anaconda.org/martinpdes/pyfibermodes

.. |mps-conda-downloads| image:: https://img.shields.io/conda/dn/martinpdes/pyfibermodes?style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=286A50
   :width: 165px
   :height: 22px
   :alt: Total Conda downloads
   :target: https://anaconda.org/martinpdes/pyfibermodes

.. |mps-conda-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fanaconda.org%2Fmartinpdes%2Fpyfibermodes%2Fbadges%2Flatest_release_date.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=anaconda&color=286A50
   :width: 167px
   :height: 22px
   :alt: Latest Conda release date
   :target: https://anaconda.org/martinpdes/pyfibermodes
