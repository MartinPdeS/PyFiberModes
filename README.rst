PyFiberModes
============

.. image:: https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/HEAD/docs/source/_static/logo.png
   :alt: PyFiberModes logo
   :width: 100%

Guided-mode analysis and design for circular optical fibers.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

Find the modes supported by a circular optical fiber at a given wavelength. Compare
effective indices, inspect field profiles, and follow modes as the wavelength or
fiber geometry changes.

See the `usage guide <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/USAGE.rst>`__ for further examples and implementation details.

|mps-docs| |mps-python|

Installation
------------

Requires Python ``>=3.11``.

**PyPI**

.. code-block:: bash

   python -m pip install PyFiberModes

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes pyfibermodes

Discover the guided modes of a fiber
------------------------------------

Discover the supported linearly polarized modes and compare their effective
indices at one wavelength.

.. code-block:: python

   from PyFiberModes.units import ureg

   import matplotlib.pyplot as plt

   from PyFiberModes.analysis import find_modes
   from PyFiberModes.fiber import load_fiber

   fiber = load_fiber("SMF28", wavelength=1310e-9 * ureg.meter)
   modes = find_modes(fiber, families=("LP",), max_nu=3, max_m=3)
   effective_indices = [fiber.get_effective_index(mode) for mode in modes]

   # %%
   figure, axis = plt.subplots()
   axis.bar([str(mode) for mode in modes], effective_indices)
   axis.set(xlabel="Guided mode", ylabel="Effective index", title="SMF-28 at 1310 nm")
   axis.ticklabel_format(axis="y", useOffset=False)
   plt.show()

`View the example source <https://github.com/MartinPdeS/PyFiberModes/blob/HEAD/docs/examples/analysis/plot_guided_mode_discovery.py>`__.

Documentation
-------------

Use the `PyFiberModes documentation <https://martinpdes.github.io/PyFiberModes/>`__ to work through
examples and look up the inputs and return values of individual functions.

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
