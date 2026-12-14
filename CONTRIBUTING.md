# Contributing to PyFiberModes

Use Python 3.11 or newer, CMake 3.20 or newer, a C++20 compiler and a Fortran compiler such as gfortran. Install development dependencies with `python -m pip install -e ".[testing,documentation]"`, then run `python -m pytest`.

Build the documentation with `make docs`. The configuration and layout come from the published `MartinPdeS-docs` package. Run `make docs-install` first if documentation dependencies are missing; use `make docs PYTHON=/path/to/python` to select an environment. Gallery examples execute during the build.

Releases use semantic version tags. Run `make release patch`, `make release minor`, or `make release major` from a clean `master` checkout; the command creates the release commit, tags it, and pushes both. Publishing workflows run only for `v*` tags.

The Conda recipe is at `conda.recipe/meta.yaml`. Do not commit generated documentation, virtual environments, build artefacts, or caches.

## Shared release versioning

Versions are explicit in `[project].version`; builds never derive versions from
Git. Install the release tool in the interpreter used by Make:

```sh
python -m pip install "martinpdes-maintenance"
make release-check PYTHON=python
```

The `release` extra declares the same tool. The Makefile calls the installed module directly, and
`[tool.mps-maintenance]` declares the package's release files. Use
`python -m martinpdes_maintenance.cli tag vX.Y.Z --dry-run` to preview changes from a clean,
full checkout. The tool aligns configured metadata, commits, and creates an
annotated tag; it never pushes. Existing Makefile publishing shortcuts retain
their push behavior. Fetch remote tags first. With no release tags, `next` uses
the explicit project version as its starting point.

## Updating the README

The README uses `docs/quickstart.py` and figures generated from gallery scripts.
After editing a plotted example, run `make figures PYTHON=python` with the plotting
extra installed. Check the images in `docs/source/_static/figures` and include
them with the changed example.

Edit `readme.yml` and run the following commands from the repository root. Commit the generated README with its inputs.

```sh
python -m pip install --group readme
make readme PYTHON=python
mps-maintenance readme --check
```
