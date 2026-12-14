"""PyFiberModes documentation, using the shared MartinPdeS-docs theme."""

from martinpdes_docs import configure


gallery_sections = [
    "basic",
    "SMF28",
    "specialty_fibers",
    "fields",
    "analysis",
    "validation",
    "benchmarks",
]

globals().update(
    configure(
        project="PyFiberModes",
        package="PyFiberModes",
        prefer_installed_package=True,
        version="auto",
        repository="MartinPdeS/PyFiberModes",
        logo="../images/logo-light.svg",
        html_theme_options={"logo": {"image_dark": "../images/logo-dark.svg"}},
        favicon="_static/favicon.png",
        gallery_sections=gallery_sections,
        gallery_default_thumb="_static/thumbnail.png",
        gallery_options={"abort_on_example_error": True},
        logo_text="",
        autodoc_default_options={"members": True},
    )
)
