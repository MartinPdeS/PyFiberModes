"""PyFiberModes documentation, using the shared MartinPdeS-docs theme."""

from pathlib import Path
from martinpdes_docs import configure


docs_source = Path(__file__).resolve().parent
gallery_sections = [
    "basic",
    "SMF28",
    "specialty_fibers",
    "fields",
    "analysis",
    "validation",
    "benchmarks",
]

featured = {
    "gallery/fields/plot_mode_atlas": {"title": "Read four LP field patterns", "tags": ["nodes", "LP21", "phase"]},
    "gallery/analysis/plot_mode_cutoff": {"title": "Find the single-mode band", "tags": ["cutoff", "LP11", "V number"]},
    "gallery/fields/plot_launch_alignment": {"title": "Align a Gaussian beam", "tags": ["overlap", "coupling", "loss"]},
    "gallery/analysis/plot_dispersion_budget": {"title": "Find zero dispersion", "tags": ["material", "waveguide", "group velocity"]},
}
introductory = {
    "mode_atlas", "mode_field", "mode_cutoff", "guided_mode_discovery", "smf28",
    "refractive_index_profile", "specialty_fiber_catalog", "effective_index_bounds",
}
advanced = {
    "radius_tolerance", "radius_fit", "comparison_solvers", "solver_report",
    "vector_components", "U_vs_V", "coupled_mode_exchange", "transfer_matrix",
}
examples = {
    **featured,
    "gallery/analysis/plot_transfer_matrix": {"tags": ["phase", "coupling", "interference", "propagate_many"]},
    "gallery/basic/plot_mode_field_1": {"tags": ["power", "Poynting", "HE11"]},
    "gallery/basic/plot_fiber_LP_modes": {"tags": ["delay", "group index"]},
    "gallery/analysis/plot_radius_tolerance": {"tags": ["manufacturing", "cutoff", "LP11"]},
}
for script in sorted((docs_source.parent / "examples").glob("*/plot_*.py")):
    name = script.stem.removeprefix("plot_")
    card = examples.setdefault(f"gallery/{script.parent.name}/{script.stem}", {})
    card["difficulty"] = "Beginner" if name in introductory else "Advanced" if name in advanced else "Intermediate"

globals().update(
    configure(
        project="PyFiberModes",
        package="PyFiberModes",
        prefer_installed_package=True,
        version="auto",
        docs_root=docs_source,
        profile="scientific-gallery",
        homepage={
            "eyebrow": "Python documentation",
            "description": "Solve guided modes in optical fibers. Map their fields, find cutoff wavelengths and predict how pulses travel through the fiber.",
            "links": {"Get started": "getting_started", "Explore examples": "examples"},
            "install": "pip install PyFiberModes",
            "image": "_static/guided-mode.svg",
            "image_alt": "LP21 in the SMF28 model at 850 nm. Four lobes of the horizontal electric field alternate in sign around the fiber axis.",
            "featured": list(featured),
        },
        gallery={"index": "examples", "card_width": 238, "examples": examples},
        logo_alt_text="PyFiberModes",
        repository="MartinPdeS/PyFiberModes",
        logo="../images/logo-light.svg",
        html_theme_options={"logo": {"image_dark": "../images/logo-dark.svg"}},
        favicon="_static/favicon.png",
        gallery_sections=gallery_sections,
        gallery_default_thumb="_static/thumbnail.png",
        gallery_options={"abort_on_example_error": True, "thumbnail_size": (600, 324)},
        logo_text="",
        autodoc_default_options={"members": True},
    )
)

numpydoc_show_class_members = False
