"""Rebuild the documentation figures from the executable gallery scripts."""

from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import matplotlib.pyplot as plt


def main():
    """Render the selected examples to PNG files for GitHub and Sphinx."""
    docs = Path(__file__).resolve().parent
    destination = docs / "source" / "_static" / "figures"
    destination.mkdir(exist_ok=True)
    for example in (
        "fields/plot_mode_atlas",
        "analysis/plot_mode_cutoff",
        "analysis/plot_dispersion_budget",
        "analysis/plot_radius_fit",
        "analysis/plot_radius_tolerance",
        "fields/plot_launch_alignment",
        "basic/plot_fiber_LP_modes",
        "basic/plot_mode_field_1",
    ):
        with plt.rc_context(), patch.object(plt, "show"):
            namespace = run_path(str(docs / "examples" / f"{example}.py"))
            figure = namespace["figure"]
            name = Path(example).stem.removeprefix("plot_")
            figure.savefig(destination / f"{name}.png", dpi=160, facecolor=figure.get_facecolor())
            plt.close("all")


if __name__ == "__main__":
    plt.switch_backend("Agg")
    main()
