import json
from pathlib import Path
from martinpdes_maintenance import cli
import yaml


ROOT = Path(__file__).resolve().parents[2]


def test_release_plans_compiled_wheels_for_all_supported_platforms():
    """Check the platform switches used by the shared release planner."""
    workflow = yaml.safe_load((ROOT / ".github/workflows/deploy_release.yml").read_text(encoding="utf-8"))
    inputs = workflow["jobs"]["release"]["with"]
    assert inputs["pypi_package_type"] == "compiled"
    for platform in ("linux", "macos", "windows"):
        assert inputs.get(f"pypi_build_{platform}") is True, platform


def test_conda_native_package_uses_the_release_python_variant():
    """Keep the compiled extensions and their verification environment on the same Python ABI."""
    recipe = (ROOT / "conda.recipe/meta.yaml").read_text(encoding="utf-8")
    # Skip the build toolchain, whose compiler macros require conda-build.
    sections = "requirements:\n  host:" + recipe.split("  host:", 1)[1]
    for version in ("3.13", "3.14"):
        rendered = yaml.safe_load(sections.replace("{{ PY_VER }}", version))
        requirements = rendered["requirements"]
        for section in (requirements["host"], requirements["run"], rendered["test"]["requires"]):
            assert f"python {version}*" in section


def test_release_metadata_is_synchronized_and_changelog_has_current_version():
    assert cli.main(["--root", str(ROOT), "check"]) == 0


def test_citation_and_zenodo_metadata_agree():
    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    assert citation["title"] == "PyFiberModes"
    assert citation["license"] == zenodo["license"] == "MIT"
    assert citation["repository-code"] == "https://github.com/MartinPdeS/PyFiberModes"
    assert citation["authors"][0]["family-names"] in zenodo["creators"][0]["name"]


def test_release_changelog_rolls_unreleased_entries_forward():
    text = (
        "# Changelog\n\n## [Unreleased]\n\n### Added\n\n- Feature.\n\n"
        "[Unreleased]: https://example.test/compare/v1.0.0...HEAD\n"
    )
    updated = cli.update_changelog(text, "1.1.0", "2026-10-25", "MartinPdeS/PyFiberModes")
    assert "## [Unreleased]\n\n## [1.1.0]" in updated
    assert "compare/v1.1.0...HEAD" in updated
    assert "[1.1.0]:" in updated
