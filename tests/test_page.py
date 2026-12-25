"""Every number on the web page and in the README must come from the committed result files."""

import importlib.util
from pathlib import Path

from atomparity import __version__

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("page", ROOT / "study" / "page.py")
assert spec and spec.loader
page = importlib.util.module_from_spec(spec)
spec.loader.exec_module(page)


def test_release_files_name_the_current_version() -> None:
    assert f"\nversion: {__version__}\n" in (ROOT / "CITATION.cff").read_text()
    changelog = (ROOT / "CHANGELOG.md").read_text()
    assert changelog.split("\n## ")[1].splitlines()[0] == __version__


def test_page_and_readme_match_the_result_files() -> None:
    html, readme = page.render()
    assert (ROOT / "docs" / "index.html").read_text() == html, "run study/page.py"
    assert (ROOT / "README.md").read_text() == readme, "run study/page.py"
