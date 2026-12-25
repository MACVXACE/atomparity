"""The recorded ProDy output in tests/fixtures must match what ProDy returns today."""

import json
from pathlib import Path
from typing import Any

import prody
import pytest

from atomparity.compare import judge
from atomparity.readers import run, version
from atomparity.truth import read

FIXTURES = Path(__file__).parent / "fixtures"
RECORD = FIXTURES / "prody.json"
RECORDED: dict[str, Any] = json.loads(RECORD.read_text()) if RECORD.exists() else {}


def record(path: Path) -> dict[str, Any]:
    try:
        coords = run("prody", str(path)).coords
    except ValueError as error:
        if str(error) != "reader returned None":  # what parsePDB gives when it keeps no atom
            raise
        coords = []
    verdict = judge(read(path), coords)
    try:
        (prody.parseMMCIF if path.suffix == ".cif" else prody.parsePDB)(str(path))
        fails = False
    except ValueError:
        fails = True
    return {
        "prody": version("prody"),
        "file_atoms": verdict.file_atoms,
        "file_residues": verdict.file_residues,
        "returned_atoms": verdict.returned_atoms,
        "lost": verdict.lost,
        "lost_polymer": verdict.lost_polymer,
        "partial": verdict.partial,
        "fails_without_model": fails,
    }


@pytest.mark.parametrize("name", RECORDED)
def test_record_matches_live_prody(name: str) -> None:
    expected = {k: v for k, v in RECORDED[name].items() if k != "about"}
    assert record(FIXTURES / name) == expected


def test_fixtures_cover_every_outcome() -> None:
    files = {p.name for p in FIXTURES.iterdir()} - {RECORD.name}
    assert files == set(RECORDED)
    for fmt in ("cif", "pdb"):
        entries = [e for name, e in RECORDED.items() if name.endswith(fmt)]
        water = [bool(e["lost"]) and all("/HOH" in x for x in e["lost"]) for e in entries]
        assert any(water)
        assert any(e["lost_polymer"] for e in entries)
        assert any(len(e["lost"]) > e["lost_polymer"] and not w
                   for e, w in zip(entries, water, strict=True))  # fmt: skip
        assert any(e["partial"] for e in entries)
        assert any(e["returned_atoms"] == e["file_atoms"] for e in entries)
        assert any(not e["lost"] and e["returned_atoms"] < e["file_atoms"] for e in entries)
    assert {e["fails_without_model"] for e in RECORDED.values()} == {True, False}
    # with no blank or "A" label anywhere, the two formats behave differently
    assert RECORDED["nothing_blank_or_a.pdb"]["returned_atoms"] == 0
    assert RECORDED["nothing_blank_or_a.cif"]["returned_atoms"] > 0
