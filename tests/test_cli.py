import json
from pathlib import Path

import build
import pytest
from build import A

from atomparity import cli

GOOD = [A("N", 1), A("CA", 2), A("C", 3), A("O", 4)]


def test_pass_and_json(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    path = build.pdb(tmp_path / "x.pdb", GOOD)
    assert cli.main([path, "-r", "gemmi", "--json"]) == 0
    report = json.loads(capsys.readouterr().out)[0]
    assert report["atoms"] == 4 and report["readers"]["gemmi"]["ok"] is True


def test_loss_sets_exit_code_and_names_the_residue(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    only_b = [a._replace(alt="B", number=2, x=a.x + 9) for a in GOOD]
    path = build.pdb(tmp_path / "x.pdb", GOOD + only_b)
    assert cli.main([path, "-r", "prody"]) == 1
    assert "A/ALA2" in capsys.readouterr().out


def test_bad_input_is_exit_2(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    assert cli.main([str(tmp_path / "missing.cif")]) == 2
    empty = tmp_path / "x.pdb"
    empty.write_text("")
    assert cli.main([str(empty)]) == 2
    assert "no atoms" in capsys.readouterr().err


def test_a_hang_is_reported_not_waited_for(tmp_path: Path) -> None:
    path = build.pdb(tmp_path / "x.pdb", GOOD)
    entry = cli.check(path, ["gemmi"], timeout=0.001)["readers"]["gemmi"]
    assert entry["ok"] is False and "no answer" in entry["error"]


def test_a_dead_process_is_reported(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(cli, "_WORKER", "import os; os._exit(9)")
    entry = cli.check(build.pdb(tmp_path / "x.pdb", GOOD), ["gemmi"])["readers"]["gemmi"]
    assert "exit code 9" in entry["error"]
