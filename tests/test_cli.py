import gzip
import json
from pathlib import Path
from typing import Any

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


FIXTURES = Path(__file__).parent / "fixtures"
CIF = (FIXTURES / "a_and_b.cif").read_text()
PDB = (FIXTURES / "a_and_b.pdb").read_text()
PACKED = gzip.compress(CIF.encode())
BAD: dict[str, bytes] = {
    "empty.cif": b"",
    "row_cut.cif": CIF.rstrip("#\n")[:-30].encode(),
    "nan.cif": CIF.replace("10.000", "nan").encode(),
    "infinite.cif": CIF.replace("10.000", "inf").encode(),
    "word.cif": CIF.replace("10.000", "abc").encode(),
    "binary.cif": bytes(range(256)) * 50,
    "line_cut.pdb": PDB[:200].encode(),
    "short.pdb": b"ATOM      1  N\n",
    "infinite.pdb": PDB.replace("  10.000", "     inf").encode(),
    "half.cif.gz": PACKED[:-20],
    "corrupt.cif.gz": PACKED[:40] + b"\x00\xff\x13" * 5 + PACKED[55:],
    "not_gzip.cif.gz": CIF.encode(),
    "unknown.xyz": b"3\n",
}


@pytest.mark.parametrize("name", BAD)
def test_damaged_files_exit_2_with_one_clear_line(
    name: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = tmp_path / name
    path.write_bytes(BAD[name])
    assert cli.main([str(path), "-r", "gemmi"]) == 2
    out, err = capsys.readouterr()
    assert out == "" and err.count("\n") == 1 and err.startswith(f"atomparity: {path}: ")


def test_one_bad_file_does_not_hide_the_others(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    good, missing = build.pdb(tmp_path / "x.pdb", GOOD), str(tmp_path / "missing.cif")
    assert cli.main([missing, good, "-r", "gemmi", "--json"]) == 2
    first, second = json.loads(capsys.readouterr().out)
    assert first == {"file": missing, "error": "No such file or directory"}
    assert second["file"] == good and second["readers"]["gemmi"]["ok"] is True


@pytest.mark.parametrize("name", ["x.ent", "x.PDB", "x.mmcif", "x.CIF", "x.cif.gz", "x.PDB.GZ"])
def test_no_reader_is_blamed_for_a_file_name(name: str, tmp_path: Path) -> None:
    text = (CIF if "cif" in name.lower() else PDB).encode()
    path = tmp_path / name
    path.write_bytes(gzip.compress(text) if name.lower().endswith("gz") else text)
    readers = cli.check(str(path), list(cli.READERS))["readers"]
    assert {reader: entry["error"] for reader, entry in readers.items()} == dict.fromkeys(readers)


def test_json_is_the_same_every_time(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    packed = tmp_path / "x.cif.gz"  # Biopython fails on this one, so error text is covered too
    packed.write_bytes(gzip.compress((FIXTURES / "1ejg.cif").read_bytes()))
    outputs = set()
    for _ in range(3):
        cli.main([str(packed), "--json"])
        outputs.add(capsys.readouterr().out)
    assert len(outputs) == 1


def test_missing_reader_is_reported_and_strict_refuses(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    path = build.pdb(tmp_path / "x.pdb", GOOD)
    monkeypatch.setattr(cli, "version", lambda name: None if name == "mdtraj" else "1")
    both = [path, "-r", "gemmi", "-r", "mdtraj"]
    assert cli.main(both) == 0
    assert "not installed: mdtraj" in capsys.readouterr().err
    assert cli.main([*both, "--strict"]) == 2
    assert "pip install mdtraj" in capsys.readouterr().err
    assert cli.main([path, "-r", "gemmi", "--strict"]) == 0


@pytest.mark.parametrize("arguments", [[], ["--timeout", "0", "x.cif"], ["-r", "nope", "x.cif"]])
def test_usage_errors_exit_2(arguments: list[str]) -> None:
    with pytest.raises(SystemExit) as stop:
        cli.main(arguments)
    assert stop.value.code == 2


@pytest.mark.parametrize(("slow_runs", "passes"), [(1, True), (2, False)])
def test_a_slow_first_import_is_not_blamed_on_the_reader(
    slow_runs: int, passes: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    real, calls = cli._isolated, []

    def slow_at_first(reader: str, path: str, timeout: float) -> dict[str, Any]:
        calls.append(reader)
        return real(reader, path, 0.001 if len(calls) <= slow_runs else timeout)

    monkeypatch.setattr(cli, "_isolated", slow_at_first)
    path = build.pdb(tmp_path / "x.pdb", GOOD)
    assert cli.check(path, ["gemmi"])["readers"]["gemmi"]["ok"] is passes
    assert len(calls) == 2


def test_code_in_the_current_folder_is_never_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = build.pdb(tmp_path / "x.pdb", GOOD)
    for name in ("gemmi.py", "json.py"):
        (tmp_path / name).write_text("raise RuntimeError('imported from the current folder')")
    monkeypatch.chdir(tmp_path)
    assert cli.check(path, ["gemmi"])["readers"]["gemmi"]["error"] is None


@pytest.mark.parametrize("value", ["abc", "0", "-1", "nan", "inf"])
def test_bad_timeout_gets_a_plain_message(value: str, capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as stop:
        cli.main(["--timeout", value, "x.cif"])
    assert stop.value.code == 2
    assert f"'{value}' is not a positive number" in capsys.readouterr().err


@pytest.mark.parametrize("name", ["x.cif", "x.pdb"])
def test_byte_order_mark_does_not_hide_an_atom(name: str, tmp_path: Path) -> None:
    path = tmp_path / name
    path.write_text(CIF if name.endswith("cif") else PDB, encoding="utf-8-sig")
    assert cli.check(str(path), ["gemmi"])["atoms"] == 9
