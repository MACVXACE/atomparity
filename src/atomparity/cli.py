"""Command line: atomparity FILE [FILE ...]"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from . import __version__
from .compare import judge
from .readers import READERS, run, version
from .truth import Coord, FormatError, decode, file_format, load, parse

_WORKER = "from atomparity.cli import _worker; _worker()"


def _worker() -> None:
    """Run one reader in its own process, so a crash or hang cannot affect the others."""
    reader, path, target = sys.argv[1:]
    try:
        output = run(reader, path)
        result: dict[str, Any] = {"coords": output.coords, "chains": output.chains}
    except Exception as error:
        result = {"error": f"{type(error).__name__}: {error}"}
    Path(target).write_text(json.dumps(result))


def _isolated(reader: str, path: str, timeout: float) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder, "out.json")
        # -P: never import a "gemmi.py" or "Bio" that happens to be in the current folder
        command = [sys.executable, "-P", "-c", _WORKER, reader, path, str(target)]
        try:
            done = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return {"error": f"no answer after {timeout:g} s", "timed_out": True}
        if not target.exists():
            return {"error": f"process died with exit code {done.returncode}"}
        result: dict[str, Any] = json.loads(target.read_text())
        return result


def check(path: str, readers: list[str], timeout: float = 60.0) -> dict[str, Any]:
    """Compare each reader's default output with the atoms in one file."""
    kind = file_format(path)
    content = load(path)
    rows = parse(decode(content), kind)
    with tempfile.TemporaryDirectory() as folder:
        plain = path
        if not path.endswith(f".{kind}"):
            # some readers refuse .gz, .ent, .mmcif or .CIF by name alone, which says nothing
            # about the atoms, so all of them get the same content under a plain name
            plain = str(Path(folder, f"structure.{kind}"))
            Path(plain).write_bytes(content)

        def attempt(name: str) -> dict[str, Any]:
            result = _isolated(name, plain, timeout)
            # A library's first import after installation can use up the time on its own,
            # so running out of time counts only if it happens again.
            return _isolated(name, plain, timeout) if result.get("timed_out") else result

        with ThreadPoolExecutor(max_workers=3) as pool:
            raw = list(pool.map(attempt, readers))
    results: dict[str, Any] = {}
    for name, item in zip(readers, raw, strict=True):
        error = item.get("error")
        entry: dict[str, Any] = {
            "version": version(name),
            "error": error.replace(plain, path) if error else None,
        }
        if "coords" in item:
            coords: list[Coord] = [(x, y, z) for x, y, z in item["coords"]]
            verdict = judge(rows, coords)
            entry |= {"ok": verdict.ok, "chains": item["chains"], **verdict.to_dict()}
        else:
            entry["ok"] = False
        results[name] = entry
    return {
        "file": path,
        "atoms": len(rows),
        "residues": len({row.residue for row in rows}),
        "readers": results,
    }


def _policy(entry: dict[str, Any]) -> str:
    if not entry["alt_residues"]:
        return "-"
    if entry["alt_all"] == entry["alt_residues"]:
        return "all"
    return "one, some mixed" if entry["mixed"] else "one"


def _render(report: dict[str, Any]) -> str:
    lines = [f"{report['file']}: {report['atoms']} atoms, {report['residues']} residues in model 1"]
    lines.append(
        f"  {'reader':<21}{'atoms':>7}{'residues lost':>15}{'incomplete':>12}{'invented':>10}"
        "  conformers"
    )
    for name, entry in report["readers"].items():
        title = f"{name} {entry['version']}"
        if entry["error"]:
            lines.append(f"  {title:<21} cannot read: {entry['error'].splitlines()[0][:90]}")
            continue
        lost = f"{len(entry['lost'])}"
        lines.append(
            f"  {title:<21}{entry['returned_atoms']:>7}{lost:>15}{len(entry['partial']):>12}"
            f"{entry['invented']:>10}  {_policy(entry)}"
        )
        if entry["lost"]:
            shown = ", ".join(entry["lost"][:6])
            more = len(entry["lost"]) - 6
            lines.append(f"      lost: {shown}{f' and {more} more' if more > 0 else ''}")
    return "\n".join(lines)


def _seconds(text: str) -> float:
    try:
        value = float(text)
    except ValueError:
        value = 0.0
    if not (value > 0 and math.isfinite(value)):
        raise argparse.ArgumentTypeError(f"{text!r} is not a positive number")
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="atomparity",
        description="Check whether structure-file readers return the atoms that are in the file.",
        epilog="Exit codes: 0, every reader returned every residue. 1, a reader lost or invented "
        "atoms, or failed on a file that is valid. 2, something was not checked: a file could not "
        "be read, or the command was wrong. 2 takes priority over 1.",
    )
    parser.add_argument("files", nargs="+", metavar="FILE", help=".cif, .mmcif, .pdb, .ent or .gz")
    parser.add_argument(
        "-r",
        "--reader",
        action="append",
        choices=sorted(READERS),
        help="only this reader (repeatable)",
    )
    parser.add_argument(
        "--strict", action="store_true", help="exit 2 if a reader is not installed, not skip it"
    )
    parser.add_argument("--json", action="store_true", help="print machine-readable results")
    parser.add_argument(
        "--timeout", type=_seconds, default=60.0, help="seconds per reader and file (default: 60)"
    )
    parser.add_argument("--version", action="version", version=__version__)
    args = parser.parse_args(argv)

    chosen = list(dict.fromkeys(args.reader or READERS))
    installed = [name for name in chosen if version(name)]
    missing = [name for name in chosen if name not in installed]
    if missing:
        print(f"atomparity: not installed: {', '.join(missing)}", file=sys.stderr)
    if not installed or (missing and args.strict):
        print(f"atomparity: to install: pip install {' '.join(missing)}", file=sys.stderr)
        return 2

    reports: list[dict[str, Any]] = []
    for path in args.files:
        try:
            reports.append(check(path, installed, args.timeout))
        except (OSError, FormatError) as error:
            reason = error.strerror if isinstance(error, OSError) and error.strerror else str(error)
            reports.append({"file": path, "error": reason})
            print(f"atomparity: {path}: {reason}", file=sys.stderr)
    shown = reports if args.json else [report for report in reports if "error" not in report]
    if shown:
        print(json.dumps(shown, indent=2) if args.json else "\n\n".join(map(_render, shown)))
    if any("error" in report for report in reports):
        return 2
    return 0 if all(e["ok"] for report in reports for e in report["readers"].values()) else 1


if __name__ == "__main__":
    sys.exit(main())
