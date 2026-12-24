"""Command line: atomparity FILE [FILE ...]"""

from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from . import __version__
from .compare import judge
from .readers import READERS, run, version
from .truth import Coord, FormatError, read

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
        command = [sys.executable, "-c", _WORKER, reader, path, str(target)]
        try:
            done = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return {"error": f"no answer after {timeout:g} s"}
        if not target.exists():
            return {"error": f"process died with exit code {done.returncode}"}
        result: dict[str, Any] = json.loads(target.read_text())
        return result


def check(path: str, readers: list[str], timeout: float = 60.0) -> dict[str, Any]:
    """Compare each reader's default output with the atoms in one file."""
    rows = read(path)
    with tempfile.TemporaryDirectory() as folder:
        plain = path
        if path.endswith(".gz"):  # not every reader opens gzip, so hand all of them the same text
            plain = str(Path(folder, Path(path).name.removesuffix(".gz")))
            Path(plain).write_bytes(gzip.decompress(Path(path).read_bytes()))
        with ThreadPoolExecutor(max_workers=3) as pool:
            raw = list(pool.map(lambda name: _isolated(name, plain, timeout), readers))
    results: dict[str, Any] = {}
    for name, item in zip(readers, raw, strict=True):
        entry: dict[str, Any] = {"version": version(name), "error": item.get("error")}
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="atomparity",
        description="Check whether structure-file readers return the atoms that are in the file.",
        epilog="Exit code: 0 all readers passed, 1 a reader lost or invented atoms or failed, "
        "2 the check could not run.",
    )
    parser.add_argument("files", nargs="+", metavar="FILE", help=".cif, .mmcif, .pdb, .ent or .gz")
    parser.add_argument(
        "-r", "--reader", action="append", choices=sorted(READERS), help="only this reader"
    )
    parser.add_argument("--json", action="store_true", help="print machine-readable results")
    parser.add_argument("--timeout", type=float, default=60.0, help="seconds per reader and file")
    parser.add_argument("--version", action="version", version=__version__)
    args = parser.parse_args(argv)

    chosen = args.reader or list(READERS)
    installed = [name for name in chosen if version(name)]
    if not installed:
        print("atomparity: none of the requested readers is installed", file=sys.stderr)
        return 2
    reports = []
    for path in args.files:
        try:
            reports.append(check(path, installed, args.timeout))
        except (OSError, EOFError, FormatError, ValueError, IndexError) as error:
            print(f"atomparity: {path}: {error}", file=sys.stderr)
            return 2
    print(json.dumps(reports, indent=2) if args.json else "\n\n".join(map(_render, reports)))
    passed = all(entry["ok"] for report in reports for entry in report["readers"].values())
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
