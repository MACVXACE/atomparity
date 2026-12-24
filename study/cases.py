"""Minimal files, each isolating one feature the PDB archive really uses.

cases.py READER prints one JSON line per case and format.
"""

import json
import signal
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "tests"))

import build
from build import A

from atomparity.compare import judge
from atomparity.readers import run, version
from atomparity.truth import read

NAMES = ("N", "CA", "C", "O", "CB")


def residue(number: int, **fields: object) -> list[A]:
    """Five atoms; every residue, conformer and model sits at its own coordinates."""
    offset = number * 4.0 + ord(str(fields.get("alt") or "@")) - 64
    offset += 40.0 * ord(str(fields.get("icode") or "@")) - 2560
    offset += 100.0 * (int(str(fields.get("model", 1))) - 1)
    return [
        A(name, offset, i * 1.4, number=number, **fields)  # type: ignore[arg-type]
        for i, name in enumerate(NAMES)
    ]


R = residue
CASES: dict[str, list[A]] = {
    "ordered": R(1) + R(2) + R(3),
    "single atom": R(1)[:1],
    "conformers A and B": R(1) + R(2, alt="A", occupancy=0.6) + R(2, alt="B", occupancy=0.4) + R(3),
    "B has higher occupancy": R(1)
    + R(2, alt="A", occupancy=0.3)
    + R(2, alt="B", occupancy=0.7)
    + R(3),
    "conformers B and C, no A": R(1)
    + R(2, alt="B", occupancy=0.6)
    + R(2, alt="C", occupancy=0.4)
    + R(3),
    "only conformer B": R(1) + R(2, alt="B", occupancy=0.5) + R(3),
    "conformers 1 and 2": R(1) + R(2, alt="1", occupancy=0.6) + R(2, alt="2", occupancy=0.4) + R(3),
    "conformer with zero occupancy": R(1) + R(2, occupancy=0.0) + R(3),
    "two residue types at one position": R(1)
    + R(2, alt="A", comp="SER", occupancy=0.6)
    + R(2, alt="B", comp="THR", occupancy=0.4)
    + R(3),
    "two residue types, shared backbone": R(1)
    + R(2, comp="SER")[:4]
    + R(2, alt="A", comp="SER", occupancy=0.6)[4:]
    + R(2, alt="B", comp="THR", occupancy=0.4)[4:]
    + R(3),
    "insertion codes": R(1) + R(2) + R(2, icode="A") + R(2, icode="B") + R(3),
    "negative residue numbers": R(-1) + R(0) + R(1),
    "two models": [*R(1), *R(2), *R(1, model=2), *R(2, model=2)],
    "models of different size": [*R(1), *R(2), *R(1, model=2)],
    "ligand sharing a chain": R(1) + R(2) + R(301, comp="GOL", hetero=True),
}


def expire(*_: object) -> None:
    raise TimeoutError


def main() -> None:
    reader = sys.argv[1]
    signal.signal(signal.SIGALRM, expire)
    with tempfile.TemporaryDirectory() as folder:
        for case, atoms in CASES.items():
            for fmt, write in (("cif", build.cif), ("pdb", build.pdb)):
                path = write(Path(folder, f"case.{fmt}"), atoms)
                record = {"case": case, "format": fmt, "reader": reader, "version": version(reader)}
                signal.alarm(20)
                try:
                    output = run(reader, path)
                    record |= {"error": None, **judge(read(path), output.coords).to_dict()}
                except Exception as error:
                    record["error"] = f"{type(error).__name__}: {error}"[:200]
                signal.alarm(0)
                print(json.dumps(record))


main()
