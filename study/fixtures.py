"""Rebuild tests/fixtures: small files plus what ProDy really returns for each: fixtures.py FOLDER

FOLDER holds the entries below, downloaded from files.rcsb.org as ID.cif and ID.pdb.
Real entries are cut down to a few whole residues. Hand-made files cover the branches of ProDy's
reader that are rare in the archive. tests/test_fixtures.py checks the record against live ProDy.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "tests"))

import build
from build import A
from test_fixtures import record

from atomparity.compare import judge
from atomparity.readers import run
from atomparity.truth import Row, read

OUT = Path(__file__).parents[1] / "tests" / "fixtures"
ENTRIES = {
    "7IJ7": "fragment screen: the ligand under study is lost",
    "4LLP": "a ligand is lost",
    "5E1N": "protein residues are lost",
    "3NIR": "only water is lost",
    "6DPP": "ions are lost and nucleotides are incomplete",
    "4FBI": "a residue is incomplete",
    "1EJG": "two residue types at one position, nothing lost",
    "4HHB": "no alternatives, nothing lost",
}


def atoms(number: int, alt: str = "", start: float | None = None, **fields: object) -> list[A]:
    x = number * 10.0 + ord(alt or "@") % 32 if start is None else start
    return [
        A(name, x, i * 1.5, alt=alt, number=number, **fields)  # type: ignore[arg-type]
        for i, name in enumerate(("N", "CA", "C"))
    ]


def water(number: int, alt: str = "") -> A:
    return A("O", number * 10.0, 5.0, alt=alt, comp="HOH", number=number, hetero=True)


def ligand(number: int, alt: str = "") -> list[A]:
    at = number * 10.0 + ord(alt or "@") % 32
    return [A(f"C{i}", at, i * 1.5, 9.0, alt, "LIG", number, hetero=True) for i in (1, 2)]


MADE = {
    "ordered": atoms(1) + atoms(2),
    "a_and_b": atoms(1) + atoms(2, "A", occupancy=0.3) + atoms(2, "B", occupancy=0.7),
    "b_and_c": atoms(1) + atoms(2, "B", occupancy=0.6) + atoms(2, "C", occupancy=0.4),
    "only_b": atoms(1) + atoms(2, "B"),
    "digits_and_lower_case": atoms(1) + atoms(2, "1") + atoms(2, "2") + atoms(3, "a"),
    "side_chain_without_a": [*atoms(1), *atoms(2), *(
        A("CB", 30.0 + i, alt=alt, number=2) for i, alt in enumerate("BC"))],
    "water_only": [*atoms(1), water(101), water(102, "B")],
    "ligand": [*atoms(1), *ligand(201, "A"), *ligand(202, "B"), *ligand(203)],
    "insertion_code": atoms(1) + atoms(2) + atoms(2, "B", 90.0, icode="A"),
    "two_residue_types": atoms(1) + atoms(2, "A", comp="SER") + atoms(2, "B", comp="THR"),
    "two_models": [*atoms(1), *atoms(2, "B"), *atoms(1, start=70.0, model=2),
                   *atoms(2, "B", 80.0, model=2)],
    "two_models_a_and_b": [*atoms(1), *atoms(2, "A"), *atoms(2, "B"),
                           *atoms(1, start=70.0, model=2),
                           *atoms(2, "A", 80.0, model=2), *atoms(2, "B", 90.0, model=2)],
    "two_models_ordered": [*atoms(1), *atoms(2), *atoms(1, start=70.0, model=2),
                           *atoms(2, start=80.0, model=2)],
    "nothing_blank_or_a": atoms(1, "C") + atoms(2, "B") + atoms(3, "C"),
}  # fmt: skip


def choose(rows: list[Row], path: str) -> set[tuple[str, str, str, str]]:
    """Up to three lost residues, one lost water, and one of each other kind."""
    verdict = judge(rows, run("prody", path).coords)
    members: dict[tuple[str, str, str, str], list[Row]] = {}
    for row in rows:
        members.setdefault(row.residue, []).append(row)
    seen: dict[str, int] = {}
    chosen = set()
    for key, group in members.items():
        name = f"{key[1]}/{group[0].comp}{key[2]}{key[3]}"
        is_water = group[0].comp == "HOH"
        split = len({row.alt for row in group}) > 1
        kind = (
            ("lost water" if is_water else "lost")
            if name in verdict.lost
            else "partial"
            if name in verdict.partial
            else "split"
            if split
            else "water"
            if is_water
            else "plain"
        )
        seen[kind] = seen.get(kind, 0) + 1
        if seen[kind] <= (3 if kind == "lost" else 1):
            chosen.add(key)
    return chosen


def cut(entry: str, fmt: str) -> None:
    text = Path(sys.argv[1], f"{entry}.{fmt}").read_text()
    target = OUT / f"{entry.lower()}.{fmt}"
    target.write_text(text)
    rows = read(target)
    chosen = choose(rows, str(target))
    lines = text.splitlines()
    if fmt == "cif":
        start = next(i for i, s in enumerate(lines) if s.startswith("_atom_site."))
        body = next(i for i in range(start, len(lines)) if lines[i].startswith(("ATOM", "HETATM")))
        head, tail = [f"data_{entry}", "#", "loop_", *lines[start:body]], ["#"]
    else:
        body = next(i for i, s in enumerate(lines) if s.startswith(("ATOM  ", "HETATM")))
        head, tail = [], ["END"]
    records = [s for s in lines[body:] if s.startswith(("ATOM ", "HETATM"))][: len(rows)]
    kept = [s for s, row in zip(records, rows, strict=True) if row.residue in chosen]
    target.write_text("\n".join([*head, *kept, *tail]) + "\n")


def main() -> None:
    OUT.mkdir(exist_ok=True)
    about = {}
    for entry, note in ENTRIES.items():
        # 7IJ7 has no legacy PDB file, because its ligand code has five characters
        for fmt in ("cif",) if entry == "7IJ7" else ("cif", "pdb"):
            cut(entry, fmt)
            about[f"{entry.lower()}.{fmt}"] = f"cut from PDB entry {entry}; {note}"
    for name, sample in MADE.items():
        for fmt, write in (("cif", build.cif), ("pdb", build.pdb)):
            write(OUT / f"{name}.{fmt}", sample)
            about[f"{name}.{fmt}"] = "hand-made"
    unknown = Path(build.cif(OUT / "question_mark.cif", atoms(1) + atoms(2, "Q")))
    unknown.write_text(unknown.read_text().replace(" Q ", " ? "))
    about[unknown.name] = "hand-made; ? in place of . for an absent label"
    for name, sample in (
        ("ends_with_atom", atoms(1) + atoms(2)),
        ("ends_with_water", [*atoms(1), water(101)]),
        ("ends_with_b", atoms(1) + atoms(2, "A") + atoms(2, "B")),
        ("two_models_end_with_atom", MADE["two_models_ordered"]),
    ):
        path = Path(build.cif(OUT / f"{name}.cif", sample))
        path.write_text(path.read_text().removesuffix("#\n"))
        about[path.name] = "hand-made; no line after the atom table, as PyMOL and gemmi write it"
    entries = {name: {"about": note, **record(OUT / name)} for name, note in about.items()}
    (OUT / "prody.json").write_text(json.dumps(entries, indent=1) + "\n")
    for name, entry in entries.items():
        print(name, entry["returned_atoms"], "of", entry["file_atoms"], entry["lost"])


main()
