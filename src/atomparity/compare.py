"""Judge a reader's output against the file, without assuming an alternate-location policy."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict, dataclass, field
from itertools import product
from typing import Any

from .truth import Coord, Row

_NEAR = [d for d in product((-1, 0, 1), repeat=3) if d != (0, 0, 0)]


@dataclass
class Verdict:
    file_atoms: int
    file_residues: int
    returned_atoms: int
    lost: list[str] = field(default_factory=list)
    lost_polymer: int = 0
    partial: list[str] = field(default_factory=list)
    invented: int = 0
    mixed: int = 0
    alt_residues: int = 0
    alt_all: int = 0

    @property
    def ok(self) -> bool:
        return not (self.lost or self.partial or self.invented)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def label(row: Row) -> str:
    _, chain, number, icode = row.residue
    return f"{chain}/{row.comp}{number}{icode}"


def judge(rows: list[Row], returned: list[Coord]) -> Verdict:
    known = {row.coord for row in rows}
    have: set[Coord] = set()
    invented = 0
    for coord in returned:
        if coord in known:
            have.add(coord)
            continue
        # float32 storage can move a coordinate across a rounding boundary
        near = [
            c
            for dx, dy, dz in _NEAR
            if (c := (coord[0] + dx, coord[1] + dy, coord[2] + dz)) in known
        ]
        if near:
            have.update(near)
        else:
            invented += 1

    residues: dict[tuple[str, str, str, str], list[Row]] = defaultdict(list)
    for row in rows:
        residues[row.residue].append(row)

    verdict = Verdict(len(rows), len(residues), len(returned), invented=invented)
    for members in residues.values():
        found = [row for row in members if row.coord in have]
        alts = sorted({row.alt for row in members if row.alt})
        verdict.alt_residues += len(alts) > 1
        if not found:
            verdict.lost.append(label(members[0]))
            verdict.lost_polymer += members[0].polymer
            continue
        conformers = [[r for r in members if r.alt in ("", alt)] for alt in alts or [""]]
        names = {row.name for row in found}
        if not any({r.name for r in conformer} <= names for conformer in conformers):
            verdict.partial.append(label(members[0]))
            continue
        if len(alts) > 1:
            got = {row.coord for row in found}
            if got == {row.coord for row in members}:
                verdict.alt_all += 1
            elif not any(got == {r.coord for r in conformer} for conformer in conformers):
                verdict.mixed += 1
    return verdict
