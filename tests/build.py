"""Build small, valid structure files from a list of atoms."""

from __future__ import annotations

from pathlib import Path
from typing import NamedTuple


class A(NamedTuple):
    name: str
    x: float
    y: float = 0.0
    z: float = 0.0
    alt: str = ""
    comp: str = "ALA"
    number: int = 1
    icode: str = ""
    chain: str = "A"
    occupancy: float = 1.0
    model: int = 1
    hetero: bool = False


TAGS = (  # noqa: SIM905
    "group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id "
    "label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy "
    "B_iso_or_equiv auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num"
).split()


def _values(serial: int, position: int, a: A) -> list[str]:
    name = f'"{a.name}"' if "'" in a.name else a.name
    return [
        "HETATM" if a.hetero else "ATOM", str(serial), a.name[0], name, a.alt or ".", a.comp,
        a.chain, "1", "." if a.hetero else str(position), a.icode or "?",
        f"{a.x:.3f}", f"{a.y:.3f}", f"{a.z:.3f}", f"{a.occupancy:.2f}", "10.00",
        str(a.number), a.comp, a.chain, name, str(a.model),
    ]  # fmt: skip


def cif(path: Path, atoms: list[A]) -> str:
    seen: dict[tuple[str, int, str], int] = {}
    rows = []
    for serial, a in enumerate(atoms, 1):
        position = seen.setdefault((a.chain, a.number, a.icode), len(seen) + 1)
        rows.append(_values(serial, position, a))
    head = "data_TEST\n#\n_entry.id TEST\n#\n"
    if len(rows) == 1:  # the wwPDB writes single-row categories as key-value pairs
        body = "\n".join(f"_atom_site.{t} {v}" for t, v in zip(TAGS, rows[0], strict=True))
    else:
        body = "loop_\n" + "\n".join(f"_atom_site.{t}" for t in TAGS)
        body += "\n" + "\n".join(" ".join(row) for row in rows)
    path.write_text(head + body + "\n#\n")
    return str(path)


def pdb(path: Path, atoms: list[A]) -> str:
    lines = []
    models = len({a.model for a in atoms}) > 1
    current = None
    for serial, a in enumerate(atoms, 1):
        if models and a.model != current:
            if current is not None:
                lines.append("ENDMDL")
            current = a.model
            lines.append(f"MODEL     {a.model:>4}")
        name = a.name if len(a.name) == 4 else f" {a.name:<3}"
        record = "HETATM" if a.hetero else "ATOM  "
        lines.append(
            f"{record}{serial:>5} {name}{a.alt or ' '}{a.comp:>3} {a.chain}{a.number:>4}"
            f"{a.icode or ' '}   {a.x:8.3f}{a.y:8.3f}{a.z:8.3f}{a.occupancy:6.2f} 10.00"
            f"          {a.name[0]:>2}"
        )
    if models:
        lines.append("ENDMDL")
    path.write_text("\n".join([*lines, "END", ""]))
    return str(path)
