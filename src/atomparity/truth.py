"""Reference reader: every atom row of the first model, using only the standard library."""

from __future__ import annotations

import gzip
import re
import zlib
from collections.abc import Iterator
from pathlib import Path
from typing import NamedTuple

Coord = tuple[int, int, int]  # thousandths of an angstrom

_TOKEN = re.compile(r"""'(?:[^']|'(?=\S))*'(?=\s|$)|"(?:[^"]|"(?=\S))*"(?=\s|$)|\S+""")
_BLANK = {"", ".", "?"}


class FormatError(ValueError):
    """The file is not something this reader can treat as a reference."""


class Row(NamedTuple):
    residue: tuple[str, str, str, str]  # label chain, author chain, author number, insertion code
    alt: str
    comp: str
    name: str
    coord: Coord
    polymer: bool


def milli(value: float) -> int:
    return round(value * 1000)


def _coord(x: str, y: str, z: str, where: str, index: int) -> Coord:
    try:
        return milli(float(x)), milli(float(y)), milli(float(z))
    except (ValueError, OverflowError):  # text, "nan" or "inf"
        raise FormatError(f"{where} {index} has no usable coordinates") from None


def file_format(path: str | Path) -> str:
    """Return "cif" or "pdb", judged by the file name."""
    name = Path(path).name.lower().removesuffix(".gz")
    if name.endswith((".cif", ".mmcif")):
        return "cif"
    if name.endswith((".pdb", ".ent")):
        return "pdb"
    raise FormatError("unknown file type (expected .cif, .mmcif, .pdb or .ent, optionally .gz)")


def load(path: str | Path) -> bytes:
    """Return the file's content, decompressed if its name ends in .gz."""
    data = Path(path).read_bytes()
    if not str(path).lower().endswith(".gz"):
        return data
    try:
        return gzip.decompress(data)
    except (EOFError, zlib.error, gzip.BadGzipFile):
        raise FormatError("damaged or incomplete gzip file") from None


def decode(content: bytes) -> str:
    return content.decode("utf-8-sig", errors="replace")  # -sig drops a byte-order mark


def read(path: str | Path) -> list[Row]:
    kind = file_format(path)
    return parse(decode(load(path)), kind)


def parse(text: str, kind: str) -> list[Row]:
    lines = text.splitlines()
    rows = _read_cif(lines) if kind == "cif" else _read_pdb(lines)
    if not rows:
        raise FormatError("no atoms found")
    return rows


def _tokens(line: str) -> list[str]:
    if "'" not in line and '"' not in line and "#" not in line:
        return line.split()
    out = []
    for token in _TOKEN.findall(line):
        if token.startswith("#"):
            break
        quoted = len(token) > 1 and token[0] in "'\"" and token[-1] == token[0]
        out.append(token[1:-1] if quoted else token)
    return out


def _atom_site(lines: list[str]) -> tuple[list[str], Iterator[list[str]]]:
    """Return the column names and rows of the first _atom_site category."""
    start = next((i for i, s in enumerate(lines) if s.lower().startswith("_atom_site.")), None)
    if start is None:
        raise FormatError("no _atom_site category")
    tags: list[str] = []
    values: list[str] = []
    i = start
    while i < len(lines) and lines[i].lower().startswith("_atom_site."):
        parts = _tokens(lines[i])
        tags.append(parts[0].split(".", 1)[1].lower())
        values += parts[1:]
        i += 1
    if values:  # a single atom written as key-value pairs instead of a loop
        if len(values) != len(tags):
            raise FormatError("malformed key-value _atom_site category")
        return tags, iter([values])

    def rows() -> Iterator[list[str]]:
        pending: list[str] = []
        for line in lines[i:]:
            low = line[:6].lower()
            if not pending and (line[:1] in "#_" or low.startswith(("loop_", "data_"))):
                if line.strip() and not line.startswith("#"):
                    return
                continue
            if line.startswith(";"):
                raise FormatError("multi-line text inside _atom_site is not supported")
            pending += _tokens(line)
            while len(pending) >= len(tags):
                yield pending[: len(tags)]
                pending = pending[len(tags) :]
        if pending:
            raise FormatError("truncated _atom_site row")

    return tags, rows()


def _read_cif(lines: list[str]) -> list[Row]:
    tags, rows = _atom_site(lines)
    column = {tag: n for n, tag in enumerate(tags)}

    def pick(*names: str) -> int | None:
        return next((column[n] for n in names if n in column), None)

    x, y, z = (pick(f"cartn_{axis}") for axis in "xyz")
    if x is None or y is None or z is None:
        raise FormatError("_atom_site has no Cartesian coordinates")
    label_chain = pick("label_asym_id", "auth_asym_id")
    chain = pick("auth_asym_id", "label_asym_id")
    number = pick("auth_seq_id", "label_seq_id")
    icode = pick("pdbx_pdb_ins_code")
    alt = pick("label_alt_id")
    comp = pick("label_comp_id", "auth_comp_id")
    name = pick("label_atom_id", "auth_atom_id")
    position = pick("label_seq_id")
    model = pick("pdbx_pdb_model_num")

    def get(row: list[str], index: int | None) -> str:
        value = "" if index is None else row[index]
        return "" if value in _BLANK else value

    out: list[Row] = []
    first: str | None = None
    for index, row in enumerate(rows, 1):
        current = get(row, model)
        if first is None:
            first = current
        if current != first:
            continue
        out.append(
            Row(
                (get(row, label_chain), get(row, chain), get(row, number), get(row, icode)),
                get(row, alt),
                get(row, comp),
                get(row, name),
                _coord(row[x], row[y], row[z], "atom row", index),
                bool(get(row, position)),
            )
        )
    return out


def _read_pdb(lines: list[str]) -> list[Row]:
    out: list[Row] = []
    for index, line in enumerate(lines, 1):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line) < 54:
            raise FormatError(f"line {index} is cut short")
        chain = line[21].strip()
        out.append(
            Row(
                (chain, chain, line[22:26].strip(), line[26].strip()),
                line[16].strip(),
                line[17:20].strip(),
                line[12:16].strip(),
                _coord(line[30:38], line[38:46], line[46:54], "line", index),
                line.startswith("ATOM"),
            )
        )
    return out
