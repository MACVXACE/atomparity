"""The readers under test, each called with its default settings on model 1."""

from __future__ import annotations

import importlib.metadata
import logging
import warnings
from collections.abc import Callable, Iterable
from typing import Any, NamedTuple

from .truth import Coord, milli


class Output(NamedTuple):
    coords: list[Coord]
    chains: int


def _quantise(points: Iterable[Any], scale: float = 1.0) -> list[Coord]:
    return [
        (milli(float(x) * scale), milli(float(y) * scale), milli(float(z) * scale))
        for x, y, z in points
    ]


def _is_cif(path: str) -> bool:
    return path.lower().endswith((".cif", ".mmcif"))


def _biopython(path: str) -> Output:
    from Bio.PDB import MMCIFParser, PDBParser

    parser = MMCIFParser(QUIET=True) if _is_cif(path) else PDBParser(QUIET=True)
    model = next(iter(parser.get_structure("x", path)))
    return Output(_quantise(a.coord for a in model.get_atoms()), len(list(model)))


def _gemmi(path: str) -> Output:
    import gemmi

    model = gemmi.read_structure(path)[0]
    return Output(_quantise(site.atom.pos.tolist() for site in model.all()), len(model))


def _biotite(path: str) -> Output:
    import biotite.structure as struc
    from biotite.structure.io import pdb, pdbx

    if _is_cif(path):
        array = pdbx.get_structure(pdbx.CIFFile.read(path), model=1)
    else:
        array = pdb.PDBFile.read(path).get_structure(model=1)
    return Output(_quantise(array.coord), int(struc.get_chain_count(array)))


def _mdanalysis(path: str) -> Output:
    import MDAnalysis

    universe = MDAnalysis.Universe(path)
    return Output(_quantise(universe.atoms.positions), len(universe.segments))


def _mdtraj(path: str) -> Output:
    import mdtraj

    trajectory = mdtraj.load(path)
    return Output(_quantise(trajectory.xyz[0], 10.0), trajectory.topology.n_chains)


def _prody(path: str) -> Output:
    import prody

    prody.LOGGER.verbosity = "none"  # confProDy() would save this to the user's ~/.prodyrc
    atoms = (prody.parseMMCIF if _is_cif(path) else prody.parsePDB)(path, model=1)
    if atoms is None:
        raise ValueError("reader returned None")
    return Output(_quantise(atoms.getCoords()), atoms.getHierView().numChains())


READERS: dict[str, Callable[[str], Output]] = {
    "biopython": _biopython,
    "gemmi": _gemmi,
    "biotite": _biotite,
    "mdanalysis": _mdanalysis,
    "mdtraj": _mdtraj,
    "prody": _prody,
}


def version(reader: str) -> str | None:
    """Installed version of a reader's package, or None if it is not installed."""
    try:
        return importlib.metadata.version(reader)
    except importlib.metadata.PackageNotFoundError:
        return None


def run(reader: str, path: str) -> Output:
    logging.disable(logging.CRITICAL)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return READERS[reader](path)
