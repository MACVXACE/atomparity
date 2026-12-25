"""Read a structure with ProDy, keeping the most occupied conformer of every residue."""

from collections import defaultdict

import numpy as np
import prody


def parse(path: str) -> prody.Atomic:
    reader = prody.parsePDB if path.endswith((".pdb", ".ent")) else prody.parseMMCIF
    # every model becomes a coordinate set, and model 1 is active
    atoms = reader(path, altloc="all")
    ids = atoms.getChids(), atoms.getResnums(), atoms.getIcodes()
    residues = list(zip(*ids, strict=True))
    altlocs = [alt.strip() for alt in atoms.getAltlocs()]
    weight: dict[tuple, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    occupancies = atoms.getOccupancies()
    for residue, alt, occupancy in zip(residues, altlocs, occupancies, strict=True):
        if alt:
            weight[residue][alt] += occupancy
    best = {r: max(sorted(alts), key=alts.__getitem__) for r, alts in weight.items()}
    keep = [not alt or alt == best[r] for r, alt in zip(residues, altlocs, strict=True)]
    return atoms[np.flatnonzero(keep)]
