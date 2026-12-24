"""Read a structure with ProDy, keeping the most occupied conformer of every residue."""

from collections import defaultdict

import numpy as np
import prody


def parse(path: str) -> prody.Atomic:
    reader = prody.parsePDB if path.endswith((".pdb", ".ent")) else prody.parseMMCIF
    atoms = reader(path, altloc="all")  # every model becomes a coordinate set; model 1 is active
    residues = list(zip(atoms.getChids(), atoms.getResnums(), atoms.getIcodes(), strict=True))
    altlocs = [alt.strip() for alt in atoms.getAltlocs()]
    weight: dict[tuple, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    for residue, alt, occupancy in zip(residues, altlocs, atoms.getOccupancies(), strict=True):
        if alt:
            weight[residue][alt] += occupancy
    best = {residue: max(sorted(alts), key=alts.__getitem__) for residue, alts in weight.items()}
    keep = [not alt or alt == best[residue] for residue, alt in zip(residues, altlocs, strict=True)]
    return atoms[np.flatnonzero(keep)]
