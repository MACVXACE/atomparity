"""Which ligands reach LigandMPNN's input tensors? ligands.py LIGANDMPNN_FOLDER SHARD/SHARDS

Run with the ProDy version LigandMPNN pins. Prints one JSON line per entry in its test lists.
A ligand is a HETATM residue that is not water and has no N, CA, C backbone.
"""

import gzip
import json
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "src"))
sys.path.insert(0, sys.argv[1])

import prody
from data_utils import parse_PDB

from atomparity.compare import judge, label
from atomparity.readers import _quantise
from atomparity.truth import read

SOURCE = Path(__file__).parent / "cache" / "ligand"
index, count = map(int, sys.argv[2].split("/"))

for source in sorted(SOURCE.glob("*.pdb.gz"))[index::count]:
    with tempfile.TemporaryDirectory() as folder:
        plain = Path(folder, source.name.removesuffix(".gz"))
        plain.write_bytes(gzip.decompress(source.read_bytes()))
        rows = read(plain)
        record: dict[str, object] = {"id": source.name[:4], "prody": prody.__version__}
        try:
            lost = set(judge(rows, _quantise(prody.parsePDB(str(plain), model=1).getCoords())).lost)
            tensors = parse_PDB(str(plain))[0]
        except Exception as error:
            print(json.dumps(record | {"error": f"{type(error).__name__}: {error}"[:200]}))
            continue
    reached = set(_quantise(tensors["Y"].tolist()))
    residues = defaultdict(list)
    for row in rows:
        residues[row.residue].append(row)
    ligands = {
        label(m[0]): m
        for m in residues.values()
        if not any(r.polymer for r in m)
        and m[0].comp not in ("HOH", "DOD", "WAT")
        and not {"N", "CA", "C"} <= {r.name for r in m}
    }
    gone = {name: m for name, m in ligands.items() if name in lost}
    record |= {
        "error": None,
        "ligands": len(ligands),
        "lost": [
            {
                "ligand": name,
                "atoms": len({r.name for r in m}),
                "conformers": "".join(sorted({r.alt for r in m})),
                "in_tensor": any(r.coord in reached for r in m),
            }
            for name, m in gone.items()
        ],
        "protein_residues_lost": sum(
            {"N", "CA", "C"} <= {r.name for r in m} and label(m[0]) in lost
            for m in residues.values()
        ),
    }
    print(json.dumps(record))
