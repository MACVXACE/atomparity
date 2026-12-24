"""Record, for each reader, which protein residues of one mmCIF file it returns: figure.py FILE."""

import json
import sys
from pathlib import Path

from atomparity.compare import judge, label
from atomparity.readers import READERS, run, version
from atomparity.truth import read

path = sys.argv[1]
rows = read(path)
order = {label(r): r for r in rows if r.polymer}
result = {
    "id": Path(path).stem.upper(),
    "residues": [[r.residue[2], r.comp] for r in order.values()],
    "conformers": [
        "".join(sorted({r.alt for r in rows if r.residue == first.residue and r.alt}))
        for first in order.values()
    ],
    "readers": {},
}
for reader in READERS:
    output = run(reader, path)
    lost = set(judge(rows, output.coords).lost)
    result["readers"][reader] = {
        "version": version(reader),
        "atoms": len(output.coords),
        "present": "".join("0" if name in lost else "1" for name in order),
    }
Path(__file__).with_name("figure.json").write_text(json.dumps(result, indent=1) + "\n")
print(len(order), {k: (v["atoms"], v["present"].count("1")) for k, v in result["readers"].items()})
