"""Turn study/cache/*.jsonl into study/results.json and print the main table."""

import json
import math
from collections import Counter
from pathlib import Path

HERE = Path(__file__).parent
READERS = ("biopython", "gemmi", "biotite", "mdanalysis", "mdtraj", "prody")


def wilson(hits: int, total: int, z: float = 1.959964) -> tuple[float, float]:
    share = hits / total
    centre = share + z * z / (2 * total)
    spread = z * math.sqrt(share * (1 - share) / total + z * z / (4 * total * total))
    scale = 1 + z * z / total
    return max(0.0, (centre - spread) / scale), min(1.0, (centre + spread) / scale)


def rate(hits: int, total: int) -> dict[str, float | int]:
    low, high = wilson(hits, total)
    return {"entries": hits, "of": total, "share": hits / total, "low": low, "high": high}


def main() -> None:
    records = [
        json.loads(line)
        for path in sorted((HERE / "cache").glob("*.jsonl"))
        for line in path.read_text().splitlines()
    ]
    keys = Counter((r["reader"], r["format"], r["id"]) for r in records)
    assert max(keys.values()) == 1, "an entry was counted twice"
    summary: dict[str, object] = {"rates": {}, "flagged": []}
    for fmt in ("cif", "pdb"):
        sizes = set()
        for reader in READERS:
            rows = [r for r in records if r["reader"] == reader and r["format"] == fmt]
            if not rows:
                continue
            sizes.add(len(rows))
            read = [r for r in rows if not r["error"]]
            total = len(rows)
            entry = {
                "version": rows[0]["version"],
                "RESIDUE": rate(sum(bool(r["lost"]) for r in read), total),
                "RESIDUE_polymer": rate(sum(bool(r["lost_polymer"]) for r in read), total),
                "ATOM": rate(sum(bool(r["partial"]) for r in read), total),
                "INVENTED": rate(sum(bool(r["invented"]) for r in read), total),
                "READ": rate(sum(bool(r["error"]) for r in rows), total),
                "residues_lost": sum(len(r["lost"]) for r in read),
                "polymer_residues_lost": sum(r["lost_polymer"] for r in read),
                "mixed_entries": sum(bool(r["mixed"]) for r in read),
                "alt_entries": sum(bool(r["alt_residues"]) for r in read),
                "keeps_all_conformers": sum(
                    bool(r["alt_residues"]) and r["alt_all"] == r["alt_residues"] for r in read
                ),
                "errors": dict(Counter(r["error"][:60] for r in rows if r["error"])),
            }
            summary["rates"][f"{reader}.{fmt}"] = entry
            print(
                f"{fmt} {reader:<11}{total:>5}",
                *(
                    f"{k}={entry[k]['entries']} [{entry[k]['low']:.1%},{entry[k]['high']:.1%}]"
                    for k in ("RESIDUE", "RESIDUE_polymer", "ATOM", "INVENTED", "READ")
                ),
                f"mixed={entry['mixed_entries']} all={entry['keeps_all_conformers']}"
                f"/{entry['alt_entries']}",
            )
            print("   ", entry["errors"])
        assert len(sizes) <= 1, f"readers saw different numbers of {fmt} files: {sizes}"
    summary["flagged"] = [
        r for r in records if r["error"] or r["lost"] or r["partial"] or r["invented"]
    ]
    (HERE / "results.json").write_text(json.dumps(summary, indent=1) + "\n")


main()
