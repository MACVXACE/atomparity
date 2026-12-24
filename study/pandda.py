"""Do fragment-screen ligands survive a default read? pandda.py SHARD/SHARDS, or pandda.py report

Appends one JSON line per entry and skips entries already done.
"""

import gzip
import json
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).parent
CACHE = HERE / "cache" / "pandda"
READERS = ("prody", "biotite")


def shard(index: int, count: int) -> None:
    import gemmi

    from atomparity.compare import judge
    from atomparity.readers import run, version
    from atomparity.truth import read

    out = CACHE / f"{index}of{count}.jsonl"
    done = {json.loads(s)["id"] for s in out.read_text().splitlines()} if out.exists() else set()
    with out.open("a") as sink, tempfile.TemporaryDirectory() as folder:
        for entry in (HERE / "pandda.txt").read_text().split()[index::count]:
            source = CACHE / f"{entry}.cif.gz"
            if entry in done or not source.exists():
                continue
            plain = Path(folder, f"{entry}.cif")
            plain.write_bytes(gzip.decompress(source.read_bytes()))
            rows = read(plain)
            block = gemmi.cif.read(str(plain)).sole_block()
            features = block.find("_pdbx_entity_instance_feature.", ["comp_id", "feature_type"])
            flagged = {r.str(0) for r in features if r.str(1) == "SUBJECT OF INVESTIGATION"}
            copies = defaultdict(set)
            for row in rows:
                if row.comp in flagged and not row.polymer:
                    copies[row.residue].add(row.alt)
            group = block.find_value("_pdbx_deposit_group.group_id") or ""
            record = {
                "id": entry,
                "group": gemmi.cif.as_string(group),
                "ligands": sorted(flagged),
                "conformers": ["".join(sorted(alts)) for alts in copies.values()],
            }
            for reader in READERS:
                try:
                    coords = run(reader, str(plain)).coords
                except Exception as error:
                    record[reader] = {"error": f"{type(error).__name__}: {error}"[:200]}
                    continue
                have = set(coords)
                kept = {r.residue for r in rows if r.residue in copies and r.coord in have}
                record[reader] = {
                    "error": None,
                    "version": version(reader),
                    "copies_lost": len(copies) - len(kept),
                    "other_than_water_lost": [
                        name
                        for name in judge(rows, coords).lost
                        if not name.split("/")[1].startswith(("HOH", "DOD"))
                    ],
                }
            plain.unlink()
            sink.write(json.dumps(record) + "\n")
            sink.flush()


def report() -> None:
    records = [json.loads(s) for p in CACHE.glob("*.jsonl") for s in p.read_text().splitlines()]
    assert len({r["id"] for r in records}) == len(records), "an entry was counted twice"
    eligible = [r for r in records if r["conformers"]]
    summary: dict[str, object] = {"entries": len(records), "with_flagged_ligand": len(eligible)}
    for reader in READERS:
        read = [r for r in eligible if not r[reader]["error"]]
        gone = [r for r in read if r[reader]["copies_lost"] == len(r["conformers"])]
        some = [r for r in read if r[reader]["copies_lost"]]
        groups = Counter(r["group"] for r in eligible)
        hit = Counter(r["group"] for r in gone)
        summary[reader] = {
            "errors": sum(bool(r[reader]["error"]) for r in records),
            "any_entry_losing_more_than_water": sum(
                bool(r[reader].get("other_than_water_lost")) for r in records
            ),
            "every_copy_lost": len(gone),
            "some_copy_lost": len(some),
            "share": len(gone) / len(eligible),
            "groups_affected": len(set(hit) - {""}),
            "groups": len(set(groups) - {""}),
            "by_group": [[g, n, groups[g]] for g, n in hit.most_common() if g],
            "without_group_id": [hit[""], groups[""]],
            "conformer_labels_of_lost": Counter(
                "/".join(sorted(set(r["conformers"]))) for r in gone
            ).most_common(8),
            "ids": sorted(r["id"] for r in gone),
        }
    (HERE / "pandda.json").write_text(json.dumps(summary, indent=1) + "\n")
    for key, value in summary.items():
        shown = {k: v for k, v in value.items() if k != "ids"} if isinstance(value, dict) else value
        print(key, str(shown)[:900])


if sys.argv[1] == "report":
    report()
else:
    shard(*map(int, sys.argv[1].split("/")))
