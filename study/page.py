"""Render docs/index.html from study/page.html and the result files."""

import json
from html import escape
from pathlib import Path

HERE = Path(__file__).parent
NAMES = {
    "biopython": "Biopython",
    "gemmi": "gemmi",
    "biotite": "Biotite",
    "mdanalysis": "MDAnalysis",
    "mdtraj": "mdtraj",
    "prody": "ProDy",
}


def load(name: str) -> dict:
    return json.loads((HERE / name).read_text())


def cell(rate: dict) -> str:
    if not rate["entries"]:
        return "0"
    return f"{rate['entries']} [{rate['low']:.1%} to {rate['high']:.1%}]"


def table(head: list[str], rows: list[list[str]]) -> str:
    top = "".join(f"<th>{escape(h)}</th>" for h in head)
    body = "".join("<tr>" + "".join(f"<td>{escape(c)}</td>" for c in r) + "</tr>" for r in rows)
    return f"<table><thead><tr>{top}</tr></thead><tbody>{body}</tbody></table>"


def main() -> None:
    results, census, ligands, figure = map(
        load, ("results.json", "pandda.json", "ligands.json", "figure.json")
    )
    rates = results["rates"]
    prody = rates["prody.cif"]
    flagged = [r for r in results["flagged"] if r["reader"] == "prody" and r["format"] == "cif"]
    lossy = [r for r in flagged if r["lost"]]
    water = [r for r in lossy if all("/HOH" in x or "/DOD" in x for x in r["lost"])]
    titles = load("groups.json")
    kept = figure["readers"]["prody"]["present"]
    values = {
        "N": f"{prody['RESIDUE']['of']:,}",
        "LOST": str(len(lossy)),
        "WATER": str(len(water)),
        "NONWATER": str(len(lossy) - len(water)),
        "ALT": str(prody["alt_entries"]),
        "MATCHED": f"{sum(rates[f'prody.{f}']['RESIDUE']['of'] for f in ('cif', 'pdb')):,}",
        "FIGN": str(len(kept)),
        "FIGK": str(kept.count("1")),
        "ELIG": f"{census['with_flagged_ligand']:,}",
        "GONE": f"{census['prody']['every_copy_lost']:,}",
        "GONEP": f"{census['prody']['share']:.1%}",
        "BGONE": str(census["biotite"]["every_copy_lost"] or "none"),
        "NHIT": str(census["prody"]["groups_affected"]),
        "NGROUPS": str(census["prody"]["groups"]),
        "PN": f"{census['entries']:,}",
        "PANY": f"{census['prody']['any_entry_losing_more_than_water']:,}",
        "TOPN": str(census["prody"]["by_group"][0][1]),
        "TOPT": str(census["prody"]["by_group"][0][2]),
        "LMN": str(ligands["entries"]),
        "GROUPS": table(
            ["Deposition group", "Entries missing the ligand", "Of"],
            [
                [f"{titles.get(g, '')} ({g})", str(n), str(total)]
                for g, n, total in census["prody"]["by_group"][:5]
            ],
        ),
        "RATES": table(
            ["Library", "Lost a residue", "Incomplete residue", "Could not read"],
            [
                [f"{NAMES[r]} {rates[f'{r}.cif']['version']}"]
                + [cell(rates[f"{r}.cif"][k]) for k in ("RESIDUE", "ATOM", "READ")]
                for r in NAMES
            ],
        ),
        "DATA": json.dumps(figure).replace("<", "\\u003c"),
    }
    page = (HERE / "page.html").read_text()
    for key, value in values.items():
        page = page.replace("{{" + key + "}}", value)
    assert "{{" not in page, "a placeholder was left unfilled"
    (HERE.parent / "docs" / "index.html").write_text(page)
    print({k: v for k, v in values.items() if len(v) < 40})


main()
