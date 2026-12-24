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

    def is_macrodomain(group: str) -> bool:
        return "macrodomain" in titles[group].lower()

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
        "ZERO": f"{rates['gemmi.cif']['RESIDUE']['high']:.1%}",
        "PN": f"{census['entries']:,}",
        "PANY": f"{census['prody']['any_entry_losing_more_than_water']:,}",
        "MACRO": str(sum(n for g, n, _ in census["prody"]["by_group"] if is_macrodomain(g))),
        "TOPN": str(census["prody"]["by_group"][0][1]),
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
    v = values
    lines = [
        f"{v['N']} random PDB entries, mmCIF files, default settings, 95% intervals in brackets:",
        "",
        "| Library | Lost a residue | Incomplete residue | Could not read |",
        "|---|---|---|---|",
        *(
            f"| {NAMES[r]} {rates[f'{r}.cif']['version']} | "
            + " | ".join(cell(rates[f"{r}.cif"][k]) for k in ("RESIDUE", "ATOM", "READ"))
            + " |"
            for r in NAMES
        ),
        "",
        f"- Of ProDy's {v['LOST']} entries, {v['WATER']} lost only water and {v['NONWATER']} lost "
        "a ligand, an ion or part of a chain.",
        f"- **PanDDA fragment screens.** All {v['PN']} entries were checked. Of "
        f"the "
        f"{v['ELIG']} that mark a ligand as the subject of investigation, ProDy's default returns "
        f"none of it in {v['GONE']} ({v['GONEP']}). This is concentrated: at "
        f"least {v['MACRO']} are screens of one protein, the SARS-CoV-2 NSP3 macrodomain. In all, "
        f"{v['NHIT']} of {v['NGROUPS']} deposition groups are affected. Biotite lost {v['BGONE']}.",
        f"- **LigandMPNN's test lists.** Its own parser, which uses ProDy's default, lost one "
        f"sulfate ion across {v['LMN']} entries, and nothing else.",
    ]
    readme = HERE.parent / "README.md"
    head, rest = readme.read_text().split("<!-- results:start -->")
    tail = rest.split("<!-- results:end -->")[1]
    block = "\n".join(lines)
    readme.write_text(f"{head}<!-- results:start -->\n{block}\n<!-- results:end -->{tail}")
    print({k: x for k, x in values.items() if len(x) < 40})


main()
