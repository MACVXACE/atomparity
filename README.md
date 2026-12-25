# atomparity

Check whether a structure-file reader returns the atoms that are in your PDB or mmCIF file.

**[Try it in your browser](https://macvxace.github.io/atomparity/)**, with no install. Your files stay on your computer.

<!-- example:start -->
```console
$ curl -O https://files.rcsb.org/download/5e1n.cif
$ atomparity 5e1n.cif
5e1n.cif: 6066 atoms, 330 residues in model 1
  reader                 atoms  residues lost  incomplete  invented  conformers
  biopython 1.89          2450              0           0         0  one, some mixed
  gemmi 0.7.5             6066              0           0         0  all
  biotite 2.0.0           2442              0           0         0  one
  mdanalysis 2.11.0       6066              0           0         0  all
  mdtraj 1.11.2           2450              0           0         0  one, some mixed
  prody 2.6.1             1295             94          12         0  one
      lost: A/GLU11, A/LEU18, A/PHE19, A/ASP20, A/LYS21, A/ASP22 and 88 more
```
<!-- example:end -->

## Install

```sh
pip install "atomparity[readers]==0.2.0"
```

`[readers]` installs all six libraries. Leave it out to check only the ones you already have. ProDy is compiled during installation, so it needs a C and C++ compiler and can take several minutes. Python 3.11 or later.

## What counts as a failure

When an atom is seen in several positions, the file stores each one as a *conformer* labelled A, B, C and so on. Some libraries return all conformers and some return one. Both are fair choices, so atomparity fails a reader only for things that are wrong either way:

- **lost**: a residue has coordinates in the file, but no atom in the output
- **incomplete**: a residue is returned, but no conformer has all its atoms
- **invented**: the output has a coordinate that is not in the file
- **cannot read**: the reader raises an error or runs out of time on a file that is valid

Atoms are matched by coordinates, never by chain or residue label, because libraries name chains differently. `mixed` means a residue combines atoms from different conformers. It is reported, not failed.

## In a pipeline

```sh
atomparity --strict --json -r prody structures/*.cif > report.json
```

| Exit code | Meaning |
|---|---|
| 0 | Every reader returned every residue. |
| 1 | A reader lost or invented atoms, or failed on a valid file. |
| 2 | Something was not checked: a file is missing or damaged, or the command is wrong. Takes priority over 1. |

- One damaged file does not stop the others. It appears in the JSON as `{"file": ..., "error": ...}`.
- A reader that is not installed is skipped with a note. `--strict` makes that exit code 2.
- The JSON is the same on every run for the same files and versions.
- Each reader runs in its own process, limited to 60 seconds per file (`--timeout`). If it runs out of time it gets one more try, because the first import after installation can be slow.

In the JSON, each file has `atoms`, `residues` and `readers`. Each reader has `ok`, `version`, `error`, `lost` and `partial` (lists such as `A/GLU11`), `invented`, `mixed` and `returned_atoms`.

## Results

<!-- results:start -->
Every number in this section comes from running the libraries themselves.

1,000 random PDB entries, mmCIF files, default settings, 95% intervals in brackets:

| Library | Lost a residue | Incomplete residue | Could not read |
|---|---|---|---|
| Biopython 1.89 | 0 | 0 | 0 |
| gemmi 0.7.5 | 0 | 0 | 0 |
| Biotite 2.0.0 | 0 | 0 | 0 |
| MDAnalysis 2.11.0 | 0 | 0 | 0 |
| mdtraj 1.11.2 | 0 | 0 | 2 [0.1% to 0.7%] |
| ProDy 2.6.1 | 35 [2.5% to 4.8%] | 6 [0.3% to 1.3%] | 0 |

- Of ProDy's 35 entries, 18 lost only water and 17 lost a ligand, an ion or part of a chain.
- **PanDDA fragment screens.** A separate set: ProDy and Biotite read all 5,599 PanDDA group-deposition entries. Of the 2,899 that mark a ligand as the subject of investigation, ProDy's default returns none of it in 925 (31.9%). This is concentrated: at least 705 are screens of one protein, the SARS-CoV-2 NSP3 macrodomain. In all, 22 of 79 deposition groups are affected. Biotite lost none.
- **LigandMPNN's test lists.** Its own parser, which uses ProDy's default, lost one sulfate ion across 468 entries, and nothing else.
<!-- results:end -->

[PROTOCOL.md](https://github.com/MACVXACE/atomparity/blob/master/PROTOCOL.md) has the rules. It was committed before the main run, and later additions are marked as such.

## Reading these files with ProDy

[`prody_one_conformer.py`](https://github.com/MACVXACE/atomparity/blob/master/examples/prody_one_conformer.py) keeps the most occupied conformer of each residue. It passes atomparity on every sampled file where ProDy's default lost or truncated a residue, in both formats.

ProDy 2.6.1 skips the last atom of an mmCIF file that ends right after its atom table, as files saved by PyMOL and gemmi do, and `altloc="all"` stops with an error on them. Adding a last line with only `#` avoids both. ProDy has [fixed this](https://github.com/prody/ProDy/pull/2183) since that release.

ProDy's default is documented: `altloc="A"` reads conformer A only. The loss happens when a residue has no conformer A. ProDy users reported it in [#1427](https://github.com/prody/ProDy/issues/1427) and [#1968](https://github.com/prody/ProDy/issues/1968), and a maintainer pointed to `altloc="all"`. What this study adds is how often it happens.

## The web page

The page does not run ProDy. It applies ProDy's rule in JavaScript, which gave the same result as ProDy on all 1,929 files of the random sample (1,000 mmCIF and 929 PDB). None of the results above come from the page.

Those files come from the Protein Data Bank. With files written by other programs, ProDy can fail in ways the page does not know. The command line tool runs ProDy itself, so use that for them.

## Limits

- The results describe default settings at the versions shown. Most of these libraries have options that change what they return.
- Only model 1 is compared, and only atom positions. Bonds, charges, sequences and assemblies are not checked.
- Two atoms at the same coordinate count as found together, so a loss there would be missed.
- A file that is cut off between two atom lines looks complete, so the missing part is not noticed.
- The random sample covers entries that RCSB lists at 50,000 deposited atoms or fewer.

## Reproduce

```sh
git clone https://github.com/MACVXACE/atomparity && cd atomparity
uv sync --all-extras
uv run pytest -n 2                     # Python tests
node --test tests/check.test.mjs       # the web page's rule against ProDy's recorded output
uv run python study/cases.py prody     # minimal files, one feature each
```

`study/sample.txt` and `study/pandda.txt` list the entries. Save each one from `files.rcsb.org/download/` as `study/cache/ID.cif.gz` and `ID.pdb.gz` (PanDDA entries in `study/cache/pandda/`), then run `study/run.py`, `study/pandda.py`, `study/summarise.py` and `study/page.py`. The JavaScript test then covers the whole random sample too.

Structure data comes from the Protein Data Bank (CC0). MIT licence. To cite this work, see [CITATION.cff](https://github.com/MACVXACE/atomparity/blob/master/CITATION.cff).

## AI assistance

Claude (Anthropic) was used for code, tests and drafting documents in this repository. The protocol, the libraries and settings tested, and the decision to publish each result are the author's. Every number under Results is written from the study's result files by `study/page.py`, and a test fails if they disagree.
