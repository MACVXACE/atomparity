# atomparity

Check whether a structure-file reader returns the atoms that are in your PDB or mmCIF file.

```console
$ git clone https://github.com/MACVXACE/atomparity && cd atomparity
$ curl -O https://files.rcsb.org/download/5e1n.cif
$ uv run --extra readers atomparity 5e1n.cif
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

The exit code is 0 if every reader passes, 1 if one loses or invents atoms or cannot read the file, and 2 if the check could not run. `--json` prints the full result, and `-r NAME` limits the check to one reader. Each reader runs in its own process with a time limit.

## What counts as a failure

When an atom is seen in several positions, the file stores each one as a *conformer* labelled A, B, C and so on. Some libraries return all conformers and some return one. Both are fair choices, so atomparity fails a reader only for things that are wrong either way:

- **lost**: a residue has coordinates in the file, but no atom in the output
- **incomplete**: a residue is returned, but no conformer has all its atoms
- **invented**: the output has a coordinate that is not in the file
- the reader raises an error or hangs

Atoms are matched by coordinates, never by chain or residue label, because libraries name chains differently. `mixed` means a residue combines atoms from different conformers. It is reported, not failed.

## Results

<!-- results:start -->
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
- **PanDDA fragment screens.** All 5,599 entries were checked. Of the 2,899 that mark a ligand as the subject of investigation, ProDy's default returns none of it in 925 (31.9%). This is concentrated: at least 705 are screens of one protein, the SARS-CoV-2 NSP3 macrodomain. In all, 22 of 79 deposition groups are affected. Biotite lost none.
- **LigandMPNN's test lists.** Its own parser, which uses ProDy's default, lost one sulfate ion across 468 entries, and nothing else.
<!-- results:end -->

[PROTOCOL.md](PROTOCOL.md) has the rules. It was committed before the main run, and later additions are marked as such.

## Reading these files with ProDy

[`examples/prody_one_conformer.py`](examples/prody_one_conformer.py) keeps the most occupied conformer of each residue. It passes atomparity on every sampled file where ProDy's default lost or truncated a residue, in both formats.

ProDy's default is documented: `altloc="A"` reads conformer A only. The loss happens when a residue has no conformer A.

## Limits

- The results describe default settings at the versions shown. Most of these libraries have options that change what they return.
- Only model 1 is compared, and only atom positions. Bonds, charges, sequences and assemblies are not checked.
- Two atoms at the same coordinate count as found together, so a loss there would be missed.
- The random sample covers entries that RCSB lists at 50,000 deposited atoms or fewer.

## Reproduce

```sh
uv sync --all-extras
uv run pytest -n 2                     # unit, property and command-line tests
uv run python study/cases.py prody          # minimal files, one feature each
```

`node --test tests/check.test.mjs` compares the web page's rule with ProDy's recorded output on the small files in `tests/fixtures`, and on the whole random sample if you have downloaded it. The Python tests check that record against live ProDy.

`study/sample.txt` and `study/pandda.txt` list the entries. Save each one from `files.rcsb.org/download/` as `study/cache/ID.cif.gz` and `ID.pdb.gz` (PanDDA entries in `study/cache/pandda/`), then run `study/run.py`, `study/pandda.py`, `study/summarise.py` and `study/page.py`.

Structure data comes from the Protein Data Bank (CC0). MIT licence.
