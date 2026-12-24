# Study protocol

Committed before the corpus run. Any later change is listed under "Deviations".

**Question.** Given the same valid wwPDB file and default settings, do widely used Python readers return the same model-1 atoms, and does any reader lose resolved residues?

**Readers.** Biopython, gemmi, Biotite, MDAnalysis, mdtraj, ProDy, at the versions in `uv.lock`, each called the way its documentation introduces it, with no optional arguments except selecting model 1.

**Population and sample.** Current PDB entries with at most 50,000 deposited atoms (RCSB search API). IDs are sorted, then 1,000 are drawn with `random.Random(20261225)`. The 20 entries used in the exploratory probe are excluded. Files: mmCIF for every entry, legacy PDB where one is offered.

**Reference.** `atomparity.truth`, a standard-library reader of `_atom_site` / `ATOM`+`HETATM` that keeps every row of the first model. It shares no code with any reader under test.

**Matching.** Coordinates only, at 0.001 Å. Chain and residue labels are never used, because readers legitimately differ on author versus label naming. Atoms sharing a coordinate count as found together, which can only hide a loss, never create one.

**Invariants.** Each holds under any reasonable alternate-location policy, whether "keep all" or "keep one".

| ID | Violated when |
|---|---|
| READ | the reader raises, or exceeds 60 s, on the file |
| RESIDUE | a residue with coordinates in the file has no atom in the output |
| ATOM | a residue is present, but no single conformer's set of atom names is fully covered |
| INVENTED | an output coordinate is absent from model 1 of the file |

**Described, not counted as violations.** Whether all conformers or one are returned; residues whose output is neither one conformer nor all of them ("mixed"); chain counts; PDB-versus-mmCIF differences.

**Primary outcome.** Per reader, the share of mmCIF entries with at least one RESIDUE violation, with a 95% Wilson interval. Secondary: the other invariants, the polymer-only share, and the same on PDB files.

**Checking.** Every distinct class of violation is reduced to a minimal file and inspected by hand before it is described as a reader's behaviour.

## Deviations
1. **Exploratory addition, 25 December 2026, written after the mmCIF sample results and before this run.** In the random sample, many of the residues ProDy did not return were ligands. LigandMPNN reads input with `prody.parsePDB` and publishes three test lists (small molecule, metal, nucleotide). We run its unmodified `parse_PDB` over the legacy PDB file of every listed entry that has one, and count entries where a non-water, non-polymer residue in the file has no atom in what ProDy returns by default. This tests the released inference parser on those entries. It says nothing about how the published benchmark numbers were computed.
2. In legacy PDB files, "polymer" means an `ATOM` record, so modified residues stored as `HETATM` (such as selenomethionine) are counted as non-polymer there. In mmCIF, it means a residue with a `label_seq_id`.
3. **Exploratory addition, 25 December 2026, written after the main results and before this run.** Four of the 17 random-sample entries where ProDy lost something other than water were PanDDA fragment-screen depositions. We therefore run a census, not a sample: every current entry with "PanDDA analysis group deposition" in its title and at most 50,000 atoms (5,599 entries on this date), mmCIF only, with ProDy, and with Biotite as a comparison that also keeps one conformer. Outcome: entries where every copy of a ligand flagged `SUBJECT OF INVESTIGATION` has no atom in the output, among entries that flag one and contain it. Results are also given per deposition group, because entries in a group share processing and are not independent. After seeing that about 2,500 entries included many without that flag, and before the full run, we added a second count over all entries: those losing any residue other than water.
