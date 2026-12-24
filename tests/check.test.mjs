// Compares docs/check.js with ProDy's recorded output on every cached study file.
// node --test tests/check.test.mjs   (needs study/cache; see README)
import assert from "node:assert/strict";
import { existsSync, readFileSync, readdirSync } from "node:fs";
import { test } from "node:test";
import { gunzipSync } from "node:zlib";
import { check } from "../docs/check.js";

const cache = new URL("../study/cache/", import.meta.url);
const skip = !existsSync(cache) && "study/cache is not downloaded";

for (const format of ["cif", "pdb"]) {
  test(`predicts ProDy's lost residues exactly (${format})`, { skip }, () => {
    const files = readdirSync(cache).filter((f) => f.startsWith(`prody.${format}.`));
    const records = files.flatMap((f) =>
      readFileSync(new URL(f, cache), "utf8").trim().split("\n").map(JSON.parse));
    assert.ok(records.length > 900);
    let withLoss = 0;
    for (const r of records) {
      const text = gunzipSync(readFileSync(new URL(`${r.id}.${format}.gz`, cache))).toString();
      const got = check(text);
      assert.equal(got.atoms, r.file_atoms, r.id);
      assert.equal(got.residues.length, r.file_residues, r.id);
      assert.deepEqual(got.lost.map((l) => l.label), r.lost, r.id);
      withLoss += r.lost.length > 0;
    }
    console.log(`${format}: ${records.length} entries identical, ${withLoss} of them with losses`);
  });
}

test("rejects files without atoms", () => {
  assert.throws(() => check("hello"), /No atoms/);
  assert.throws(() => check("_atom_site_anisotrop.id 1"), /No atoms/);
});

test("one-atom mmCIF, quoted names and models", () => {
  const one = "data_X\n_atom_site.label_atom_id \"O5'\"\n_atom_site.label_alt_id B\n_atom_site.auth_seq_id 7\n#\n";
  assert.deepEqual([check(one).atoms, check(one).lost.length], [1, 1]);
  const pdb = "ATOM      1  N  BALA A   1       0.000   0.000   0.000  1.00 10.00           N";
  assert.equal(check(`MODEL        1\n${pdb}\nENDMDL\nMODEL        2\n${pdb}\nENDMDL`).atoms, 1);
});
