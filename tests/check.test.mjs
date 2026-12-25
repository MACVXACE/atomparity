// Compares docs/check.js with ProDy's recorded output: node --test tests/check.test.mjs
// tests/test_fixtures.py checks the same record against live ProDy. If study/cache has been
// downloaded, every file in the random sample is compared as well.
import assert from "node:assert/strict";
import { existsSync, readFileSync, readdirSync } from "node:fs";
import { test } from "node:test";
import { gunzipSync } from "node:zlib";
import { check } from "../docs/check.js";

const fixtures = new URL("fixtures/", import.meta.url);
const cache = new URL("../study/cache/", import.meta.url);
const recorded = JSON.parse(readFileSync(new URL("prody.json", fixtures), "utf8"));

function compare(name, text, expected) {
  const got = check(text);
  assert.equal(got.atoms, expected.file_atoms, `${name}: atoms in the file`);
  assert.equal(got.residues.length, expected.file_residues, `${name}: residues in the file`);
  assert.equal(got.kept, expected.returned_atoms, `${name}: atoms ProDy returns`);
  assert.deepEqual(got.lost.map((l) => l.label), expected.lost, `${name}: residues lost`);
}

for (const format of ["cif", "pdb"]) {
  test(`predicts ProDy's output exactly (${format})`, () => {
    const names = Object.keys(recorded).filter((n) => n.endsWith(`.${format}`));
    assert.ok(names.length >= 18);
    for (const n of names) compare(n, readFileSync(new URL(n, fixtures), "utf8"), recorded[n]);
    if (!existsSync(cache)) return;
    for (const file of readdirSync(cache).filter((f) => f.startsWith(`prody.${format}.`))) {
      for (const line of readFileSync(new URL(file, cache), "utf8").trim().split("\n")) {
        const r = JSON.parse(line);
        const packed = readFileSync(new URL(`${r.id}.${format}.gz`, cache));
        compare(r.id, gunzipSync(packed).toString(), r);
      }
    }
  });
}

test("rejects files without atoms", () => {
  assert.throws(() => check("hello"), /No atoms/);
  assert.throws(() => check("_atom_site_anisotrop.id 1"), /No atoms/);
});

test("one-atom mmCIF, quoted names and models", () => {
  const one = "data_X\n_atom_site.label_atom_id \"O5'\"\n_atom_site.label_alt_id B\n_atom_site.auth_seq_id 7\n#\n";
  assert.deepEqual([check(one).atoms, check(one).residues[0].label], [1, "/7"]);
  const pdb = "ATOM      1  N  BALA A   1       0.000   0.000   0.000  1.00 10.00           N";
  assert.equal(check(`MODEL        1\n${pdb}\nENDMDL\nMODEL        2\n${pdb}\nENDMDL`).atoms, 1);
});
