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
  assert.deepEqual(got.incomplete.map((r) => r.label), expected.partial, `${name}: incomplete`);
  if ("fails_without_model" in expected) {
    assert.equal(got.failsWithoutModel, expected.fails_without_model, `${name}: default call`);
  }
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

const cif = readFileSync(new URL("a_and_b.cif", fixtures), "utf8");
const pdb = readFileSync(new URL("a_and_b.pdb", fixtures), "utf8");

test("refuses damaged files with a clear message", () => {
  const refused = [
    ["", /No atoms found/],
    ["hello", /No atoms found/],
    ["<img src=x onerror=alert(1)>", /No atoms found/],
    [String.fromCharCode(...Array(256).keys()), /No atoms found/],
    ["_atom_site_anisotrop.id 1", /No atoms found/],
    ["loop_\n_atom_site.id\n1\n", /no coordinates/],
    [cif.trimEnd().replace(/#$/, "").trimEnd().slice(0, -30), /cut short/],
    [cif.replace("10.000", "nan"), /Atom row \d+ has no usable coordinates/],
    [cif.replace("10.000", "Infinity"), /Atom row \d+ has no usable coordinates/],
    [pdb.slice(0, 200), /Line 3 is cut short/],
    [pdb.replace("  10.000", "     inf"), /Line \d+ has no usable coordinates/],
  ];
  for (const [text, message] of refused) assert.throws(() => check(text), message);
});

test("random damage is read or refused, never a crash", () => {
  let seed = 20261225;
  const random = (n) => (seed = (seed * 48271) % 2147483647) % n;
  let refused = 0;
  for (let i = 0; i < 4000; i++) {
    const text = i % 2 ? cif : pdb;
    const at = random(text.length);
    const junk = String.fromCharCode(...Array.from({ length: random(6) }, () => random(256)));
    try {
      check(text.slice(0, at) + junk + text.slice(at + random(60)));
    } catch (error) {
      assert.equal(error.constructor, Error, `${error}`); // a TypeError would be a bug
      refused++;
    }
  }
  assert.ok(refused > 100 && refused < 3900);
});

test("one-atom mmCIF, quoted names and models", () => {
  const one = "data_X\n_atom_site.label_atom_id \"O5'\"\n_atom_site.label_alt_id B\n_atom_site.auth_seq_id 7\n_atom_site.Cartn_x 1\n_atom_site.Cartn_y 2\n_atom_site.Cartn_z 3\n#\n";
  assert.deepEqual([check(one).atoms, check(one).residues[0].label], [1, "/7"]);
  const pdb = "ATOM      1  N  BALA A   1       0.000   0.000   0.000  1.00 10.00           N";
  assert.equal(check(`MODEL        1\n${pdb}\nENDMDL\nMODEL        2\n${pdb}\nENDMDL`).atoms, 1);
});

test("notices mmCIF files that ProDy 2.6.1 cannot read to the end", () => {
  const flag = (name) => check(readFileSync(new URL(`${name}.cif`, fixtures), "utf8")).endsWithAtom;
  assert.deepEqual(["ends_with_atom", "two_models_end_with_atom", "ordered"].map(flag), [true, true, false]);
  const open = readFileSync(new URL("ends_with_atom.cif", fixtures), "utf8");
  for (const [end, expected] of [["", true], ["\n", false], ["#\n", false]]) {
    assert.equal(check(open + end).endsWithAtom, expected);
  }
  assert.equal(check(open.trimEnd()).endsWithAtom, true);
});
