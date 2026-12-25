// Predicts what ProDy's default (altloc "A") leaves out of a structure file.
// tests/check.test.mjs compares these predictions with ProDy's real output.

const WATER = new Set(["HOH", "DOD", "WAT"]);
const TOKEN = /'(?:[^']|'(?=\S))*'(?=\s|$)|"(?:[^"]|"(?=\S))*"(?=\s|$)|\S+/g;

const finite = (...values) =>
  values.every((v) => v !== undefined && v.trim() !== "" && Number.isFinite(Number(v)));

function tokens(line) {
  if (!/['"#]/.test(line)) return line.trim().split(/\s+/).filter(Boolean);
  const out = [];
  for (const t of line.match(TOKEN) ?? []) {
    if (t[0] === "#") break;
    const quoted = t.length > 1 && (t[0] === "'" || t[0] === '"') && t.at(-1) === t[0];
    out.push(quoted ? t.slice(1, -1) : t);
  }
  return out;
}

function* cifRows(lines) {
  const start = lines.findIndex((l) => /^_atom_site\./i.test(l));
  const column = {};
  let width = 0;
  let single = [];
  let i = start;
  for (; i < lines.length && /^_atom_site\./i.test(lines[i]); i++) {
    const parts = tokens(lines[i]);
    column[parts[0].slice(11).toLowerCase()] = width++;
    single = single.concat(parts.slice(1));
  }
  const raw = (row, name) => (name in column ? row[column[name]] : ".");
  const pick = (row, ...names) => {
    const value = raw(row, names.find((n) => n in column));
    return value === "." || value === "?" ? "" : value;
  };
  if (!["cartn_x", "cartn_y", "cartn_z"].every((name) => name in column)) {
    throw new Error("The atom table has no coordinates.");
  }
  let count = 0;
  const make = (row) => {
    count++;
    if (!finite(...["cartn_x", "cartn_y", "cartn_z"].map((name) => row[column[name]]))) {
      throw new Error(`Atom row ${count} has no usable coordinates.`);
    }
    return fields(row);
  };
  const fields = (row) => ({
    model: pick(row, "pdbx_pdb_model_num"),
    unit: pick(row, "label_asym_id", "auth_asym_id"),
    chain: pick(row, "auth_asym_id", "label_asym_id"),
    number: pick(row, "auth_seq_id", "label_seq_id"),
    icode: pick(row, "pdbx_pdb_ins_code"),
    alt: raw(row, "label_alt_id").replace(/^\.$/, ""), // ProDy reads "?" as a label
    comp: pick(row, "label_comp_id", "auth_comp_id"),
    name: pick(row, "label_atom_id", "auth_atom_id"),
    polymer: pick(row, "label_seq_id") !== "",
  });
  if (single.length) {
    if (single.length !== width) throw new Error("The atom table is malformed.");
    yield make(single);
    return;
  }
  let pending = [];
  for (; i < lines.length; i++) {
    const line = lines[i];
    if (!pending.length && (/^[#_]/.test(line) || /^(loop_|data_)/i.test(line) || !line.trim())) {
      if (line.trim() && line[0] !== "#") return;
      continue;
    }
    if (line[0] === ";") throw new Error("The atom table contains multi-line text.");
    pending = pending.concat(tokens(line));
    while (pending.length >= width) {
      yield make(pending.slice(0, width));
      pending = pending.slice(width);
    }
  }
  if (pending.length) throw new Error("The file is cut short: its last atom row is incomplete.");
}

function* pdbRows(lines) {
  for (const [i, l] of lines.entries()) {
    if (l.startsWith("ENDMDL")) return;
    if (!l.startsWith("ATOM  ") && !l.startsWith("HETATM")) continue;
    if (l.length < 54) throw new Error(`Line ${i + 1} is cut short.`);
    if (!finite(l.slice(30, 38), l.slice(38, 46), l.slice(46, 54))) {
      throw new Error(`Line ${i + 1} has no usable coordinates.`);
    }
    const chain = l[21].trim();
    yield {
      model: "", unit: chain, chain, number: l.slice(22, 26).trim(), icode: l[26].trim(),
      alt: l[16].trim(), comp: l.slice(17, 20).trim(), name: l.slice(12, 16).trim(),
      polymer: l.startsWith("ATOM"),
    };
  }
}

// In mmCIF, if no atom is unlabelled or "A", ProDy keeps the label of the first atom instead.
function keptLabels(counts, cif) {
  const usual = counts.has("") || counts.has("A");
  return new Set(usual || !cif ? ["", "A"] : [counts.keys().next().value]);
}

const total = (counts, keeps) =>
  [...counts].reduce((n, [alt, count]) => n + (!keeps || keeps.has(alt) ? count : 0), 0);

const namesIn = (residue, ...alts) => alts.flatMap((alt) => [...(residue.names.get(alt) ?? [])]);

// A returned residue is incomplete if no single position has all its atoms among the kept ones.
function isIncomplete(residue, have) {
  const alts = [...residue.names.keys()].filter(Boolean);
  return !(alts.length ? alts : [""]).some((alt) => namesIn(residue, "", alt).every((n) => have.has(n)));
}

// Without model=..., ProDy cuts the atoms it kept into models of equal size, measured before any
// were dropped. If the pieces come out uneven, it raises an error.
function failsWithoutModel(models, cif) {
  if (!cif || models.size < 2) return false;
  const counts = new Map();
  for (const model of models.values()) {
    for (const [alt, n] of model) counts.set(alt, (counts.get(alt) ?? 0) + n);
  }
  const kept = total(counts, keptLabels(counts, cif));
  const size = Math.floor(total(counts) / models.size);
  const piece = (i) => Math.max(0, Math.min(kept - i * size, size));
  return [...models.keys()].some((_, i) => piece(i) !== piece(0));
}

export function check(text) {
  const lines = text.split(/\r?\n/);
  const cif = lines.some((l) => /^_atom_site\./i.test(l));
  const rows = cif ? cifRows(lines) : pdbRows(lines);
  const residues = new Map();
  const models = new Map();
  let model;
  let last; // the last atom of the first model
  for (const row of rows) {
    model ??= row.model;
    if (!models.has(row.model)) models.set(row.model, new Map());
    const counts = models.get(row.model);
    counts.set(row.alt, (counts.get(row.alt) ?? 0) + 1);
    if (row.model !== model) continue;
    const key = JSON.stringify([row.unit, row.chain, row.number, row.icode]);
    let residue = residues.get(key);
    if (!residue) {
      const kind = row.polymer ? "polymer" : WATER.has(row.comp) ? "water" : "ligand";
      const number = row.number + row.icode;
      const label = `${row.chain}/${row.comp}${number}`;
      residue = { label, chain: row.chain, comp: row.comp, number, kind, names: new Map() };
      residues.set(key, residue);
    }
    if (!residue.names.has(row.alt)) residue.names.set(row.alt, new Set());
    residue.names.get(row.alt).add(row.name);
    last = { residue, alt: row.alt, name: row.name };
  }
  if (!residues.size) throw new Error("No atoms found. Use a .cif, .mmcif, .pdb or .ent file.");
  const counts = models.get(model);
  const keeps = keptLabels(counts, cif);
  const list = [...residues.values()];
  // ProDy 2.6.1 skips the last atom of an mmCIF file that has no line after its atom table.
  const endsWithAtom = cif && /^(ATOM|HETATM)/.test(lines.at(-1) || lines.at(-2));
  const skipped = endsWithAtom && models.size === 1 && keeps.has(last.alt) ? last : undefined;
  const have = new Map(list.map((r) => [r, new Set(namesIn(r, ...keeps))]));
  if (skipped) have.get(skipped.residue).delete(skipped.name);
  return {
    atoms: total(counts),
    kept: total(counts, keeps) - (skipped ? 1 : 0),
    residues: list,
    lost: list.filter((r) => !have.get(r).size),
    incomplete: list.filter((r) => have.get(r).size && isIncomplete(r, have.get(r))),
    endsWithAtom,
    models: models.size,
    failsWithoutModel: failsWithoutModel(models, cif),
  };
}
