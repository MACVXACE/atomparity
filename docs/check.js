// Predicts what ProDy's default (altloc "A") leaves out of a structure file.
// tests/check.test.mjs compares these predictions with ProDy's real output.

const WATER = new Set(["HOH", "DOD", "WAT"]);
const TOKEN = /'(?:[^']|'(?=\S))*'(?=\s|$)|"(?:[^"]|"(?=\S))*"(?=\s|$)|\S+/g;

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
  if (start < 0) throw new Error("This file has no atom table.");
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
  const make = (row) => ({
    model: pick(row, "pdbx_pdb_model_num"),
    unit: pick(row, "label_asym_id", "auth_asym_id"),
    chain: pick(row, "auth_asym_id", "label_asym_id"),
    number: pick(row, "auth_seq_id", "label_seq_id"),
    icode: pick(row, "pdbx_pdb_ins_code"),
    alt: raw(row, "label_alt_id").replace(/^\.$/, ""), // ProDy reads "?" as a label
    comp: pick(row, "label_comp_id", "auth_comp_id"),
    polymer: pick(row, "label_seq_id") !== "",
  });
  if (single.length) {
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
    pending = pending.concat(tokens(line));
    while (pending.length >= width) {
      yield make(pending.slice(0, width));
      pending = pending.slice(width);
    }
  }
}

function* pdbRows(lines) {
  for (const l of lines) {
    if (l.startsWith("ENDMDL")) return;
    if (!l.startsWith("ATOM  ") && !l.startsWith("HETATM")) continue;
    const chain = l[21].trim();
    yield {
      model: "", unit: chain, chain, number: l.slice(22, 26).trim(), icode: l[26].trim(),
      alt: l[16].trim(), comp: l.slice(17, 20).trim(), polymer: l.startsWith("ATOM"),
    };
  }
}

export function check(text) {
  const lines = text.split(/\r?\n/);
  const cif = lines.some((l) => /^_atom_site\./i.test(l));
  const rows = cif ? cifRows(lines) : pdbRows(lines);
  const residues = new Map();
  const atomsWith = new Map();
  let atoms = 0;
  let model;
  for (const row of rows) {
    model ??= row.model;
    if (row.model !== model) continue;
    atoms++;
    const key = JSON.stringify([row.unit, row.chain, row.number, row.icode]);
    let residue = residues.get(key);
    if (!residue) {
      const kind = row.polymer ? "polymer" : WATER.has(row.comp) ? "water" : "ligand";
      const label = `${row.chain}/${row.comp}${row.number}${row.icode}`;
      residue = { label, comp: row.comp, kind, alts: new Set() };
      residues.set(key, residue);
    }
    residue.alts.add(row.alt);
    atomsWith.set(row.alt, (atomsWith.get(row.alt) ?? 0) + 1);
  }
  if (!atoms) throw new Error("No atoms found. Use a .cif, .mmcif, .pdb or .ent file.");
  // In mmCIF, if no atom is unlabelled or "A", ProDy keeps the label of the first atom instead.
  const usual = atomsWith.has("") || atomsWith.has("A");
  const keeps = new Set(usual || !cif ? ["", "A"] : [atomsWith.keys().next().value]);
  const kept = [...atomsWith].reduce((n, [alt, count]) => n + (keeps.has(alt) ? count : 0), 0);
  const list = [...residues.values()];
  const lost = list
    .filter((r) => ![...r.alts].some((alt) => keeps.has(alt)))
    .map((r) => ({ ...r, alts: [...r.alts].sort().join("") }));
  return { atoms, kept, residues: list, lost };
}
