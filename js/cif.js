// Minimal, fast reader for the mmCIF _atom_site loop (first model only).
// Returns column arrays; coordinates as Float32Array.

function tokenize(line, out) {
  out.length = 0;
  const n = line.length;
  let i = 0;
  while (i < n) {
    const c = line.charCodeAt(i);
    if (c === 32 || c === 9) { i++; continue; }
    if (c === 39 || c === 34) {
      // quoted value: ends at the same quote followed by whitespace or end of line
      let j = i + 1;
      while (j < n) {
        if (line.charCodeAt(j) === c) {
          const d = j + 1 < n ? line.charCodeAt(j + 1) : 32;
          if (d === 32 || d === 9) break;
        }
        j++;
      }
      out.push(line.slice(i + 1, j));
      i = j + 1;
    } else {
      let j = i;
      while (j < n) { const d = line.charCodeAt(j); if (d === 32 || d === 9) break; j++; }
      out.push(line.slice(i, j));
      i = j;
    }
  }
  return out;
}

export function parseAtomSite(text) {
  const KEY = '_atom_site.';
  let p = text.indexOf('\n' + KEY);
  if (p < 0) throw new Error('mmCIF file has no _atom_site loop');
  p += 1;
  const fields = [];
  while (text.startsWith(KEY, p)) {
    let e = text.indexOf('\n', p); if (e < 0) e = text.length;
    fields.push(text.slice(p + KEY.length, e).trim().split(/\s+/)[0]);
    p = e + 1;
  }
  const col = {}; fields.forEach((f, i) => { col[f] = i; });
  const need = (k) => { if (col[k] === undefined) throw new Error('mmCIF lacks _atom_site.' + k); return col[k]; };
  const opt = (k) => (col[k] === undefined ? -1 : col[k]);
  const cGroup = need('group_PDB'), cAtom = need('label_atom_id'), cComp = need('label_comp_id'),
    cAsym = need('label_asym_id'), cSeq = need('label_seq_id'), cX = need('Cartn_x'), cY = need('Cartn_y'), cZ = need('Cartn_z');
  const cElem = opt('type_symbol'), cAlt = opt('label_alt_id'), cEnt = opt('label_entity_id'), cIns = opt('pdbx_PDB_ins_code'),
    cAuthSeq = opt('auth_seq_id'), cAuthAsym = opt('auth_asym_id'), cModel = opt('pdbx_PDB_model_num'), cB = opt('B_iso_or_equiv');

  const group = [], elem = [], atom = [], alt = [], comp = [], asym = [], entity = [], seq = [], ins = [], authSeq = [], authAsym = [];
  const xs = [], ys = [], zs = [], bs = [];
  const nf = fields.length;
  const toks = [];
  let row = [];
  let firstModel = null;
  const L = text.length;
  while (p < L) {
    let e = text.indexOf('\n', p); if (e < 0) e = L;
    let line = text.slice(p, e); p = e + 1;
    if (line.length && line.charCodeAt(line.length - 1) === 13) line = line.slice(0, -1);
    if (!line.length) continue;
    const c0 = line.charCodeAt(0);
    if (c0 === 35 || c0 === 95 || line.startsWith('loop_') || line.startsWith('data_')) break;
    tokenize(line, toks);
    for (let k = 0; k < toks.length; k++) row.push(toks[k]);
    if (row.length < nf) continue;
    const r = row; row = [];
    if (cModel >= 0) {
      if (firstModel === null) firstModel = r[cModel];
      else if (r[cModel] !== firstModel) continue;
    }
    group.push(r[cGroup]);
    atom.push(r[cAtom]);
    comp.push(r[cComp]);
    asym.push(r[cAsym]);
    seq.push(r[cSeq]);
    elem.push(cElem >= 0 ? r[cElem] : r[cAtom].replace(/[^A-Za-z]/g, '').slice(0, 1));
    alt.push(cAlt >= 0 ? r[cAlt] : '.');
    entity.push(cEnt >= 0 ? r[cEnt] : '?');
    ins.push(cIns >= 0 ? r[cIns] : '?');
    authSeq.push(cAuthSeq >= 0 ? r[cAuthSeq] : r[cSeq]);
    authAsym.push(cAuthAsym >= 0 ? r[cAuthAsym] : r[cAsym]);
    xs.push(+r[cX]); ys.push(+r[cY]); zs.push(+r[cZ]);
    bs.push(cB >= 0 ? +r[cB] : 0);
  }
  const n = xs.length;
  const xyz = new Float32Array(3 * n);
  for (let i = 0; i < n; i++) { xyz[3 * i] = xs[i]; xyz[3 * i + 1] = ys[i]; xyz[3 * i + 2] = zs[i]; }
  return { n, group, elem, atom, alt, comp, asym, entity, seq, ins, authSeq, authAsym, xyz, b: Float32Array.from(bs) };
}
