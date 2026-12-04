// Ensemble analysis: chain extraction with UniProt numbering, region/core selection,
// iterative superposition, pairwise RMSD, clustering, and pocket (local) analysis.
import { PairAcc, transformAll, IDENTITY } from './geom.js';
import { upgma, leafOrder, mds2, fillMissing } from './cluster.js';

const WATER = new Set(['HOH', 'DOD', 'WAT', 'H2O']);
// Common crystallisation additives / buffer / ions: kept for display, not offered as "ligands".
export const ADDITIVES = new Set(('GOL EDO PEG PGE PG4 1PE P6G 2PE SO4 PO4 ACT ACY FMT CL NA K MG CA ZN MN NI CO CU CD IOD BR ' +
  'DMS MPD TRS EPE MES BME DTT IPA EOH MOH NO3 SCN CIT TAR MLI MLA BTB IMD NH4 AZI FLC SIN PEO BU3 ' +
  'HEZ 12P 15P P33 PE4 PE8 XPE CXS MRD UNX UNL UNK BOG LDA SGM CAC TLA EDT GAI').split(' '));
const BACKBONE = new Set(['N', 'CA', 'C', 'O']);
const SYMMETRIC = {
  PHE: [['CD1', 'CD2'], ['CE1', 'CE2']], TYR: [['CD1', 'CD2'], ['CE1', 'CE2']],
  ASP: [['OD1', 'OD2']], GLU: [['OE1', 'OE2']], ARG: [['NH1', 'NH2']],
};

// ---------------------------------------------------------------- chain extraction
// meta: {id, title, method, resolution, entities:[{entityId, asymIds, regions:[{acc, entityBeg, refBeg, length}]}], compNames}
// A: parsed atom_site; acc: UniProt accession of interest.
export function buildChains(meta, A, acc) {
  const target = new Map();
  for (const ent of meta.entities || []) {
    const regs = (ent.regions || []).filter((r) => r.acc === acc);
    if (!regs.length) continue;
    for (const a of ent.asymIds || []) target.set(a, { entity: ent.entityId, regs });
  }
  if (!target.size) return [];
  const chains = new Map();   // asym -> builder
  const ligRes = new Map();   // key -> {comp, asym, authSeq, authAsym, atoms:[]}
  for (let i = 0; i < A.n; i++) {
    const el = A.elem[i].toUpperCase();
    if (el === 'H' || el === 'D') continue;
    const comp = A.comp[i];
    if (WATER.has(comp)) continue;
    const asym = A.asym[i];
    const seq = A.seq[i];
    if (seq !== '.' && seq !== '?') {
      const tg = target.get(asym);
      if (!tg) continue;
      let ch = chains.get(asym);
      if (!ch) { ch = { asym, auth: A.authAsym[i], entity: tg.entity, regs: tg.regs, res: new Map(), order: [] }; chains.set(asym, ch); }
      let r = ch.res.get(seq);
      if (!r) {
        r = { seq: +seq, comp, auth: A.authSeq[i] + (A.ins[i] && A.ins[i] !== '?' && A.ins[i] !== '.' ? A.ins[i] : ''), alt: null, atoms: new Map() };
        ch.res.set(seq, r); ch.order.push(r);
      }
      if (r.comp !== comp) continue;                       // microheterogeneity: keep first residue type
      const alt = A.alt[i];
      if (alt !== '.' && alt !== '?') { if (r.alt === null) r.alt = alt; else if (alt !== r.alt) continue; }
      const name = A.atom[i];
      if (r.atoms.has(name)) continue;
      r.atoms.set(name, i);
    } else {
      const key = asym + '|' + A.authSeq[i] + '|' + comp;
      let L = ligRes.get(key);
      if (!L) { L = { comp, asym, authSeq: A.authSeq[i], authAsym: A.authAsym[i], alt: null, atoms: new Map() }; ligRes.set(key, L); }
      const alt = A.alt[i];
      if (alt !== '.' && alt !== '?') { if (L.alt === null) L.alt = alt; else if (alt !== L.alt) continue; }
      if (!L.atoms.has(A.atom[i])) L.atoms.set(A.atom[i], i);
    }
  }
  const out = [];
  const usedKeys = new Set();
  for (const ch of chains.values()) {
    let key = `${meta.id}_${ch.auth}`;
    if (usedKeys.has(key)) key = `${meta.id}_${ch.auth}_${ch.asym}`;
    usedKeys.add(key);
    ch.order.sort((a, b) => a.seq - b.seq);
    const nRes = ch.order.length;
    const resName = [], resAuth = [];
    const resUnp = new Int32Array(nRes), resStart = new Int32Array(nRes), resEnd = new Int32Array(nRes), resCA = new Int32Array(nRes);
    const names = [], elems = [], coords = [], atomRes = [], bfac = [];
    ch.order.forEach((r, k) => {
      resName.push(r.comp); resAuth.push(r.auth);
      let unp = -1;
      for (const g of ch.regs) if (r.seq >= g.entityBeg && r.seq < g.entityBeg + g.length) { unp = g.refBeg + (r.seq - g.entityBeg); break; }
      resUnp[k] = unp;
      resStart[k] = names.length; resCA[k] = -1;
      for (const [name, i] of r.atoms) {
        if (name === 'CA') resCA[k] = names.length;
        names.push(name); elems.push(A.elem[i]); atomRes.push(k); bfac.push(A.b[i]);
        coords.push(A.xyz[3 * i], A.xyz[3 * i + 1], A.xyz[3 * i + 2]);
      }
      resEnd[k] = names.length;
    });
    const nProt = names.length;
    if (!nProt) continue;
    // attach ligands with any atom within 4.5 A of this chain
    const grid = makeGrid(coords, nProt, 4.5);
    const ligands = [];
    for (const L of ligRes.values()) {
      let close = false;
      for (const i of L.atoms.values()) { if (gridNear(grid, A.xyz[3 * i], A.xyz[3 * i + 1], A.xyz[3 * i + 2], 4.5)) { close = true; break; } }
      if (!close) continue;
      const start = names.length;
      for (const [name, i] of L.atoms) {
        names.push(name); elems.push(A.elem[i]); atomRes.push(-1 - ligands.length); bfac.push(A.b[i]);
        coords.push(A.xyz[3 * i], A.xyz[3 * i + 1], A.xyz[3 * i + 2]);
      }
      ligands.push({ comp: L.comp, authSeq: L.authSeq, authAsym: L.authAsym, start, end: names.length,
        name: (meta.compNames && meta.compNames[L.comp]) || '', additive: ADDITIVES.has(L.comp) });
    }
    const unpToRes = new Map();
    for (let k = 0; k < nRes; k++) if (resUnp[k] >= 0 && !unpToRes.has(resUnp[k])) unpToRes.set(resUnp[k], k);
    out.push({
      key, pdb: meta.id, auth: ch.auth, asym: ch.asym, entity: ch.entity,
      resolution: meta.resolution ?? null, method: meta.method || '', title: meta.title || '', releaseDate: meta.releaseDate || '',
      resName, resAuth, resUnp, resStart, resEnd, resCA, unpToRes,
      names, elems, atomRes: Int32Array.from(atomRes), xyz: Float32Array.from(coords), bfac: Float32Array.from(bfac), nProt,
      ligands, T: IDENTITY, xyzT: null,
    });
  }
  return out;
}

function makeGrid(coords, n, cell) {
  const g = new Map();
  for (let i = 0; i < n; i++) {
    const k = cellKey(coords[3 * i], coords[3 * i + 1], coords[3 * i + 2], cell);
    let a = g.get(k); if (!a) { a = []; g.set(k, a); } a.push(i);
  }
  return { g, cell, coords };
}
function cellKey(x, y, z, cell) { return `${Math.floor(x / cell)},${Math.floor(y / cell)},${Math.floor(z / cell)}`; }
function gridNear(grid, x, y, z, cut) {
  const { g, cell, coords } = grid; const c2 = cut * cut;
  const cx = Math.floor(x / cell), cy = Math.floor(y / cell), cz = Math.floor(z / cell);
  for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) {
    const L = g.get(`${cx + a},${cy + b},${cz + c}`); if (!L) continue;
    for (const i of L) { const dx = coords[3 * i] - x, dy = coords[3 * i + 1] - y, dz = coords[3 * i + 2] - z; if (dx * dx + dy * dy + dz * dz <= c2) return true; }
  }
  return false;
}

// Number of chains with an observed CA at each UniProt position.
export function coverageProfile(chains) {
  let lo = Infinity, hi = -Infinity;
  for (const c of chains) for (let k = 0; k < c.resUnp.length; k++) if (c.resUnp[k] >= 0 && c.resCA[k] >= 0) { lo = Math.min(lo, c.resUnp[k]); hi = Math.max(hi, c.resUnp[k]); }
  if (lo > hi) return { lo: 0, hi: -1, counts: new Int32Array(0) };
  const counts = new Int32Array(hi - lo + 1);
  for (const c of chains) {
    const seen = new Set();
    for (let k = 0; k < c.resUnp.length; k++) { const u = c.resUnp[k]; if (u >= 0 && c.resCA[k] >= 0 && !seen.has(u)) { seen.add(u); counts[u - lo]++; } }
  }
  return { lo, hi, counts };
}

// Default region: contiguous window around the best-covered position where coverage >= 50% of the peak.
export function defaultRegion(prof) {
  const { lo, counts } = prof;
  if (!counts.length) return null;
  // smooth over 15 residues to find the peak of a domain, not a single residue
  let bestI = 0, bestV = -1;
  for (let i = 0; i < counts.length; i++) {
    let s = 0; for (let j = Math.max(0, i - 7); j <= Math.min(counts.length - 1, i + 7); j++) s += counts[j];
    if (s > bestV) { bestV = s; bestI = i; }
  }
  const thr = 0.5 * counts[bestI];
  let a = bestI, b = bestI;
  const gapTol = 8; // tolerate short dips (disordered loops)
  let miss = 0;
  for (let i = bestI - 1; i >= 0; i--) { if (counts[i] >= thr) { a = i; miss = 0; } else if (++miss > gapTol) break; }
  miss = 0;
  for (let i = bestI + 1; i < counts.length; i++) { if (counts[i] >= thr) { b = i; miss = 0; } else if (++miss > gapTol) break; }
  return { lo: lo + a, hi: lo + b };
}

// ---------------------------------------------------------------- global analysis
export function analyseGlobal(chains, opts = {}, progress = () => {}) {
  const lo = opts.lo, hi = opts.hi;
  const coreFrac = opts.coreFrac ?? 0.8, minChainCover = opts.minChainCover ?? 0.5;
  const fitCutoff = opts.fitCutoff ?? 2.0, fitCycles = opts.fitCycles ?? 5;
  const regionN = hi - lo + 1;
  // observed CA per chain in the region
  const obs = chains.map((c) => {
    const s = new Set();
    for (let k = 0; k < c.resUnp.length; k++) { const u = c.resUnp[k]; if (u >= lo && u <= hi && c.resCA[k] >= 0) s.add(u); }
    return s;
  });
  const cand = chains.map((c, i) => i).filter((i) => obs[i].size > 0);
  const covAmong = (idx) => { const cov = new Int32Array(regionN); for (const i of idx) for (const u of obs[i]) cov[u - lo]++; return cov; };
  let cov = covAmong(cand);
  let maxCov = 0; for (const v of cov) maxCov = Math.max(maxCov, v);
  let core0 = []; for (let r = 0; r < regionN; r++) if (cov[r] >= coreFrac * cand.length) core0.push(lo + r);
  if (core0.length < 10) { core0 = []; for (let r = 0; r < regionN; r++) if (cov[r] >= 0.5 * maxCov) core0.push(lo + r); }
  const included = cand.filter((i) => { let n = 0; for (const u of core0) if (obs[i].has(u)) n++; return n >= minChainCover * core0.length && n >= 3; });
  cov = covAmong(included);
  let core = []; for (let r = 0; r < regionN; r++) if (cov[r] >= coreFrac * included.length) core.push(lo + r);
  if (core.length < 10) core = core0;
  const M = core.length;
  const n = included.length;
  if (n === 0) return { error: 'No chain covers this region.' };
  // core CA coordinates per included chain (original frame), NaN when missing
  const C = included.map((ci) => {
    const c = chains[ci]; const a = new Float64Array(3 * M).fill(NaN);
    core.forEach((u, k) => { const r = c.unpToRes.get(u); if (r !== undefined && c.resCA[r] >= 0) { const j = c.resCA[r]; a[3 * k] = c.xyz[3 * j]; a[3 * k + 1] = c.xyz[3 * j + 1]; a[3 * k + 2] = c.xyz[3 * j + 2]; } });
    return a;
  });
  const cnt = C.map((a) => { let s = 0; for (let k = 0; k < M; k++) if (a[3 * k] === a[3 * k]) s++; return s; });
  // reference
  let ref = -1;
  if (opts.refKey) ref = included.findIndex((ci) => chains[ci].key === opts.refKey);
  if (ref < 0) {
    ref = 0;
    for (let i = 1; i < n; i++) {
      const ri = chains[included[i]].resolution ?? 99, rb = chains[included[ref]].resolution ?? 99;
      if (cnt[i] > cnt[ref] || (cnt[i] === cnt[ref] && ri < rb)) ref = i;
    }
  }
  // iterative superposition on the reference (PyMOL-style outlier rejection)
  const acc = new PairAcc();
  const Rc = C[ref];
  const fitInfo = [];
  for (let i = 0; i < n; i++) {
    const X = C[i];
    let use = []; for (let k = 0; k < M; k++) if (X[3 * k] === X[3 * k] && Rc[3 * k] === Rc[3 * k]) use.push(k);
    const nAll = use.length;
    let T = IDENTITY, rmsAll = NaN;
    for (let cyc = 0; cyc <= fitCycles && use.length >= 3; cyc++) {
      acc.reset();
      for (const k of use) acc.add(X[3 * k], X[3 * k + 1], X[3 * k + 2], Rc[3 * k], Rc[3 * k + 1], Rc[3 * k + 2]);
      const f = acc.fit(); if (!f) break; T = f;
      if (cyc === 0) rmsAll = f.rmsd;
      if (cyc === fitCycles) break;
      const keep = [];
      for (let k = 0; k < M; k++) {
        if (!(X[3 * k] === X[3 * k] && Rc[3 * k] === Rc[3 * k])) continue;
        const R = T.R, t = T.t, x = X[3 * k], y = X[3 * k + 1], z = X[3 * k + 2];
        const dx = R[0] * x + R[1] * y + R[2] * z + t[0] - Rc[3 * k], dy = R[3] * x + R[4] * y + R[5] * z + t[1] - Rc[3 * k + 1], dz = R[6] * x + R[7] * y + R[8] * z + t[2] - Rc[3 * k + 2];
        if (Math.sqrt(dx * dx + dy * dy + dz * dz) < fitCutoff) keep.push(k);
      }
      if (keep.length < Math.max(10, 0.3 * nAll) || keep.length === use.length) break;
      use = keep;
    }
    const c = chains[included[i]];
    c.T = T; c.xyzT = transformAll(T, c.xyz);
    fitInfo.push({ nAligned: nAll, nCore: use.length, rmsdAll: rmsAll, rmsdCore: T.rmsd ?? 0 });
  }
  // pairwise RMSD on common core CA (optimal fit per pair)
  const D = new Float32Array(n * n);
  const minCommon = Math.max(10, Math.floor(0.3 * M));
  let done = 0; const total = n * (n - 1) / 2;
  for (let i = 0; i < n; i++) {
    const X = C[i];
    for (let j = i + 1; j < n; j++) {
      const Y = C[j];
      acc.reset();
      for (let k = 0; k < M; k++) { const a = 3 * k; if (X[a] === X[a] && Y[a] === Y[a]) acc.add(X[a], X[a + 1], X[a + 2], Y[a], Y[a + 1], Y[a + 2]); }
      const v = acc.n >= minCommon ? acc.rmsd() : NaN;
      D[i * n + j] = v; D[j * n + i] = v;
    }
    done += n - i - 1;
    if (i % 20 === 0) progress(done / Math.max(1, total));
  }
  const Draw = Float32Array.from(D);
  const nMissing = fillMissing(D, n);
  const merges = upgma(D, n);
  return {
    region: { lo, hi }, core, included, ref, fitInfo, coreCount: cnt,
    D, Draw, nMissing, merges, order: leafOrder(merges, n), mds: mds2(D, n),
  };
}

// ---------------------------------------------------------------- pocket analysis
// sel: {kind:'ligand', chain, lig} | {kind:'residue', chain, unp} | {kind:'ligcode', comp, union, chain?} (indices into chains)
// members: chain indices to analyse (already superposed).
export function pocketResidues(chains, members, sel, cutoff) {
  const c2 = cutoff * cutoff;
  const P = new Set();
  const addAround = (c, selIdx) => {
    // selIdx: atom indices in chain c (transformed coordinates)
    const X = c.xyzT || c.xyz;
    for (let k = 0; k < c.resUnp.length; k++) {
      const u = c.resUnp[k]; if (u < 0 || P.has(u)) continue;
      let hit = false;
      for (let a = c.resStart[k]; a < c.resEnd[k] && !hit; a++) {
        for (const s of selIdx) { const dx = X[3 * a] - X[3 * s], dy = X[3 * a + 1] - X[3 * s + 1], dz = X[3 * a + 2] - X[3 * s + 2]; if (dx * dx + dy * dy + dz * dz <= c2) { hit = true; break; } }
      }
      if (hit) P.add(u);
    }
  };
  const range = (a, b) => { const r = []; for (let i = a; i < b; i++) r.push(i); return r; };
  const defining = [];
  if (sel.kind === 'ligand') {
    const c = chains[sel.chain]; const L = c.ligands[sel.lig];
    addAround(c, range(L.start, L.end)); defining.push({ key: c.key, what: `${L.comp} ${L.authAsym}${L.authSeq}` });
  } else if (sel.kind === 'residue') {
    const c = chains[sel.chain]; const k = c.unpToRes.get(sel.unp);
    if (k === undefined) throw new Error(`Residue ${sel.unp} is not observed in ${c.key}.`);
    P.add(sel.unp); addAround(c, range(c.resStart[k], c.resEnd[k])); defining.push({ key: c.key, what: `${c.resName[k]} ${sel.unp}` });
  } else if (sel.kind === 'ligcode') {
    const list = sel.union ? members : [sel.chain];
    for (const ci of list) {
      const c = chains[ci];
      c.ligands.forEach((L) => { if (L.comp === sel.comp) { addAround(c, range(L.start, L.end)); defining.push({ key: c.key, what: `${L.comp} ${L.authAsym}${L.authSeq}` }); } });
    }
  }
  return { residues: [...P].sort((a, b) => a - b), defining };
}

export function analysePocket(chains, members, sel, opts = {}, progress = () => {}) {
  const cutoff = opts.cutoff ?? 6, fitMode = opts.fitMode ?? 'pocket', minComplete = opts.minComplete ?? 0.6;
  const auto = pocketResidues(chains, members, sel, cutoff);
  // the user may edit the residue set; the automatic set is returned for reference
  const P = opts.residues && opts.residues.length ? [...new Set(opts.residues)].sort((x, y) => x - y) : auto.residues;
  const defining = auto.defining;
  if (!P.length) throw new Error('No residues found within the cutoff.');
  // per chain pocket data
  const info = members.map((ci) => {
    const c = chains[ci];
    const res = new Map();
    let present = 0;
    for (const u of P) {
      const k = c.unpToRes.get(u); if (k === undefined) continue;
      const atoms = new Map();
      for (let a = c.resStart[k]; a < c.resEnd[k]; a++) atoms.set(c.names[a], a);
      if (atoms.has('CA')) present++;
      res.set(u, { name: c.resName[k], auth: c.resAuth[k], atoms });
    }
    // ligands in the pocket: any atom within 4 A of a pocket residue atom
    const X = c.xyzT;
    const pocketAtoms = []; for (const r of res.values()) for (const a of r.atoms.values()) pocketAtoms.push(a);
    const grid = makeGridIdx(X, pocketAtoms, 4.0);
    const ligs = [];
    c.ligands.forEach((L, li) => {
      for (let a = L.start; a < L.end; a++) if (gridNear(grid, X[3 * a], X[3 * a + 1], X[3 * a + 2], 4.0)) { ligs.push(li); break; }
    });
    return { ci, res, completeness: present / P.length, ligands: ligs };
  });
  const eligible = info.filter((x) => x.completeness >= minComplete);
  const n = eligible.length;
  const D = new Float32Array(n * n);
  const acc = new PairAcc();
  const total = n * (n - 1) / 2; let done = 0;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const v = pocketPair(chains[eligible[i].ci], eligible[i].res, chains[eligible[j].ci], eligible[j].res, P, fitMode, acc).rmsd;
      D[i * n + j] = v; D[j * n + i] = v;
    }
    done += n - i - 1;
    if (i % 20 === 0) progress(done / Math.max(1, total));
  }
  const Draw = Float32Array.from(D);
  const nMissing = fillMissing(D, n);
  const merges = upgma(D, n);
  // per-residue deviation of every structure from the ensemble medoid (structure with the
  // smallest summed pocket RMSD to all others), after the same fit as the pair RMSD
  let medoid = 0, best = Infinity;
  for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += D[i * n + j]; if (s < best) { best = s; medoid = i; } }
  const resDev = new Float32Array(n * P.length).fill(NaN);
  if (n) {
    const m = eligible[medoid];
    for (let i = 0; i < n; i++) {
      if (i === medoid) { P.forEach((u, k) => { if (m.res.has(u)) resDev[i * P.length + k] = 0; }); continue; }
      const r = pocketPair(chains[eligible[i].ci], eligible[i].res, chains[m.ci], m.res, P, fitMode, acc, true);
      if (r.perRes) for (let k = 0; k < P.length; k++) resDev[i * P.length + k] = r.perRes[k];
    }
  }
  return {
    residues: P, autoResidues: auto.residues, defining,
    chains: info.map((x) => ({ ci: x.ci, completeness: x.completeness, ligands: x.ligands, auth: Object.fromEntries([...x.res].map(([u, r]) => [u, r.auth])) })),
    eligible: eligible.map((x) => x.ci), D, Draw, nMissing, merges, order: leafOrder(merges, n), mds: mds2(D, n),
    medoid, resDev,
  };
}

function makeGridIdx(X, idx, cell) {
  const g = new Map();
  for (const i of idx) { const k = cellKey(X[3 * i], X[3 * i + 1], X[3 * i + 2], cell); let a = g.get(k); if (!a) { a = []; g.set(k, a); } a.push(i); }
  return { g, cell, coords: X };
}

// RMSD over common pocket heavy atoms. fitMode 'pocket': refit on common pocket backbone;
// 'global': use the global superposition as is. Symmetric side-chain atoms are matched optimally.
// With perResidue, also returns the RMSD of each residue of P (NaN where not comparable).
function pocketPair(ca, ra, cb, rb, P, fitMode, acc, perResidue = false) {
  const XA = ca.xyzT, XB = cb.xyzT;
  const pairs = []; // [ia, ib, name, residue index in P]
  const symGroups = []; // [a1, a2, b1, b2, residue index]
  let nRes = 0;
  P.forEach((u, k) => {
    const A = ra.get(u), B = rb.get(u);
    if (!A || !B) return;
    nRes++;
    const same = A.name === B.name;
    for (const [name, ia] of A.atoms) {
      if (!same && !(BACKBONE.has(name) || name === 'CB')) continue;
      const ib = B.atoms.get(name); if (ib === undefined) continue;
      pairs.push([ia, ib, name, k]);
    }
    if (same && SYMMETRIC[A.name]) {
      for (const [p, q] of SYMMETRIC[A.name]) {
        const a1 = A.atoms.get(p), a2 = A.atoms.get(q), b1 = B.atoms.get(p), b2 = B.atoms.get(q);
        if (a1 !== undefined && a2 !== undefined && b1 !== undefined && b2 !== undefined) symGroups.push([a1, a2, b1, b2, k]);
      }
    }
  });
  if (nRes < 3 || pairs.length < 6) return { rmsd: NaN, perRes: null };
  let T = IDENTITY;
  if (fitMode === 'pocket') {
    acc.reset();
    for (const [ia, ib, name] of pairs) if (BACKBONE.has(name)) acc.add(XA[3 * ia], XA[3 * ia + 1], XA[3 * ia + 2], XB[3 * ib], XB[3 * ib + 1], XB[3 * ib + 2]);
    const f = acc.fit(); if (!f) return { rmsd: NaN, perRes: null }; T = f;
  }
  const R = T.R, t = T.t;
  const dist2 = (ia, ib) => {
    const x = XA[3 * ia], y = XA[3 * ia + 1], z = XA[3 * ia + 2];
    const dx = R[0] * x + R[1] * y + R[2] * z + t[0] - XB[3 * ib], dy = R[3] * x + R[4] * y + R[5] * z + t[1] - XB[3 * ib + 1], dz = R[6] * x + R[7] * y + R[8] * z + t[2] - XB[3 * ib + 2];
    return dx * dx + dy * dy + dz * dz;
  };
  const ssR = perResidue ? new Float64Array(P.length) : null, nR = perResidue ? new Int32Array(P.length) : null;
  let ss = 0;
  for (const [ia, ib, , k] of pairs) { const d = dist2(ia, ib); ss += d; if (ssR) { ssR[k] += d; nR[k]++; } }
  for (const [a1, a2, b1, b2, k] of symGroups) {
    const straight = dist2(a1, b1) + dist2(a2, b2), swapped = dist2(a1, b2) + dist2(a2, b1);
    if (swapped < straight) { ss += swapped - straight; if (ssR) ssR[k] += swapped - straight; }
  }
  let perRes = null;
  if (ssR) { perRes = new Float32Array(P.length); for (let k = 0; k < P.length; k++) perRes[k] = nR[k] ? Math.sqrt(Math.max(0, ssR[k]) / nR[k]) : NaN; }
  return { rmsd: Math.sqrt(ss / pairs.length), perRes };
}

// One-letter sequence of a chain in UniProt numbering between its first and last mapped residue
// (unobserved positions inside that range are returned as gaps).
const AA1 = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', MSE: 'M', SEC: 'U', PYL: 'O' };
export function chainSequence(c) {
  let lo = Infinity, hi = -Infinity;
  for (let k = 0; k < c.resUnp.length; k++) if (c.resUnp[k] >= 0) { lo = Math.min(lo, c.resUnp[k]); hi = Math.max(hi, c.resUnp[k]); }
  const out = [];
  if (lo > hi) return out;
  for (let u = lo; u <= hi; u++) {
    const k = c.unpToRes.get(u);
    if (k === undefined) out.push({ u, aa: '-', name: '', obs: false });
    else out.push({ u, aa: AA1[c.resName[k]] || 'X', name: c.resName[k], auth: c.resAuth[k], obs: c.resCA[k] >= 0 });
  }
  return out;
}

// ---------------------------------------------------------------- export helpers
function fmtAtomName(name, elem) {
  if (name.length >= 4) return name.slice(0, 4);
  return (elem.length === 1 ? ' ' + name : name).padEnd(4, ' ');
}

// PDB text for one chain object (transformed coordinates). Chain 'A' = residues mapped to UniProt
// (resSeq = UniProt number), 'X' = unmapped residues (author numbering), 'L' = ligands (resSeq = ligand index + 1).
export function chainToPDB(c) {
  const X = c.xyzT || c.xyz;
  const lines = [`REMARK   1 ${c.key} superposed by PocketScape; chain A = UniProt numbering`];
  let serial = 1;
  const line = (rec, i, resn, chainId, resSeq) => {
    const x = X[3 * i].toFixed(3).padStart(8), y = X[3 * i + 1].toFixed(3).padStart(8), z = X[3 * i + 2].toFixed(3).padStart(8);
    const el = (c.elems[i] || '').toUpperCase().slice(0, 2);
    const s = rec.padEnd(6) + String(serial % 100000).padStart(5) + ' ' + fmtAtomName(c.names[i], el) + ' ' +
      resn.slice(0, 3).padStart(3) + ' ' + chainId + String(resSeq).slice(-4).padStart(4) + '    ' + x + y + z +
      '  1.00' + (c.bfac[i] || 0).toFixed(2).padStart(6) + '          ' + el.padStart(2);
    serial++;
    return s;
  };
  for (let k = 0; k < c.resName.length; k++) {
    const mapped = c.resUnp[k] >= 0;
    const num = mapped ? c.resUnp[k] : parseInt(c.resAuth[k], 10) || 0;
    for (let a = c.resStart[k]; a < c.resEnd[k]; a++) lines.push(line('ATOM', a, c.resName[k], mapped ? 'A' : 'X', num));
  }
  lines.push('TER');
  c.ligands.forEach((L, li) => { for (let a = L.start; a < L.end; a++) lines.push(line('HETATM', a, L.comp, 'L', li + 1)); });
  lines.push('END');
  return lines.join('\n');
}
