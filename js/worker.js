// Web Worker: downloads, parsing, superposition, RMSD matrices and clustering run here,
// so the page and the 3D view stay responsive.
import * as rcsb from './rcsb.js';
import { parseAtomSite } from './cif.js';
import { buildChains, coverageProfile, defaultRegion, analyseGlobal, analysePocket, chainToPDB, chainSequence } from './analysis.js';

const S = { acc: null, metas: new Map(), chains: [], keyIndex: new Map(), global: null, members: [] };

const progress = (stage, frac, text) => postMessage({ type: 'progress', stage, frac, text });

function chainSummary(c) {
  let lo = Infinity, hi = -Infinity, nObs = 0;
  for (let k = 0; k < c.resUnp.length; k++) if (c.resUnp[k] >= 0 && c.resCA[k] >= 0) { nObs++; lo = Math.min(lo, c.resUnp[k]); hi = Math.max(hi, c.resUnp[k]); }
  return {
    key: c.key, pdb: c.pdb, auth: c.auth, resolution: c.resolution, method: c.method, title: c.title, releaseDate: c.releaseDate,
    nObs, lo, hi, ligands: c.ligands.map((L) => ({ comp: L.comp, name: L.name, additive: L.additive, authSeq: L.authSeq, authAsym: L.authAsym })),
  };
}

const handlers = {
  async resolve({ query }) {
    const q = query.trim();
    if (rcsb.RE_PDB.test(q)) {
      const { meta, uniprots } = await rcsb.pdbToUniprot(q);
      return { kind: 'pdb', id: meta.id, title: meta.title, uniprots };
    }
    const up = q.toUpperCase().replace(/-\d+$/, '');
    if (rcsb.RE_UNIPROT.test(up)) return { kind: 'uniprot', acc: up };
    const items = await rcsb.uniprotSearch(q);
    return { kind: 'choices', items };
  },

  async search({ acc }) {
    S.acc = acc;
    progress('search', 0, 'Searching the PDB…');
    const [info, ids] = await Promise.all([rcsb.uniprotInfo(acc), rcsb.searchEntries(acc)]);
    progress('search', 0.1, `Found ${ids.length} entries; reading metadata…`);
    const metas = await rcsb.fetchMeta(ids, (f) => progress('search', 0.1 + 0.9 * f, 'Reading entry metadata…'));
    S.metas = metas;
    const entries = [...metas.values()].map((m) => {
      const ents = m.entities.filter((e) => e.regions.some((r) => r.acc === acc) || e.uniprotIds.includes(acc));
      const lig = Object.keys(m.compNames);
      return { id: m.id, title: m.title, method: m.method, resolution: m.resolution, atomCount: m.atomCount, releaseDate: m.releaseDate,
        nChains: ents.reduce((s, e) => s + e.asymIds.length, 0), ligands: lig };
    });
    progress('search', 1, '');
    return { info, entries };
  },

  async load({ ids, firstChainOnly }) {
    S.chains = []; S.keyIndex = new Map(); S.global = null;
    const failures = [];
    let done = 0;
    const queue = ids.slice();
    const worker = async () => {
      while (queue.length) {
        const id = queue.shift();
        try {
          const meta = S.metas.get(id);
          const { text } = await rcsb.fetchStructure(id);
          const A = parseAtomSite(text);
          let cs = buildChains(meta, A, S.acc);
          if (firstChainOnly) cs = cs.slice(0, 1);
          for (const c of cs) { S.keyIndex.set(c.key, S.chains.length); S.chains.push(c); }
          if (!cs.length) failures.push({ id, reason: 'no chain of this protein with coordinates' });
        } catch (e) { failures.push({ id, reason: e.message }); }
        done++;
        progress('load', done / ids.length, `Downloaded and parsed ${done} / ${ids.length} entries`);
      }
    };
    await Promise.all(Array.from({ length: 6 }, worker));
    // stable order: by PDB ID then chain
    const order = S.chains.map((c, i) => i).sort((a, b) => (S.chains[a].key < S.chains[b].key ? -1 : 1));
    S.chains = order.map((i) => S.chains[i]);
    S.keyIndex = new Map(S.chains.map((c, i) => [c.key, i]));
    const profile = coverageProfile(S.chains);
    return { chains: S.chains.map(chainSummary), profile, region: defaultRegion(profile), failures };
  },

  async global({ lo, hi, refKey, coreFrac, minChainCover }) {
    progress('global', 0, 'Superposing and computing pairwise RMSD…');
    const G = analyseGlobal(S.chains, { lo, hi, refKey, coreFrac, minChainCover }, (f) => progress('global', f, 'Pairwise RMSD…'));
    if (G.error) throw new Error(G.error);
    S.global = G; S.members = G.included;
    progress('global', 1, '');
    return {
      keys: G.included.map((i) => S.chains[i].key), refKey: S.chains[G.included[G.ref]].key, core: G.core, region: G.region,
      fitInfo: G.fitInfo, coreCount: G.coreCount, D: G.D, Draw: G.Draw, nMissing: G.nMissing, merges: G.merges, order: G.order, mds: G.mds,
      transforms: Object.fromEntries(G.included.map((i) => [S.chains[i].key, S.chains[i].T])),
    };
  },

  // Turn a typed selection into a concrete one.
  async parseSelection({ text, contextKey }) {
    const t = text.trim();
    const members = S.members.map((i) => S.chains[i]);
    let m = t.match(/^([0-9][A-Za-z0-9]{3}_[A-Za-z0-9]+)\s*[:/ ]\s*(.+)$/);
    let key = contextKey, rest = t;
    if (m) { const u = m[1].indexOf('_'); key = m[1].slice(0, u).toUpperCase() + m[1].slice(u); rest = m[2].trim(); }
    const chainOf = (k) => (k && S.keyIndex.has(k) ? S.keyIndex.get(k) : -1);
    // residue: optional one/three-letter code + UniProt number
    let r = rest.match(/^(?:[A-Za-z]{1,3})?\s*(-?\d+)$/);
    if (r) {
      const unp = +r[1];
      let ci = chainOf(key);
      if (ci < 0 || !S.chains[ci].unpToRes.has(unp)) {
        const c = members.find((c) => c.unpToRes.has(unp));
        if (!c) throw new Error(`UniProt residue ${unp} is not observed in any loaded chain.`);
        ci = S.keyIndex.get(c.key);
      }
      return { kind: 'residue', key: S.chains[ci].key, unp };
    }
    const code = rest.toUpperCase();
    if (/^[A-Z0-9]{1,5}$/.test(code)) {
      const ci = chainOf(key);
      if (ci >= 0) { const li = S.chains[ci].ligands.findIndex((L) => L.comp === code); if (li >= 0) return { kind: 'ligcode', comp: code, key: S.chains[ci].key }; }
      const withLig = members.filter((c) => c.ligands.some((L) => L.comp === code));
      if (!withLig.length) throw new Error(`No loaded chain has a ligand ${code}.`);
      withLig.sort((a, b) => (a.resolution ?? 99) - (b.resolution ?? 99));
      return { kind: 'ligcode', comp: code, key: withLig[0].key, nWith: withLig.length };
    }
    throw new Error('Type a UniProt residue number (e.g. 315 or T315), a ligand code (e.g. STI) or KEY:selection (e.g. 2HYY_A:STI).');
  },

  async pocket({ sel, cutoff, fitMode, minComplete, union, residues }) {
    if (!S.global) throw new Error('Run the global analysis first.');
    const ci = S.keyIndex.get(sel.key);
    let s;
    if (sel.kind === 'ligand') s = { kind: 'ligand', chain: ci, lig: sel.lig };
    else if (sel.kind === 'residue') s = { kind: 'residue', chain: ci, unp: sel.unp };
    else if (sel.kind === 'ligcode') {
      if (union) s = { kind: 'ligcode', comp: sel.comp, union: true };
      else { const li = S.chains[ci].ligands.findIndex((L) => L.comp === sel.comp); s = { kind: 'ligand', chain: ci, lig: li }; }
    }
    progress('pocket', 0, 'Pocket RMSD…');
    const P = analysePocket(S.chains, S.members, s, { cutoff, fitMode, minComplete, residues }, (f) => progress('pocket', f, 'Pocket RMSD…'));
    progress('pocket', 1, '');
    // residue names for every position shown in the UI (current and automatic set)
    const names = {};
    const defIdx = S.keyIndex.get(sel.key);
    for (const u of new Set([...P.residues, ...P.autoResidues])) {
      for (const c of [S.chains[defIdx], ...S.members.map((i) => S.chains[i])]) {
        const k = c && c.unpToRes.get(u);
        if (k !== undefined) { names[u] = c.resName[k]; break; }
      }
    }
    return {
      residues: P.residues, autoResidues: P.autoResidues, names, defining: P.defining, D: P.D, Draw: P.Draw, nMissing: P.nMissing, merges: P.merges, order: P.order, mds: P.mds,
      medoid: P.medoid, resDev: P.resDev,
      keys: P.eligible.map((i) => S.chains[i].key),
      perChain: Object.fromEntries(P.chains.map((x) => [S.chains[x.ci].key, { completeness: x.completeness, ligands: x.ligands, auth: x.auth }])),
    };
  },

  async sequence({ key }) {
    const c = S.chains[S.keyIndex.get(key)];
    if (!c) throw new Error('unknown object ' + key);
    return chainSequence(c);
  },

  async model({ key }) {
    const c = S.chains[S.keyIndex.get(key)];
    if (!c) throw new Error('unknown object ' + key);
    return chainToPDB(c);
  },

  async chemComps({ comps }) { return rcsb.chemComps(comps); },

  async clearCache() { await rcsb.cacheClear(); return true; },
};

onmessage = async (ev) => {
  const { id, type, payload } = ev.data;
  try {
    const result = await handlers[type](payload || {});
    postMessage({ id, ok: true, result });
  } catch (e) {
    postMessage({ id, ok: false, error: e?.message || String(e) });
  }
};
