// Node test of the analysis engine on local fixtures (no network).
import fs from 'node:fs';
import path from 'node:path';
import { parseAtomSite } from '../js/cif.js';
import { buildChains, coverageProfile, defaultRegion, analyseGlobal, analysePocket, chainToPDB } from '../js/analysis.js';
import { cutTree, medoids } from '../js/cluster.js';
import { PairAcc } from '../js/geom.js';

const FIX = process.argv[2] || '/home/claude/fixtures';
const ACC = 'P00519';
let ok = true; const check = (c, msg) => { console.log((c ? 'PASS ' : 'FAIL ') + msg); if (!c) ok = false; };

// 1) superposition sanity: random rotation recovered
{
  const acc = new PairAcc(); const th = 0.7, R = [Math.cos(th), -Math.sin(th), 0, Math.sin(th), Math.cos(th), 0, 0, 0, 1];
  const pts = []; for (let i = 0; i < 50; i++) pts.push([Math.sin(i) * 10, Math.cos(i * 1.3) * 7, i * 0.3]);
  for (const p of pts) acc.add(p[0], p[1], p[2], R[0]*p[0]+R[1]*p[1]+R[2]*p[2]+5, R[3]*p[0]+R[4]*p[1]+R[5]*p[2]-2, R[6]*p[0]+R[7]*p[1]+R[8]*p[2]+1);
  const f = acc.fit();
  check(f.rmsd < 1e-6 && Math.abs(f.R[0] - R[0]) < 1e-6 && Math.abs(f.t[0] - 5) < 1e-5, `Kabsch/Horn recovers rotation (rmsd ${f.rmsd.toExponential(1)})`);
}

const ents = JSON.parse(fs.readFileSync(path.join(FIX, 'entities.json')));
const chains = [];
let t0 = Date.now();
for (const [id, e] of Object.entries(ents)) {
  const meta = { id, entities: e.records.map((r) => ({ entityId: r.entity_id, asymIds: r.asym_ids,
    regions: (r.uniprot_aligned_regions || []).flatMap((u) => u.regions.map((g) => ({ acc: u.accession, entityBeg: g.entity_beg_seq_id, refBeg: g.ref_beg_seq_id, length: g.length }))) })) };
  const A = parseAtomSite(fs.readFileSync(path.join(FIX, 'rcsb_pdb', id + '.cif'), 'utf8'));
  chains.push(...buildChains(meta, A, ACC));
}
console.log(`parsed ${Object.keys(ents).length} entries -> ${chains.length} chains in ${Date.now() - t0} ms`);
check(chains.some((c) => c.key === '2HYY_A'), '2HYY_A present');
const c2hyy = chains.find((c) => c.key === '2HYY_A');
const k315 = c2hyy.unpToRes.get(315);
check(k315 !== undefined && c2hyy.resName[k315] === 'THR', `UniProt 315 in 2HYY_A is ${c2hyy.resName[k315]} (gatekeeper T315 expected; auth ${c2hyy.resAuth[k315]})`);
check(c2hyy.ligands.some((l) => l.comp === 'STI'), '2HYY_A carries imatinib (STI)');

const prof = coverageProfile(chains);
const reg = defaultRegion(prof);
console.log('coverage', prof.lo, prof.hi, 'default region', reg);
check(reg && reg.lo < 260 && reg.hi > 480, 'default region spans the kinase domain');

t0 = Date.now();
const G = analyseGlobal(chains, { lo: reg.lo, hi: reg.hi });
console.log(`global: ${G.included.length} chains, core ${G.core.length} res, ref ${chains[G.included[G.ref]].key}, missing pairs ${G.nMissing}, ${Date.now() - t0} ms`);
const n = G.included.length;
const { labels, k } = cutTree(G.merges, n, 1.5);
const med = medoids(G.D, n, labels, k);
for (let c = 0; c < k; c++) {
  const mem = [...labels].map((l, i) => [l, i]).filter(([l]) => l === c).map(([, i]) => chains[G.included[i]].key);
  console.log(` cluster ${c + 1} (${mem.length}) rep ${chains[G.included[med[c]]].key}: ${mem.join(' ')}`);
}
console.log(' fit rmsd to ref (core):', G.fitInfo.slice(0, 8).map((f) => f.rmsdCore.toFixed(2)).join(' '));
check(G.fitInfo.every((f) => f.rmsdCore < 3), 'all chains superpose on the core within 3 A');

// pocket around imatinib in 2HYY_A
const ci = chains.indexOf(c2hyy);
const li = c2hyy.ligands.findIndex((l) => l.comp === 'STI');
t0 = Date.now();
const Pk = analysePocket(chains, G.included, { kind: 'ligand', chain: ci, lig: li }, { cutoff: 6 });
console.log(`pocket: ${Pk.residues.length} residues [${Pk.residues.join(',')}], ${Pk.eligible.length} eligible chains, ${Date.now() - t0} ms`);
check(Pk.residues.includes(315) && Pk.residues.includes(381), 'pocket includes T315 and D381 (DFG)');
const pl = cutTree(Pk.merges, Pk.eligible.length, 1.0);
for (let c = 0; c < pl.k; c++) {
  const mem = Pk.eligible.filter((_, i) => pl.labels[i] === c).map((x) => { const ch = chains[x]; const inf = Pk.chains.find((y) => y.ci === x); return ch.key + '[' + inf.ligands.map((l) => ch.ligands[l].comp).filter((s) => !['GOL','EDO','SO4','CL'].includes(s)).join('+') + ']'; });
  console.log(` pocket cluster ${c + 1}: ${mem.join(' ')}`);
}
const pdb = chainToPDB(c2hyy);
check(pdb.split('\n').filter((l) => l.startsWith('HETATM')).length > 30 && /^ATOM  .{6} CA  THR A 315/m.test(pdb), 'PDB export: ligand HETATM + UniProt numbering');
console.log(ok ? '\nALL PASS' : '\nSOME FAILED');
process.exit(ok ? 0 : 1);
