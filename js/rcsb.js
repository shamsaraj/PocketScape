// Data access: UniProt REST, RCSB Search API, RCSB Data API (GraphQL), RCSB/PDBe coordinate files.
// Runs inside the Web Worker. Coordinate files are cached (gzipped) in IndexedDB.

const SEARCH_URL = 'https://search.rcsb.org/rcsbsearch/v2/query';
const GRAPHQL_URL = 'https://data.rcsb.org/graphql';
const UNIPROT_URL = 'https://rest.uniprot.org/uniprotkb';

export const RE_PDB = /^[0-9][A-Za-z0-9]{3}$/;
export const RE_UNIPROT = /^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$/;

async function getJSON(url, init) {
  const r = await fetch(url, init);
  if (r.status === 204) return null;
  if (!r.ok) throw new Error(`${new URL(url).host} answered HTTP ${r.status}`);
  return r.json();
}

function uniprotSummary(e) {
  const pd = e.proteinDescription || {};
  const name = pd.recommendedName?.fullName?.value || pd.submissionNames?.[0]?.fullName?.value || '';
  return {
    acc: e.primaryAccession, id: e.uniProtkbId, name,
    gene: e.genes?.[0]?.geneName?.value || '', organism: e.organism?.scientificName || '',
    length: e.sequence?.length || null, reviewed: /reviewed/i.test(e.entryType || '') && !/unreviewed/i.test(e.entryType || ''),
  };
}

const FIELDS = 'accession,id,protein_name,gene_primary,organism_name,length';

export async function uniprotInfo(acc) {
  try { return uniprotSummary(await getJSON(`${UNIPROT_URL}/${acc}?fields=${FIELDS}&format=json`)); }
  catch { return { acc, id: '', name: '', gene: '', organism: '', length: null }; }
}

// Free-text (gene / name) search in UniProt; reviewed entries first.
export async function uniprotSearch(text) {
  const q = text.includes('_') ? `id:${text}` : `(gene_exact:${text}) AND reviewed:true`;
  let res = await getJSON(`${UNIPROT_URL}/search?query=${encodeURIComponent(q)}&fields=${FIELDS}&size=15&format=json`);
  let items = (res?.results || []).map(uniprotSummary);
  if (!items.length) {
    res = await getJSON(`${UNIPROT_URL}/search?query=${encodeURIComponent(`(${text}) AND reviewed:true`)}&fields=${FIELDS}&size=15&format=json`);
    items = (res?.results || []).map(uniprotSummary);
  }
  return items;
}

const GQL_ENTRY = `
query($ids:[String!]!){ entries(entry_ids:$ids){
  rcsb_id
  struct{ title }
  exptl{ method }
  rcsb_entry_info{ resolution_combined experimental_method deposited_atom_count }
  rcsb_accession_info{ initial_release_date }
  polymer_entities{
    rcsb_polymer_entity{ pdbx_description }
    rcsb_polymer_entity_container_identifiers{ entity_id asym_ids auth_asym_ids uniprot_ids }
    rcsb_polymer_entity_align{ reference_database_name reference_database_accession aligned_regions{ entity_beg_seq_id ref_beg_seq_id length } }
  }
  nonpolymer_entities{ nonpolymer_comp{ chem_comp{ id name } } }
} }`;

async function graphql(query, variables) {
  const r = await getJSON(GRAPHQL_URL, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ query, variables }) });
  if (r?.errors?.length && !r.data) throw new Error('RCSB Data API: ' + r.errors[0].message);
  return r?.data;
}

function toMeta(e) {
  const res = e.rcsb_entry_info?.resolution_combined;
  const entities = (e.polymer_entities || []).map((p) => {
    const ids = p.rcsb_polymer_entity_container_identifiers || {};
    const regions = [];
    for (const a of p.rcsb_polymer_entity_align || []) {
      if (a.reference_database_name && !/uniprot/i.test(a.reference_database_name)) continue;
      for (const g of a.aligned_regions || []) regions.push({ acc: a.reference_database_accession, entityBeg: g.entity_beg_seq_id, refBeg: g.ref_beg_seq_id, length: g.length });
    }
    return { entityId: ids.entity_id, asymIds: ids.asym_ids || [], authAsymIds: ids.auth_asym_ids || [], uniprotIds: ids.uniprot_ids || [], description: p.rcsb_polymer_entity?.pdbx_description || '', regions };
  });
  const compNames = {};
  for (const np of e.nonpolymer_entities || []) { const cc = np.nonpolymer_comp?.chem_comp; if (cc?.id) compNames[cc.id] = cc.name || ''; }
  return {
    id: e.rcsb_id, title: e.struct?.title || '', method: e.rcsb_entry_info?.experimental_method || e.exptl?.[0]?.method || '',
    resolution: Array.isArray(res) && res.length ? Math.min(...res) : null,
    atomCount: e.rcsb_entry_info?.deposited_atom_count ?? null,
    releaseDate: (e.rcsb_accession_info?.initial_release_date || '').slice(0, 10), entities, compNames,
  };
}

export async function fetchMeta(ids, onProgress = () => {}) {
  const out = new Map();
  const B = 50;
  for (let i = 0; i < ids.length; i += B) {
    const data = await graphql(GQL_ENTRY, { ids: ids.slice(i, i + B) });
    for (const e of data?.entries || []) if (e) out.set(e.rcsb_id, toMeta(e));
    onProgress(Math.min(1, (i + B) / ids.length));
  }
  return out;
}

// Chemical component (ligand) names, formulas and SMILES from the PDB Chemical Component Dictionary.
const compCache = new Map();
export async function chemComps(ids) {
  const want = [...new Set(ids)].filter((c) => /^[A-Z0-9]{1,5}$/.test(c) && !compCache.has(c));
  for (let i = 0; i < want.length; i += 40) {
    const part = want.slice(i, i + 40);
    const q = '{ ' + part.map((c, k) => `c${k}: chem_comp(comp_id:"${c}"){ chem_comp{ id name formula } rcsb_chem_comp_descriptor{ SMILES_stereo SMILES } }`).join(' ') + ' }';
    const data = await graphql(q, {});
    part.forEach((c, k) => {
      const e = data && data['c' + k];
      compCache.set(c, e ? { id: c, name: e.chem_comp?.name || '', formula: e.chem_comp?.formula || '',
        smiles: e.rcsb_chem_comp_descriptor?.SMILES_stereo || e.rcsb_chem_comp_descriptor?.SMILES || '' } : { id: c, name: '', formula: '', smiles: '' });
    });
  }
  return Object.fromEntries([...new Set(ids)].map((c) => [c, compCache.get(c) || { id: c, name: '', formula: '', smiles: '' }]));
}

// PDB ID -> UniProt accessions of its polymer entities.
export async function pdbToUniprot(id) {
  const m = await fetchMeta([id.toUpperCase()]);
  const meta = m.get(id.toUpperCase());
  if (!meta) throw new Error(`PDB entry ${id.toUpperCase()} was not found.`);
  const seen = new Map();
  for (const ent of meta.entities) for (const acc of ent.uniprotIds) if (!seen.has(acc)) seen.set(acc, { acc, description: ent.description, chains: ent.authAsymIds.join(',') });
  return { meta, uniprots: [...seen.values()] };
}

// All PDB entries with a polymer entity mapped to this UniProt accession.
export async function searchEntries(acc) {
  const body = {
    query: { type: 'group', logical_operator: 'and', nodes: [
      { type: 'terminal', service: 'text', parameters: { attribute: 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession', operator: 'exact_match', value: acc } },
      { type: 'terminal', service: 'text', parameters: { attribute: 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name', operator: 'exact_match', value: 'UniProt' } },
    ] },
    return_type: 'entry', request_options: { return_all_hits: true, results_content_type: ['experimental'] },
  };
  const r = await getJSON(SEARCH_URL, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
  return (r?.result_set || []).map((x) => x.identifier);
}

// ------------------------------------------------------------------ coordinate files + cache
const DB_NAME = 'pocketscape', STORE = 'cif';
let dbp = null;
function db() {
  if (dbp) return dbp;
  dbp = new Promise((resolve) => {
    try {
      const req = indexedDB.open(DB_NAME, 1);
      req.onupgradeneeded = () => req.result.createObjectStore(STORE);
      req.onsuccess = () => resolve(req.result);
      req.onerror = () => resolve(null);
    } catch { resolve(null); }
  });
  return dbp;
}
async function cacheGet(key) {
  const d = await db(); if (!d) return null;
  return new Promise((res) => { try { const r = d.transaction(STORE).objectStore(STORE).get(key); r.onsuccess = () => res(r.result || null); r.onerror = () => res(null); } catch { res(null); } });
}
async function cachePut(key, val) {
  const d = await db(); if (!d) return;
  return new Promise((res) => { try { const tx = d.transaction(STORE, 'readwrite'); tx.objectStore(STORE).put(val, key); tx.oncomplete = () => res(); tx.onerror = () => res(); } catch { res(); } });
}
export async function cacheClear() {
  const d = await db(); if (!d) return;
  return new Promise((res) => { const tx = d.transaction(STORE, 'readwrite'); tx.objectStore(STORE).clear(); tx.oncomplete = () => res(); tx.onerror = () => res(); });
}
async function gunzip(buf) { return new Response(new Blob([buf]).stream().pipeThrough(new DecompressionStream('gzip'))).text(); }
async function gzip(text) { return new Response(new Blob([text]).stream().pipeThrough(new CompressionStream('gzip'))).arrayBuffer(); }

export async function fetchStructure(id) {
  id = id.toUpperCase();
  const cached = await cacheGet(id);
  if (cached) { try { return { text: await gunzip(cached), cached: true }; } catch { /* fall through */ } }
  const sources = [
    async () => { const r = await fetch(`https://files.rcsb.org/download/${id}.cif.gz`); if (!r.ok) throw new Error(r.status); const b = await r.arrayBuffer(); return { gz: b, text: await gunzip(b) }; },
    async () => { const r = await fetch(`https://files.rcsb.org/download/${id}.cif`); if (!r.ok) throw new Error(r.status); return { text: await r.text() }; },
    async () => { const r = await fetch(`https://models.rcsb.org/v1/${id}/full?encoding=cif`); if (!r.ok) throw new Error(r.status); return { text: await r.text() }; },
    async () => { const r = await fetch(`https://www.ebi.ac.uk/pdbe/entry-files/download/${id.toLowerCase()}_updated.cif`); if (!r.ok) throw new Error(r.status); return { text: await r.text() }; },
  ];
  let lastErr = null;
  for (const s of sources) {
    try {
      const got = await s();
      if (!got.text.includes('_atom_site.')) throw new Error('not an mmCIF file');
      cachePut(id, got.gz || await gzip(got.text));
      return { text: got.text, cached: false };
    } catch (e) { lastErr = e; }
  }
  throw new Error(`could not download ${id} (${lastErr?.message || 'network error'})`);
}
