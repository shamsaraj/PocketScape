// Page controller: search flow, panels, viewer and plots.
import { cutTree, medoids } from './cluster.js';
import { EnsembleViewer } from './viewer.js';
import { CoverageTrack, Heatmap, Scatter, ResidueBars, resShort } from './plots.js';
import { VERSION, TOOL_NAME } from './version.js';

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const PALETTE = ['#23958E', '#E07A2F', '#5B6CC9', '#C8476B', '#7FAE2E', '#9B59B6', '#D4A72C', '#2E8BC0', '#B5651D', '#E86AA6', '#4E9E8F', '#7A8C99'];
const GREY = '#B4C0C6';
const clusterColor = (c) => PALETTE[c % PALETTE.length];
$('ver').textContent = 'v' + VERSION;
$('toolName').textContent = TOOL_NAME;
document.title = `${TOOL_NAME} | MolSpur tools`;

// ------------------------------------------------------------------ worker RPC
const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
let reqId = 0; const pending = new Map();
worker.onmessage = (e) => {
  const m = e.data;
  if (m.type === 'progress') { showProgress(m.frac, m.text); return; }
  const p = pending.get(m.id); if (!p) return; pending.delete(m.id);
  if (m.ok) p.resolve(m.result); else p.reject(new Error(m.error));
};
const call = (type, payload) => new Promise((resolve, reject) => { const id = ++reqId; pending.set(id, { resolve, reject }); worker.postMessage({ id, type, payload }); });

// ------------------------------------------------------------------ state
const S = {
  acc: null, info: null, entries: [], preferPdb: null, chains: [], chainByKey: new Map(), profile: null, region: null,
  refKey: null, global: null, globalView: null, pocket: null, view: null, mode: 'global', thr: { global: 1.5, pocket: 1.0 },
  labels: null, k: 0, med: [], visible: new Set(), colors: new Map(), busy: false,
  click: 'pocket',            // what a click on a residue does: 'pocket' or 'label'
  labelMode: 'auto', labelSet: new Set(), labelAll: false,
  showChips: true, showSeq: false, seqKey: null, seqCache: new Map(),
  pending: null,              // edited pocket residue set (pocket mode)
  repAll: { prot: 'cartoon', res: 'sticks', lig: 'default' },   // display for all entries (defaults = original look)
  objStyle: new Map(),        // key -> {color, prot, res, lig}: overrides for one entry
  lig2d: { on: false, comp: null, item: null }, compInfo: new Map(),
};
const effColor = (key) => S.objStyle.get(key)?.color || S.colors.get(key) || GREY;
const isStyled = (key) => { const o = S.objStyle.get(key); return !!(o && (o.prot || o.res || o.lig)); };
// colour square in the Objects list: split diagonally when the ligand has its own colour
const swatchBg = (key) => { const l = S.objStyle.get(key)?.ligColor; return l ? `linear-gradient(135deg, ${effColor(key)} 50%, ${l} 50%)` : effColor(key); };
const hasOwnColour = (key) => { const o = S.objStyle.get(key); return !!(o && (o.color || o.ligColor)); };

// ------------------------------------------------------------------ status / tooltip
function showProgress(frac, text) {
  if (!text) return;
  $('status').classList.remove('hidden');
  $('statusBar').style.width = `${Math.round(100 * Math.max(0, Math.min(1, frac || 0)))}%`;
  $('statusText').textContent = text;
}
function hideProgress() { $('status').classList.add('hidden'); }
async function busy(text, fn) {
  S.busy = true; showProgress(0, text);
  try { return await fn(); } finally { S.busy = false; hideProgress(); }
}
const tip = $('tip');
function showTip(html, x, y) {
  tip.innerHTML = html; tip.classList.remove('hidden');
  // keep the tooltip inside the window: flip to the left / above the pointer near the edges
  const w = tip.offsetWidth, h = tip.offsetHeight, W = window.innerWidth, H = window.innerHeight;
  let left = x + 14, top = y + 12;
  if (left + w > W - 8) left = Math.max(8, x - w - 14);
  if (top + h > H - 8) top = Math.max(8, y - h - 12);
  tip.style.left = `${left}px`; tip.style.top = `${top}px`;
}
function hideTip() { tip.classList.add('hidden'); }
let mouse = { x: 0, y: 0 };
document.addEventListener('mousemove', (e) => { mouse = { x: e.clientX, y: e.clientY }; });

// ------------------------------------------------------------------ viewer & plots
const viewer = new EnsembleViewer($('viewer'), {
  onPick: (sel) => {
    if (S.busy || !S.global) return;
    if (sel.kind === 'residue' && (S.click === 'label' || S.mode === 'pocket')) residueClick(sel.unp, sel.key);
    else runPocket(sel);
  },
  onHover: (key, atom) => {
    if (!key) { hideTip(); return; }
    const c = S.chainByKey.get(key);
    let what;
    if (atom.chain === 'L') { const L = c?.ligands[atom.resi - 1]; what = `${esc(atom.resn)} ${L ? esc(L.authAsym + L.authSeq) : ''}${L?.name ? ' · ' + esc(L.name.toLowerCase()) : ''}`; }
    else if (atom.chain === 'A') what = `${esc(atom.resn)} ${atom.resi} <span style="opacity:.7">(UniProt)</span> · ${esc(atom.atom)}`;
    else what = `${esc(atom.resn)} auth ${atom.resi} (not mapped)`;
    showTip(`<b>${esc(key)}</b> · ${what}`, mouse.x, mouse.y);
  },
});
new ResizeObserver(() => viewer.resize()).observe($('viewer'));

const cov = new CoverageTrack($('cov'), (sel) => { $('rLo').value = sel.lo; $('rHi').value = sel.hi; S.region = sel; runGlobal(); });
const heat = new Heatmap($('heat'), {
  onHover: (p, e) => { if (!p) return hideTip(); const v = S.view; showTip(`${esc(v.keys[p.a])} · ${esc(v.keys[p.b])}: <b>${p.v === p.v ? p.v.toFixed(2) + ' Å' : 'n/a'}</b>`, e.clientX, e.clientY); },
  onClick: (p) => { const v = S.view; S.visible = new Set([v.keys[p.a], v.keys[p.b]]); refresh({ zoom: true }); },
});
const mds = new Scatter($('mds'), {
  onHover: (i, e) => { if (i === null) return hideTip(); const v = S.view; const key = v.keys[i]; showTip(`<b>${esc(key)}</b> · cluster ${S.labels[i] + 1}${ligText(key) ? ' · ' + esc(ligText(key)) : ''}`, e.clientX, e.clientY); },
  onClick: (i) => { const key = S.view.keys[i]; if (S.visible.has(key)) S.visible.delete(key); else S.visible.add(key); refresh(); },
});

// ------------------------------------------------------------------ search flow
$('qform').addEventListener('submit', (e) => { e.preventDefault(); const q = $('q').value.trim(); if (q) search(q); });
document.querySelectorAll('.ex').forEach((b) => b.addEventListener('click', () => { $('q').value = b.dataset.q; search(b.dataset.q); }));

function setDataset(html) { $('dsBody').innerHTML = html; }
function errorBox(msg) { setDataset(`<div class="err">${esc(msg)}</div>`); }

async function search(q) {
  if (S.busy) return;
  try {
    const r = await busy('Looking up…', () => call('resolve', { query: q }));
    if (r.kind === 'uniprot') return selectAcc(r.acc, null);
    if (r.kind === 'pdb') {
      if (!r.uniprots.length) return errorBox(`${r.id} has no chain mapped to UniProt.`);
      if (r.uniprots.length === 1) return selectAcc(r.uniprots[0].acc, r.id);
      setDataset(`<div class="small">${esc(r.id)} contains several proteins. Pick one:</div><div class="choices">${r.uniprots.map((u) =>
        `<button class="choice" data-acc="${esc(u.acc)}"><b>${esc(u.acc)}</b> · ${esc(u.description)} <span class="muted">(chains ${esc(u.chains)})</span></button>`).join('')}</div>`);
      $('dsBody').querySelectorAll('.choice').forEach((b) => b.addEventListener('click', () => selectAcc(b.dataset.acc, r.id)));
      return;
    }
    if (!r.items.length) return errorBox(`No reviewed UniProt entry found for “${q}”.`);
    setDataset(`<div class="small">Pick a UniProt entry:</div><div class="choices">${r.items.map((u) =>
      `<button class="choice" data-acc="${esc(u.acc)}"><b>${esc(u.acc)}</b> ${esc(u.id)}<br><span class="muted">${esc(u.name)} · <i>${esc(u.organism)}</i></span></button>`).join('')}</div>`);
    $('dsBody').querySelectorAll('.choice').forEach((b) => b.addEventListener('click', () => selectAcc(b.dataset.acc, null)));
  } catch (e) { errorBox(e.message); }
}

// Phones: one-column layout (css), foldable cards; region, display and export start folded.
const phoneMQ = window.matchMedia('(max-width: 760px)');
function isPhone() { return phoneMQ.matches; }
(function setupFoldableCards() {
  document.querySelectorAll('.panel .card').forEach((card) => {
    const head = card.querySelector(':scope > .card-head') || card.querySelector(':scope > h2');
    if (!head) return;
    card.classList.add('collapsible');
    head.addEventListener('click', (e) => {
      if (!isPhone() || e.target.closest('button, a, input, select, label')) return;
      card.classList.toggle('collapsed');
    });
  });
  if (isPhone()) {
    for (const id of ['regionCard', 'displayCard']) $(id)?.classList.add('collapsed');
    $('regionCard')?.closest('.panel')?.querySelector('.card:last-child')?.classList.add('collapsed'); // Export
  }
})();

// Anonymous usage count: only on molspur.de, one +1 per search, nothing else is sent.
function countSearch() {
  if (!/(^|\.)molspur\.de$/.test(location.hostname)) return;
  try { fetch('count.php', { method: 'POST', headers: { 'X-PocketScape': 'search' }, keepalive: true }).catch(() => {}); } catch { /* ignore */ }
}

const methodClass = (m) => (/x-ray/i.test(m) ? 'xray' : /^EM$|electron/i.test(m) ? 'em' : /nmr/i.test(m) ? 'nmr' : 'other');

async function selectAcc(acc, preferPdb) {
  try {
    const r = await busy('Searching the PDB…', () => call('search', { acc }));
    S.acc = acc; S.info = r.info; S.entries = r.entries; S.preferPdb = preferPdb;
    countSearch();
    try { history.replaceState(null, '', `?q=${encodeURIComponent(preferPdb || acc)}`); } catch { /* file:// */ }
    renderDataset();
    if (isPhone()) $('dataset').scrollIntoView({ behavior: 'smooth', block: 'start' });
  } catch (e) { errorBox(e.message); }
}

function renderDataset() {
  const info = S.info, E = S.entries;
  const n = { xray: 0, em: 0, nmr: 0, other: 0 };
  E.forEach((e) => n[methodClass(e.method)]++);
  if (!E.length) { setDataset(`<div class="err">No PDB entry is mapped to ${esc(S.acc)}.</div>`); return; }
  setDataset(`
    <div class="prot"><span class="pname">${esc(info.name || S.acc)}</span>
      <span class="muted"><a href="https://www.uniprot.org/uniprotkb/${esc(S.acc)}" target="_blank" rel="noopener">${esc(S.acc)}</a> ${esc(info.id || '')}${info.gene ? ' · ' + esc(info.gene) : ''}${info.organism ? ' · <i>' + esc(info.organism) + '</i>' : ''}${info.length ? ' · ' + info.length + ' aa' : ''}</span>
      <span><b>${E.length}</b> PDB entries${S.preferPdb ? ` · reference ${esc(S.preferPdb)}` : ''}</span></div>
    <div class="filters">
      <span>Method</span><span class="meth">
        <label><input type="checkbox" class="fm" value="xray" ${n.xray ? 'checked' : ''}> X-ray (${n.xray})</label>
        <label><input type="checkbox" class="fm" value="em" ${n.em ? 'checked' : ''}> EM (${n.em})</label>
        <label><input type="checkbox" class="fm" value="nmr" ${!n.xray && !n.em && n.nmr ? 'checked' : ''}> NMR (${n.nmr})</label>
        <label><input type="checkbox" class="fm" value="other"> other (${n.other})</label></span>
      <span>Resolution</span><label>≤ <input id="fRes" type="number" class="num" value="3.5" step="0.1" min="0.5"> Å</label>
      <span>Max entries</span><label><input id="fMax" type="number" class="num" value="200" step="10" min="1"> best resolution first</label>
      <span></span><label><input type="checkbox" id="fOne"> one chain per entry</label>
    </div>
    <div class="row"><button class="btn" id="loadBtn">Load</button><span id="fCount" class="small muted"></span></div>
    <div id="loadInfo" class="small"></div>`);
  const upd = () => { const ids = selectedIds(); const ch = ids.reduce((s, id) => s + (S.entries.find((e) => e.id === id)?.nChains || 0), 0);
    $('fCount').innerHTML = `${ids.length} entries · ${$('fOne').checked ? ids.length : ch} chains${ids.length > 300 ? ' <span class="warn">(large: downloads may take a few minutes)</span>' : ''}`; };
  $('dsBody').querySelectorAll('input').forEach((i) => i.addEventListener('input', upd));
  $('loadBtn').addEventListener('click', load);
  upd();
}

function selectedIds() {
  const meth = new Set([...document.querySelectorAll('.fm:checked')].map((x) => x.value));
  const maxRes = parseFloat($('fRes').value) || 99, maxN = parseInt($('fMax').value, 10) || 200;
  let E = S.entries.filter((e) => meth.has(methodClass(e.method)) && (e.resolution === null ? methodClass(e.method) === 'nmr' : e.resolution <= maxRes));
  E.sort((a, b) => (a.resolution ?? 9) - (b.resolution ?? 9) || (a.id < b.id ? -1 : 1));
  E = E.slice(0, maxN);
  const ids = E.map((e) => e.id);
  if (S.preferPdb && !ids.includes(S.preferPdb) && S.entries.some((e) => e.id === S.preferPdb)) ids.unshift(S.preferPdb);
  return ids;
}

async function load() {
  const ids = selectedIds();
  if (!ids.length) return;
  try {
    const r = await busy('Downloading structures…', () => call('load', { ids, firstChainOnly: $('fOne').checked }));
    S.chains = r.chains; S.chainByKey = new Map(r.chains.map((c) => [c.key, c]));
    S.profile = r.profile; S.region = r.region;
    S.refKey = S.preferPdb ? (r.chains.find((c) => c.pdb === S.preferPdb)?.key || null) : null;
    resetViewerModels();
    $('loadInfo').innerHTML = `${r.chains.length} chains from ${ids.length - new Set(r.failures.map((f) => f.id)).size} entries` +
      (r.failures.length ? ` · <span class="warn" title="${esc(r.failures.map((f) => f.id + ': ' + f.reason).join('\n'))}">${r.failures.length} skipped</span>` : '');
    if (!r.chains.length) return;
    $('welcome').classList.add('hidden');
    cov.set(S.profile, S.region, S.info?.length);
    $('rLo').value = S.region.lo; $('rHi').value = S.region.hi;
    await runGlobal();
    if (isPhone()) window.scrollTo({ top: 0, behavior: 'smooth' });
  } catch (e) { $('loadInfo').innerHTML = `<span class="err">${esc(e.message)}</span>`; }
}

function resetViewerModels() {
  for (const m of viewer.models.values()) viewer.v.removeModel(m);
  viewer.models.clear(); viewer.keyOfModel.clear(); viewer._firstZoom = true;
}

// ------------------------------------------------------------------ global analysis
$('rApply').addEventListener('click', () => {
  const lo = parseInt($('rLo').value, 10), hi = parseInt($('rHi').value, 10);
  if (!(hi - lo >= 10)) return;
  S.region = { lo, hi }; cov.set(S.profile, S.region, S.info?.length); runGlobal();
});
$('refSel').addEventListener('change', () => { S.refKey = $('refSel').value; runGlobal(); });

async function runGlobal() {
  if (!S.chains.length || S.busy) return;
  try {
    const g = await busy('Superposing…', () => call('global', { lo: S.region.lo, hi: S.region.hi, refKey: S.refKey }));
    S.global = g; S.refKey = g.refKey;
    resetViewerModels();   // coordinates changed
    S.globalView = { kind: 'global', keys: g.keys, n: g.keys.length, D: g.D, Draw: g.Draw, merges: g.merges, order: g.order, mds: g.mds };
    $('refSel').innerHTML = g.keys.slice().sort().map((k) => `<option ${k === g.refKey ? 'selected' : ''}>${esc(k)}</option>`).join('');
    const out = S.chains.length - g.keys.length;
    $('regionInfo').innerHTML = `${g.keys.length} chains superposed on ${g.core.length} core Cα (UniProt ${g.region.lo}–${g.region.hi}, observed in ≥80% of chains)` +
      (out ? ` · ${out} outside region` : '') + (g.nMissing ? ` · <span class="warn">${g.nMissing / 2} pairs without overlap</span>` : '');
    enterGlobal(true);
  } catch (e) { $('regionInfo').innerHTML = `<span class="err">${esc(e.message)}</span>`; }
}

function enterGlobal(resetVisible) {
  S.mode = 'global'; S.view = S.globalView; S.pocket = null;
  document.body.classList.remove('pocket');
  $('clTitle').textContent = 'Global clusters';
  $('thr').value = S.thr.global; $('thrVal').textContent = S.thr.global.toFixed(1);
  viewer.setMode({ kind: 'global' });
  S.pending = null;
  renderTopbars();
  applyLabels();
  recluster(resetVisible, true);
}

// ------------------------------------------------------------------ clustering
$('thr').addEventListener('input', () => {
  if (!S.view) return;
  S.thr[S.view.kind] = parseFloat($('thr').value); $('thrVal').textContent = S.thr[S.view.kind].toFixed(1);
  recluster(false);
});

function recluster(resetVisible, zoom = false) {
  const v = S.view; if (!v) return;
  const { labels, k } = cutTree(v.merges, v.n, S.thr[v.kind]);
  S.labels = labels; S.k = k; S.med = medoids(v.D, v.n, labels, k);
  S.colors = new Map(v.keys.map((key, i) => [key, clusterColor(labels[i])]));
  if (v.kind === 'pocket') for (const key of S.global.keys) if (!S.colors.has(key)) S.colors.set(key, GREY);
  if (resetVisible) {
    S.visible = new Set(S.med.slice(0, 24).map((i) => v.keys[i]));
    if (v.kind === 'pocket' && S.pocket?.defKey) S.visible.add(S.pocket.defKey);
  }
  $('clInfo').textContent = `${k} cluster${k === 1 ? '' : 's'} · ${v.n} chains`;
  $('legend').innerHTML = [...Array(Math.min(k, 24)).keys()].map((c) => `<span><i style="background:${clusterColor(c)}"></i>${c + 1} (${labels.filter((l) => l === c).length})</span>`).join('');
  renderObjects();
  renderResChart();
  refresh({ zoom });
}

function ligText(key) {
  const c = S.chainByKey.get(key); if (!c) return '';
  let idx = c.ligands.map((_, i) => i);
  if (S.view?.kind === 'pocket') idx = S.pocket.perChain[key]?.ligands || [];
  return [...new Set(idx.map((i) => c.ligands[i]).filter((L) => !L.additive).map((L) => L.comp))].join('+');
}

function clusterLigandSummary(keys) {
  const cnt = new Map();
  for (const k of keys) for (const comp of ligText(k).split('+').filter(Boolean)) cnt.set(comp, (cnt.get(comp) || 0) + 1);
  return [...cnt].sort((a, b) => b[1] - a[1]).slice(0, 5).map(([c, n]) => `${c}×${n}`).join(' ');
}

$('objFilter').addEventListener('input', () => renderObjects());
function renderObjects() {
  const v = S.view; if (!v) return;
  const f = $('objFilter').value.trim().toUpperCase();
  const match = (key) => !f || key.toUpperCase().includes(f) || ligText(key).toUpperCase().includes(f);
  const groups = Array.from({ length: S.k }, () => []);
  v.keys.forEach((key, i) => groups[S.labels[i]].push(i));
  const repSet = new Set(S.med);
  let html = '';
  groups.forEach((mem, c) => {
    const keys = mem.map((i) => v.keys[i]);
    const shown = keys.filter(match); if (!shown.length) return;
    const nvis = keys.filter((k) => S.visible.has(k)).length;
    html += `<div class="cl-head" data-cl="${c}" title="Click to show/hide the whole cluster"><span class="sw" style="background:${clusterColor(c)}"></span><span class="t">${c + 1}</span><span class="muted">${keys.length}${nvis ? ` · ${nvis} shown` : ''}</span><span class="ligs">${esc(clusterLigandSummary(keys))}</span></div>`;
    mem.sort((a, b) => (repSet.has(b) - repSet.has(a)) || (v.Draw[a * v.n + S.med[c]] - v.Draw[b * v.n + S.med[c]]));
    for (const i of mem) {
      const key = v.keys[i]; if (!match(key)) continue;
      const ch = S.chainByKey.get(key);
      const d = i === S.med[c] ? 'rep' : (v.Draw[i * v.n + S.med[c]]).toFixed(2);
      const comp = v.kind === 'pocket' ? S.pocket.perChain[key]?.completeness : null;
      html += `<div class="obj" data-key="${esc(key)}"><input type="checkbox" ${S.visible.has(key) ? 'checked' : ''} aria-label="show ${esc(key)}">` +
        `<button class="sw ${hasOwnColour(key) ? 'custom' : ''}" style="background:${swatchBg(key)}" title="Colour and display of ${esc(key)}" aria-label="Display options for ${esc(key)}"></button>` +
        `<span class="k ${repSet.has(i) ? 'rep' : ''} ${key === S.refKey ? 'ref' : ''} ${isStyled(key) ? 'styled' : ''}" title="Show only this object">${esc(key)}</span>` +
        `<span class="d" title="${esc(ch?.title || '')}">${ch?.resolution ? ch.resolution.toFixed(1) + ' Å' : esc(ch?.method || '')}${ligText(key) ? ' · ' + esc(ligText(key)) : ''}${comp !== null && comp < 1 ? ` · ${Math.round(comp * 100)}%` : ''}</span>` +
        `<span class="r" title="RMSD to cluster representative">${d}</span></div>`;
    }
  });
  // chains not in the current analysis
  const inView = new Set(v.keys);
  const rest = (v.kind === 'pocket' ? S.global.keys : S.chains.map((c) => c.key)).filter((k) => !inView.has(k) && match(k));
  if (rest.length) {
    html += `<div class="cl-head"><span class="sw" style="background:${GREY}"></span><span class="t">${v.kind === 'pocket' ? 'Incomplete pocket' : 'Outside region'}</span><span class="muted">${rest.length}</span></div>`;
    for (const key of rest) {
      const ch = S.chainByKey.get(key);
      const comp = v.kind === 'pocket' ? S.pocket.perChain[key]?.completeness : null;
      const showable = v.kind === 'pocket';
      html += `<div class="obj dim" data-key="${esc(key)}"><input type="checkbox" ${showable ? '' : 'disabled'} ${S.visible.has(key) ? 'checked' : ''}>` +
        (showable ? `<button class="sw ${hasOwnColour(key) ? 'custom' : ''}" style="background:${swatchBg(key)}" title="Colour and display of ${esc(key)}"></button>` : '<span></span>') + `<span class="k">${esc(key)}</span>` +
        `<span class="d">${ch?.resolution ? ch.resolution.toFixed(1) + ' Å' : ''}${comp !== null ? ` · ${Math.round(comp * 100)}% of pocket` : ` · UniProt ${ch.lo}–${ch.hi}`}</span><span class="r"></span></div>`;
    }
  }
  $('objects').innerHTML = html;
  $('objCount').textContent = `${S.visible.size} shown`;
}

$('objects').addEventListener('click', (e) => {
  const sw = e.target.closest('.sw');
  if (sw) { openObjPop(sw.closest('.obj').dataset.key, sw.getBoundingClientRect()); return; }
  const head = e.target.closest('.cl-head');
  if (head && head.dataset.cl !== undefined) {
    const c = +head.dataset.cl; const keys = S.view.keys.filter((_, i) => S.labels[i] === c);
    const allOn = keys.every((k) => S.visible.has(k));
    keys.forEach((k) => (allOn ? S.visible.delete(k) : S.visible.add(k)));
    renderObjects(); refresh(); return;
  }
  const row = e.target.closest('.obj'); if (!row) return;
  const key = row.dataset.key;
  if (e.target.matches('input[type=checkbox]')) { if (e.target.checked) S.visible.add(key); else S.visible.delete(key); $('objCount').textContent = `${S.visible.size} shown`; refresh(); }
  else if (e.target.classList.contains('k') && !row.classList.contains('dim')) { S.visible = new Set([key]); renderObjects(); refresh({ zoom: true }); }
});
$('showReps').addEventListener('click', () => { if (!S.view) return; S.visible = new Set(S.med.slice(0, 24).map((i) => S.view.keys[i])); renderObjects(); refresh({ zoom: true }); });
$('showAll').addEventListener('click', () => { if (!S.view) return; S.visible = new Set(S.view.keys); renderObjects(); refresh(); });
$('showNone').addEventListener('click', () => { S.visible = new Set(); renderObjects(); refresh(); });

// ------------------------------------------------------------------ rendering
let refreshToken = 0;
async function refresh({ zoom = false } = {}) {
  const v = S.view; if (!v) return;
  const token = ++refreshToken;
  const need = [...S.visible].filter((k) => !viewer.has(k));
  for (const key of need) {
    const pdb = await call('model', { key });
    if (token !== refreshToken && viewer.has(key)) continue;
    viewer.addModel(key, pdb, S.chainByKey.get(key)?.ligands);
  }
  if (token !== refreshToken) return;
  viewer.setVisible(S.visible);
  viewer.setColors(new Map([...S.visible].map((k) => [k, effColor(k)])));
  viewer.reps = S.repAll; viewer.objStyle = S.objStyle;
  viewer.ligColors = new Map([...S.objStyle].filter(([, o]) => o.ligColor).map(([k, o]) => [k, o.ligColor]));
  if (S.lig2d.on) renderLig2d();
  viewer.render({ zoom });
  const idx = new Map(v.keys.map((k, i) => [k, i]));
  const visIdx = new Set([...S.visible].map((k) => idx.get(k)).filter((i) => i !== undefined));
  const fin = []; for (let i = 0; i < v.Draw.length; i++) if (v.Draw[i] === v.Draw[i] && v.Draw[i] > 0) fin.push(v.Draw[i]);
  fin.sort((a, b) => a - b);
  const vmax = fin.length ? fin[Math.floor(0.95 * (fin.length - 1))] : 1;
  heat.set({ n: v.n, Draw: v.Draw, order: v.order, labels: S.labels, colors: [...Array(S.k).keys()].map(clusterColor), vmax: Math.max(vmax, 0.5) });
  mds.set({ n: v.n, xy: v.mds, labels: S.labels, colors: [...Array(S.k).keys()].map(clusterColor), visible: visIdx, ref: idx.get(S.refKey) ?? -1 });
}

function applyBackground(hex) {
  viewer.setBackground(hex);
  document.querySelector('.center').dataset.bg = hex === '#ffffff' ? 'light' : 'dark';
  try { localStorage.setItem('viewerBg', hex); } catch { /* storage unavailable */ }
  viewer.render();
}
$('optBg').addEventListener('change', () => applyBackground($('optBg').value));
{ let saved = null; try { saved = localStorage.getItem('viewerBg'); } catch { /* ignore */ }
  if (saved && [...$('optBg').options].some((o) => o.value === saved)) { $('optBg').value = saved; applyBackground(saved); } }
['optLig', 'optAdd', 'optCtx'].forEach((id) => $(id).addEventListener('change', () => {
  viewer.setOption({ optLig: 'ligands', optAdd: 'additives', optCtx: 'context' }[id], $(id).checked); viewer.render();
}));
$('optLab').addEventListener('change', () => { S.labelMode = $('optLab').value; applyLabels(); viewer.render(); renderTopbars(); });
$('optLabAll').addEventListener('change', () => { S.labelAll = $('optLabAll').checked; applyLabels(); viewer.render(); });
$('btnZoom').addEventListener('click', () => { viewer.zoom(); viewer.v.render(); });

// ------------------------------------------------------------------ pocket analysis
$('pform').addEventListener('submit', async (e) => {
  e.preventDefault();
  const text = $('psel').value.trim(); if (!text || !S.global || S.busy) return;
  try {
    const ctx = [...S.visible][0] || S.refKey;
    const sel = await call('parseSelection', { text, contextKey: ctx });
    runPocket(sel);
  } catch (err) { $('pocketInfo').innerHTML = `<span class="err">${esc(err.message)}</span>`; }
});

async function runPocket(sel, extra = {}) {
  if (sel.kind === 'ligand' && $('pUnion').checked) sel = { kind: 'ligcode', comp: sel.comp, key: sel.key };
  const opts = { cutoff: parseFloat($('pCut').value) || 6, fitMode: $('pFit').value, minComplete: (parseFloat($('pMin').value) || 0) / 100, union: $('pUnion').checked };
  const editing = !!extra.residues;
  try {
    const r = await busy('Pocket RMSD…', () => call('pocket', { sel, ...opts, residues: extra.residues || null }));
    const c = S.chainByKey.get(sel.key);
    let label;
    if (sel.kind === 'residue') label = `residue ${sel.unp} of ${sel.key}`;
    else if (sel.kind === 'ligand') { const L = c.ligands[sel.lig]; label = `${L.comp} ${L.authAsym}${L.authSeq} in ${sel.key}`; }
    else label = opts.union ? `every copy of ${sel.comp} (${r.defining.length} sites)` : `${sel.comp} in ${sel.key}`;
    const edited = editing && (r.residues.length !== r.autoResidues.length || r.residues.some((u, i) => u !== r.autoResidues[i]));
    S.pocket = { ...r, sel, opts, label, defKey: sel.key, edited };
    S.pending = new Set(r.residues);
    $('psel').value = sel.kind === 'residue' ? `${sel.key}:${sel.unp}` : sel.kind === 'ligand' ? `${sel.key}:${c.ligands[sel.lig].comp}` : `${sel.key}:${sel.comp}`;
    S.view = { kind: 'pocket', keys: r.keys, n: r.keys.length, D: r.D, Draw: r.Draw, merges: r.merges, order: r.order, mds: r.mds };
    S.mode = 'pocket';
    if (!S.seqKey || !S.chainByKey.has(S.seqKey) || !editing) S.seqKey = sel.key;
    document.body.classList.add('pocket');
    $('clTitle').textContent = 'Pocket clusters';
    $('thr').value = S.thr.pocket; $('thrVal').textContent = S.thr.pocket.toFixed(1);
    const ligByKey = Object.fromEntries(Object.entries(r.perChain).map(([k, x]) => [k, x.ligands]));
    viewer.setMode({ kind: 'pocket', residues: r.residues, ligByKey });
    renderTopbars();
    applyLabels();
    $('pocketInfo').innerHTML = `<span class="muted">${r.keys.length} chains clustered on ${r.residues.length} pocket residues (UniProt numbering)${edited ? ', edited by hand' : ''}.</span>`;
    if (editing) {
      const keep = new Set([...S.visible].filter((k) => S.chainByKey.has(k)));
      recluster(false); S.visible = keep; renderObjects(); refresh();
    } else recluster(true, true);
  } catch (err) { $('pocketInfo').innerHTML = `<span class="err">${esc(err.message)}</span>`; }
}

// ------------------------------------------------------------------ residue bars: mode line, pocket chips, sequence
function resName(u) {
  const n = S.pocket?.names?.[u];
  if (n) return n;
  const seq = S.seqCache.get(S.seqKey);
  const r = seq && seq.find((x) => x.u === u);
  return r ? r.name : '';
}
function pendingChanges() {
  if (!S.pocket || !S.pending) return 0;
  const cur = new Set(S.pocket.residues);
  let n = 0;
  for (const u of S.pending) if (!cur.has(u)) n++;
  for (const u of cur) if (!S.pending.has(u)) n++;
  return n;
}
function labelResidues() {
  if (S.labelMode === 'off') return [];
  if (S.labelMode === 'auto' && S.mode === 'pocket' && S.pocket) return S.pocket.residues;
  return [...S.labelSet].sort((a, b) => a - b);
}
function applyLabels() { viewer.setLabels({ residues: labelResidues(), all: S.labelAll }); }
function isLabelled(u) { return labelResidues().includes(u); }

function renderTopbars() {
  if (!S.global) return;
  $('topbars').classList.remove('hidden');
  const pocket = S.mode === 'pocket' && S.pocket;
  const seg = `<span class="seg" title="What a click on a residue (3D, residue bar, sequence) does"><span class="lbl">Click a residue:</span>` +
    `<button data-click="pocket" class="${S.click === 'pocket' ? 'on' : ''}">${pocket ? 'Edit pocket' : 'Pocket'}</button>` +
    `<button data-click="label" class="${S.click === 'label' ? 'on' : ''}">Label</button></span>`;
  const toggles = (pocket ? `<button class="btn-sm toggle ${S.showChips ? 'on' : ''}" data-toggle="chips">Residues</button>` : '') +
    `<button class="btn-sm toggle ${S.showSeq ? 'on' : ''}" data-toggle="seq">Sequence</button>`;
  if (pocket) {
    const p = S.pocket, nInc = S.global.keys.length - p.keys.length;
    $('modebar').innerHTML = `<span class="tag">Pocket</span><span>${p.residues.length} residues${p.edited ? ' (edited)' : ` within ${p.opts.cutoff} Å`} of ${esc(p.label)} · heavy-atom RMSD, ${p.opts.fitMode === 'pocket' ? 'fitted on pocket backbone' : 'global frame'}` +
      `${nInc ? ` · ${nInc} chains with &lt;${Math.round(p.opts.minComplete * 100)}% of the pocket left out` : ''}</span>${seg}${toggles}<button class="btn-sm" data-act="global">Back to global</button>`;
  } else {
    $('modebar').innerHTML = `<span class="tag">Global</span><span>Cα RMSD over the common core (UniProt ${S.global.region.lo}–${S.global.region.hi}), average linkage · reference <b>${esc(S.refKey)}</b></span>${seg}${toggles}`;
  }
  renderChips();
  renderSeq();
}

function renderChips() {
  const row = $('chipRow');
  if (!(S.mode === 'pocket' && S.pocket && S.showChips)) { row.classList.add('hidden'); return; }
  row.classList.remove('hidden');
  const cur = new Set(S.pocket.residues);
  const all = [...new Set([...S.pocket.residues, ...S.pocket.autoResidues, ...S.pending])].sort((a, b) => a - b);
  const n = pendingChanges();
  const isAuto = !S.pocket.edited && n === 0;
  row.innerHTML = `<span class="chips">${all.map((u) => {
    const on = S.pending.has(u), chg = on !== cur.has(u);
    return `<span class="chip ${on ? 'in' : 'out'} ${chg ? 'chg' : ''} ${isLabelled(u) ? 'lab' : ''}" data-u="${u}" title="${esc(resName(u))} ${u}${chg ? ' (changed, not applied yet)' : ''}">${esc(resShort(resName(u), u))}</span>`;
  }).join('')}</span>` +
    (n ? `<button class="btn-sm primary" data-act="apply">Re-cluster (${n} change${n === 1 ? '' : 's'})</button><button class="link small" data-act="undo">undo</button>` : '') +
    (!isAuto ? `<button class="link small" data-act="auto">back to the automatic ${S.pocket.opts.cutoff} Å set</button>` : '') +
    `<span class="muted small">${S.click === 'pocket' ? 'Click to add or remove; add more from the sequence.' : 'Click to label.'}</span>`;
}

async function renderSeq() {
  const row = $('seqRow');
  if (!S.showSeq || !S.global) { row.classList.add('hidden'); return; }
  row.classList.remove('hidden');
  const keys = (S.mode === 'pocket' ? S.global.keys : S.global.keys).slice().sort();
  if (!S.seqKey || !keys.includes(S.seqKey)) S.seqKey = (S.mode === 'pocket' && S.pocket?.defKey) || [...S.visible][0] || S.refKey || keys[0];
  if (!S.seqCache.has(S.seqKey)) S.seqCache.set(S.seqKey, await call('sequence', { key: S.seqKey }));
  const seq = S.seqCache.get(S.seqKey);
  const cur = S.mode === 'pocket' && S.pocket ? new Set(S.pocket.residues) : new Set();
  const pend = S.mode === 'pocket' && S.pending ? S.pending : cur;
  const lab = new Set(labelResidues());
  const prevScroll = row.querySelector('.seq')?.scrollLeft;
  row.innerHTML = `<select class="mini" id="seqKey" title="Sequence of this entry (UniProt numbering)">${keys.map((k) => `<option ${k === S.seqKey ? 'selected' : ''}>${esc(k)}</option>`).join('')}</select>` +
    `<div class="seq" id="seqLine">${seq.map((r) => {
      if (!r.name) return `<span class="r gap" ${r.u % 10 === 0 ? `data-n="${r.u}"` : ''} title="${r.u}: not in this structure">·</span>`;
      const cls = ['r', r.obs ? '' : 'unobs', cur.has(r.u) && pend.has(r.u) ? 'in' : '', !cur.has(r.u) && pend.has(r.u) ? 'add' : '', cur.has(r.u) && !pend.has(r.u) ? 'rem' : '', lab.has(r.u) ? 'lab' : ''].join(' ');
      return `<span class="${cls}" data-u="${r.u}" ${r.u % 10 === 0 ? `data-n="${r.u}"` : ''} title="${esc(r.name)} ${r.u} (UniProt) · author ${esc(r.auth)}${r.obs ? '' : ' · no Cα'}">${r.aa}</span>`;
    }).join('')}</div>`;
  const line = row.querySelector('.seq');
  if (prevScroll !== undefined && prevScroll !== null) line.scrollLeft = prevScroll;
  else {
    const first = line.querySelector('.r.in, .r.lab');
    if (first) line.scrollLeft = Math.max(0, first.offsetLeft - 60);
  }
}

function residueClick(u, key) {
  if (S.click === 'label') {
    // switching to chosen labels starts from an empty set, so a click labels just that residue
    if (S.labelMode !== 'chosen') { S.labelSet = new Set(); S.labelMode = 'chosen'; $('optLab').value = 'chosen'; }
    if (S.labelSet.has(u)) S.labelSet.delete(u); else S.labelSet.add(u);
    applyLabels(); viewer.render(); renderChips(); renderSeq(); renderResChart();
    return;
  }
  if (S.mode === 'pocket' && S.pending) {
    if (S.pending.has(u)) S.pending.delete(u); else S.pending.add(u);
    renderChips(); renderSeq();
    return;
  }
  runPocket({ kind: 'residue', key: key || S.seqKey, unp: u });
}

$('topbars').addEventListener('click', (e) => {
  const t = e.target.closest('[data-click],[data-toggle],[data-act],.chip[data-u],.seq .r[data-u]');
  if (!t) return;
  if (t.dataset.click) { S.click = t.dataset.click; renderTopbars(); return; }
  if (t.dataset.toggle === 'chips') { S.showChips = !S.showChips; renderTopbars(); return; }
  if (t.dataset.toggle === 'seq') { S.showSeq = !S.showSeq; renderTopbars(); return; }
  if (t.dataset.act === 'global') { enterGlobal(true); return; }
  if (t.dataset.act === 'apply') { if (S.pending.size < 3) { $('pocketInfo').innerHTML = '<span class="err">Keep at least 3 residues in the pocket.</span>'; return; } runPocket(S.pocket.sel, { residues: [...S.pending] }); return; }
  if (t.dataset.act === 'undo') { S.pending = new Set(S.pocket.residues); renderChips(); renderSeq(); return; }
  if (t.dataset.act === 'auto') { runPocket(S.pocket.sel, { residues: S.pocket.autoResidues }); return; }
  if (t.dataset.u && !S.busy) residueClick(+t.dataset.u, t.closest('#seqRow') ? S.seqKey : S.pocket?.defKey);
});
$('topbars').addEventListener('change', (e) => { if (e.target.id === 'seqKey') { S.seqKey = e.target.value; renderSeq(); } });

// ------------------------------------------------------------------ per-residue chart (pocket mode)
const resBars = new ResidueBars($('resbars'), {
  onHover: (info, e) => {
    if (!info) return hideTip();
    if (info.structures) {
      const MAX = 14, list = info.structures.slice(0, MAX).map((x) => `${esc(x.key)} <span style="opacity:.75">${x.v.toFixed(2)} Å</span>`);
      showTip(`<span style="color:${clusterColor(info.cluster)}">●</span> <b>cluster ${info.cluster + 1}</b> · ${esc(info.name)} ${info.u} · mean ${info.clusterMean.toFixed(2)} Å<br>` +
        list.join('<br>') + (info.structures.length > MAX ? `<br>… and ${info.structures.length - MAX} more` : ''), e.clientX, e.clientY);
      return;
    }
    const parts = info.perCluster.filter((x) => x.v === x.v).map((x) => `<span style="color:${clusterColor(x.c)}">●</span> ${x.c + 1}: ${x.v.toFixed(2)}`);
    showTip(`<b>${esc(info.name)} ${info.u}</b> · mean ${info.mean === info.mean ? info.mean.toFixed(2) : 'n/a'} Å<br>${parts.join(' · ')}<br><span style="opacity:.7">point at a dot to see its structures</span>`, e.clientX, e.clientY);
  },
  onClick: (u) => { const was = S.click; S.click = 'label'; residueClick(u); S.click = was; },
});
function renderResChart() {
  if (S.mode !== 'pocket' || !S.pocket || !S.labels) return;
  const p = S.pocket;
  resBars.set({ P: p.residues, names: p.names, dev: p.resDev, keys: p.keys, n: p.keys.length, labels: S.labels, colors: [...Array(S.k).keys()].map(clusterColor), labelled: new Set(labelResidues()), maxClusters: 8 });
  $('resLegend').innerHTML = `medoid: <b>${esc(p.keys[p.medoid] || '')}</b>`;
}

// ------------------------------------------------------------------ display options (all entries / one entry)
const REP_PROT = [['cartoon', 'Cartoon'], ['lines', 'Lines'], ['sticks', 'Sticks'], ['ballstick', 'Ball and stick']];
const REP_RES = [['sticks', 'Sticks'], ['lines', 'Lines'], ['ballstick', 'Ball and stick']];
const REP_LIG = [['default', 'Default'], ['sticks', 'Sticks'], ['ballstick', 'Ball and stick'], ['lines', 'Lines'], ['spheres', 'Spheres']];
[['repProt', 'prot'], ['repRes', 'res'], ['repLig', 'lig']].forEach(([id, k]) => $(id).addEventListener('change', () => { S.repAll[k] = $(id).value; refresh(); }));

let popKey = null;
function openObjPop(key, rect) {
  popKey = key;
  const o = S.objStyle.get(key) || {};
  const opt = (list, cur) => `<option value="">Like all (${esc(list.find(([v]) => v === S.repAll[cur === 'p' ? 'prot' : cur === 'r' ? 'res' : 'lig'])?.[1] || '')})</option>` +
    list.map(([v, t]) => `<option value="${v}" ${(cur === 'p' ? o.prot : cur === 'r' ? o.res : o.lig) === v ? 'selected' : ''}>${t}</option>`).join('');
  const pop = $('objPop');
  pop.innerHTML = `<h3>${esc(key)}</h3>
    <label>Protein colour</label><span class="row"><input type="color" id="popColor" value="${effColor(key)}"><button class="link small" id="popColorReset">cluster colour</button></span>
    <label>Ligand colour</label><span class="row"><input type="color" id="popLigColor" value="${o.ligColor || effColor(key)}"><button class="link small" id="popLigColorReset">like protein</button></span>
    <label for="popProt">Protein</label><select id="popProt" class="mini">${opt(REP_PROT, 'p')}</select>
    <label for="popRes">Pocket residues</label><select id="popRes" class="mini">${opt(REP_RES, 'r')}</select>
    <label for="popLig">Ligands</label><select id="popLig" class="mini">${opt(REP_LIG, 'l')}</select>
    <div class="full"><button class="link small" id="popReset">reset this entry</button><button class="btn-sm" id="popClose">Close</button></div>`;
  pop.classList.remove('hidden');
  const w = 250, h = pop.offsetHeight || 190;
  pop.style.left = `${Math.min(window.innerWidth - w - 8, rect.right + 8)}px`;
  pop.style.top = `${Math.max(8, Math.min(window.innerHeight - h - 8, rect.top - 10))}px`;
}
function updateObj(key, patch) {
  const o = { ...(S.objStyle.get(key) || {}), ...patch };
  for (const k of Object.keys(o)) if (!o[k]) delete o[k];
  if (Object.keys(o).length) S.objStyle.set(key, o); else S.objStyle.delete(key);
  if (!S.visible.has(key)) S.visible.add(key);
  renderObjects(); refresh();
}
$('objPop').addEventListener('input', (e) => {
  if (!popKey) return;
  if (e.target.id === 'popColor') { updateObj(popKey, { color: e.target.value }); if (!S.objStyle.get(popKey)?.ligColor) $('popLigColor').value = e.target.value; }
  if (e.target.id === 'popLigColor') updateObj(popKey, { ligColor: e.target.value });
});
$('objPop').addEventListener('change', (e) => {
  if (!popKey) return;
  if (e.target.id === 'popProt') updateObj(popKey, { prot: e.target.value });
  if (e.target.id === 'popRes') updateObj(popKey, { res: e.target.value });
  if (e.target.id === 'popLig') updateObj(popKey, { lig: e.target.value });
});
$('objPop').addEventListener('click', (e) => {
  if (!popKey) return;
  if (e.target.id === 'popColorReset') { updateObj(popKey, { color: null }); $('popColor').value = effColor(popKey); if (!S.objStyle.get(popKey)?.ligColor) $('popLigColor').value = effColor(popKey); }
  if (e.target.id === 'popLigColorReset') { updateObj(popKey, { ligColor: null }); $('popLigColor').value = effColor(popKey); }
  if (e.target.id === 'popReset') { S.objStyle.delete(popKey); renderObjects(); refresh(); $('objPop').classList.add('hidden'); popKey = null; }
  if (e.target.id === 'popClose') { $('objPop').classList.add('hidden'); popKey = null; }
});
document.addEventListener('pointerdown', (e) => {
  if (!popKey || e.target.closest('#objPop') || e.target.closest('.obj .sw')) return;
  $('objPop').classList.add('hidden'); popKey = null;
});

// ------------------------------------------------------------------ 2D ligand (SMILES from the PDB Chemical Component Dictionary, drawn with SmilesDrawer)
let smilesLib = null;
function loadSmilesDrawer() {
  if (smilesLib) return smilesLib;
  smilesLib = new Promise((resolve, reject) => {
    const sc = document.createElement('script'); sc.src = 'lib/smiles-drawer.min.js';
    sc.onload = () => resolve(window.SmilesDrawer); sc.onerror = () => reject(new Error('SmilesDrawer could not be loaded'));
    document.head.appendChild(sc);
  });
  return smilesLib;
}
// ligands in the shown entries, one item per entry (comp + chain object), e.g. "STI · 2HYY_A"
function shownLigands() {
  const out = [];
  for (const key of [...S.visible].sort()) {
    const c = S.chainByKey.get(key); if (!c) continue;
    let idx = c.ligands.map((_, i) => i);
    if (S.mode === 'pocket' && S.pocket) idx = S.pocket.perChain[key]?.ligands || [];
    const seen = new Set();
    for (const i of idx) { const L = c.ligands[i]; if (L.additive || seen.has(L.comp)) continue; seen.add(L.comp); out.push({ id: `${L.comp}|${key}`, comp: L.comp, key }); }
  }
  return out;
}
$('opt2d').addEventListener('change', () => { S.lig2d.on = $('opt2d').checked; $('lig2d').classList.toggle('hidden', !S.lig2d.on); if (S.lig2d.on) renderLig2d(); });
$('lig2dClose').addEventListener('click', () => { S.lig2d.on = false; $('opt2d').checked = false; $('lig2d').classList.add('hidden'); });
$('lig2dSel').addEventListener('change', () => { S.lig2d.item = $('lig2dSel').value; renderLig2d(); });
let lig2dToken = 0;
async function renderLig2d() {
  const token = ++lig2dToken;
  $('lig2d').style.bottom = `${(document.querySelector('.vtools')?.offsetHeight || 40) + 22}px`;
  const items = shownLigands();
  const byId = new Map(items.map((x) => [x.id, x]));
  const pocketComp = S.mode === 'pocket' && S.pocket?.sel && (S.pocket.sel.comp || (S.pocket.sel.kind === 'ligand' && S.chainByKey.get(S.pocket.sel.key)?.ligands[S.pocket.sel.lig]?.comp));
  if (!S.lig2d.item || !byId.has(S.lig2d.item)) {
    const pref = pocketComp && (byId.get(`${pocketComp}|${S.pocket.sel.key}`) || items.find((x) => x.comp === pocketComp));
    S.lig2d.item = (pref || items[0])?.id || null;
  }
  $('lig2dSel').innerHTML = items.length ? items.map((x) => `<option value="${esc(x.id)}" ${x.id === S.lig2d.item ? 'selected' : ''}>${esc(x.comp)} · ${esc(x.key)}</option>`).join('') : '<option>no ligand in the shown entries</option>';
  const svg = $('lig2dSvg'); svg.innerHTML = '';
  const cur = byId.get(S.lig2d.item);
  if (!cur) { $('lig2dInfo').textContent = ''; return; }
  S.lig2d.comp = cur.comp;
  const comp = S.lig2d.comp;
  try {
    if (!S.compInfo.has(comp)) {
      $('lig2dInfo').textContent = 'Loading…';
      const got = await call('chemComps', { comps: [comp] });
      for (const [k, v] of Object.entries(got)) S.compInfo.set(k, v);
    }
    const info = S.compInfo.get(comp);
    const SD = await loadSmilesDrawer();
    if (token !== lig2dToken) return;
    $('lig2dInfo').innerHTML = `<b>${esc(comp)}</b> in <b>${esc(cur.key)}</b> · ${esc((info.name || '').toLowerCase())}${info.formula ? ' · ' + esc(info.formula) : ''} · <a href="https://www.rcsb.org/ligand/${encodeURIComponent(comp)}" target="_blank" rel="noopener">ligand</a> · <a href="https://www.rcsb.org/structure/${encodeURIComponent(cur.key.split('_')[0])}" target="_blank" rel="noopener">entry ${esc(cur.key.split('_')[0])}</a>`;
    if (!info.smiles) { $('lig2dInfo').innerHTML += '<br>No SMILES available for this component.'; return; }
    const w = svg.clientWidth || 244, h = svg.clientHeight || 200;
    const drawer = new SD.SvgDrawer({ width: w, height: h, padding: 8, compactDrawing: false, bondThickness: 2.2, fontSizeLarge: 14, fontSizeSmall: 9, fontFamily: '"Red Hat Text", system-ui, sans-serif',
      themes: { molspur: { C: '#E6F1F3', O: '#FF7A6E', N: '#7FB2FF', F: '#90E050', CL: '#4FD06A', BR: '#D9785A', I: '#C27BE0', P: '#FFA040', S: '#F2D04A', B: '#F5B5A0', SI: '#E0C890', H: '#9FB9C2', BACKGROUND: '#0F2F44' } } });
    SD.parse(info.smiles, (tree) => {
      if (token !== lig2dToken) return;
      drawer.draw(tree, svg, 'molspur');
      // fit the drawing to the panel
      try {
        const b = svg.getBBox(), pad = 6;
        svg.setAttribute('viewBox', `${b.x - pad} ${b.y - pad} ${b.width + 2 * pad} ${b.height + 2 * pad}`);
        svg.setAttribute('preserveAspectRatio', 'xMidYMid meet');
        svg.style.width = '100%'; svg.style.height = '200px';
      } catch { /* not rendered yet */ }
    }, () => { $('lig2dInfo').innerHTML += '<br>This SMILES could not be drawn.'; });
  } catch (err) { $('lig2dInfo').textContent = err.message; }
}

// ------------------------------------------------------------------ exports
function download(name, data, type = 'text/plain') {
  const blob = data instanceof Blob ? data : new Blob([data], { type });
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}
const stem = () => `pocketscape_${S.acc || 'export'}${S.mode === 'pocket' ? '_pocket' : ''}`;
const csvCell = (s) => (/[",\n]/.test(String(s)) ? `"${String(s).replace(/"/g, '""')}"` : String(s));

$('exCsv').addEventListener('click', () => {
  const v = S.view; if (!v) return;
  const rows = [['object', 'pdb', 'chain', 'cluster', 'representative', 'rmsd_to_representative', 'resolution', 'method', 'release_date', 'ligands', 'pocket_completeness'].join(',')];
  v.keys.forEach((key, i) => {
    const c = S.chainByKey.get(key), cl = S.labels[i], rep = S.med[cl];
    rows.push([key, c.pdb, c.auth, cl + 1, v.keys[rep], v.Draw[i * v.n + rep].toFixed(3), c.resolution ?? '', c.method, c.releaseDate, ligText(key),
      v.kind === 'pocket' ? S.pocket.perChain[key].completeness.toFixed(2) : ''].map(csvCell).join(','));
  });
  download(`${stem()}_clusters.csv`, rows.join('\n'), 'text/csv');
});

$('exMat').addEventListener('click', () => {
  const v = S.view; if (!v) return;
  const rows = [['', ...v.keys].join(',')];
  v.keys.forEach((k, i) => rows.push([k, ...v.keys.map((_, j) => { const x = v.Draw[i * v.n + j]; return x === x ? x.toFixed(3) : ''; })].join(',')));
  download(`${stem()}_rmsd.csv`, rows.join('\n'), 'text/csv');
});

$('exPng').addEventListener('click', async () => { const uri = viewer.png(); const b = await (await fetch(uri)).blob(); download(`${stem()}.png`, b); });

$('exPml').addEventListener('click', () => {
  const v = S.view; if (!v || !S.global) return;
  const T = S.global.transforms;
  const keys = v.kind === 'pocket' ? S.global.keys : v.keys;
  const idx = new Map(v.keys.map((k, i) => [k, i]));
  const byPdb = new Map();
  for (const key of keys) { const c = S.chainByKey.get(key); if (!byPdb.has(c.pdb)) byPdb.set(c.pdb, []); byPdb.get(c.pdb).push(c); }
  const mat = (t) => `[${[...t.R.slice(0, 3), t.t[0], ...t.R.slice(3, 6), t.t[1], ...t.R.slice(6, 9), t.t[2], 0, 0, 0, 1].map((x) => +x.toFixed(6)).join(', ')}]`;
  const L = [
    `# ${TOOL_NAME} v${VERSION} -- ${S.acc} (${S.info?.id || ''}), ${new Date().toISOString().slice(0, 10)}`,
    `# ${v.kind === 'pocket' ? `Pocket clusters: ${S.pocket.label}, cut ${S.thr.pocket} A` : `Global clusters: UniProt ${S.global.region.lo}-${S.global.region.hi}, cut ${S.thr.global} A`}`,
    '# In PyMOL:  run this_file.py   (fetches the entries from the PDB; needs internet)',
    'from pymol import cmd, util', '',
    'def _ee_load(pdb, chains):',
    '    tmp = "_ee_" + pdb',
    '    cmd.fetch(pdb, tmp, type="cif", async_=0)',
    '    for obj, ch, m in chains:',
    '        sel = "(%s and chain %s and polymer)" % (tmp, ch)',
    '        cmd.create(obj, "%s or (byres ((%s and not polymer and not solvent) within 4.5 of %s))" % (sel, tmp, sel))',
    '        cmd.transform_selection(obj, m, homogenous=1)',
    '    cmd.delete(tmp)', '',
  ];
  for (const [pdb, cs] of byPdb) L.push(`_ee_load("${pdb}", [${cs.map((c) => `("${c.key}", "${c.auth}", ${mat(T[c.key])})`).join(', ')}])`);
  L.push('', 'cmd.hide("everything")');
  for (let c = 0; c < S.k; c++) {
    const hex = clusterColor(c); const rgb = [1, 3, 5].map((o) => +(parseInt(hex.slice(o, o + 2), 16) / 255).toFixed(3));
    const objs = v.keys.filter((_, i) => S.labels[i] === c);
    L.push(`cmd.set_color("ee_cl${c + 1}", [${rgb.join(', ')}])`);
    L.push(`cmd.group("cluster_${String(c + 1).padStart(2, '0')}", "${objs.join(' ')}")`);
    for (const o of objs) L.push(`cmd.color("ee_cl${c + 1}", "${o} and elem C"); cmd.set("cartoon_color", "ee_cl${c + 1}", "${o}")`);
  }
  const outside = keys.filter((k) => !idx.has(k));
  if (outside.length) { L.push(`cmd.group("incomplete_pocket", "${outside.join(' ')}")`, `cmd.color("grey70", "incomplete_pocket and elem C")`); }
  if (v.kind === 'pocket') {
    const parts = [];
    for (const key of keys) {
      const au = S.pocket.perChain[key]?.auth || {};
      const resi = S.pocket.residues.map((u) => au[u]).filter(Boolean).map((r) => String(r).replace(/-/g, '\\-'));
      if (resi.length) parts.push(`(${key} and polymer and resi ${resi.join('+')})`);
    }
    L.push(`cmd.select("ee_pocket", "${parts.join(' or ')}")`);
    L.push('cmd.show("sticks", "ee_pocket and not hydro")', 'cmd.show("sticks", "byres (organic within 4 of ee_pocket)")', 'cmd.show("spheres", "inorganic within 4 of ee_pocket")', 'cmd.set("sphere_scale", 0.3)');
    L.push('cmd.orient("ee_pocket")');
  } else {
    L.push('cmd.show("cartoon")', 'cmd.show("sticks", "organic and not hydro")', 'cmd.orient()');
  }
  for (const key of keys) if (!S.visible.has(key)) L.push(`cmd.disable("${key}")`);
  L.push('util.cnc("all")', 'cmd.deselect()');
  download(`${stem()}.py`, L.join('\n') + '\n', 'text/x-python');
});

$('clearCache').addEventListener('click', async () => { await call('clearCache'); $('clearCache').textContent = 'Cache cleared'; });

// ------------------------------------------------------------------ start from URL (?q=P00519)
const q0 = new URLSearchParams(location.search).get('q');
if (q0) { $('q').value = q0; search(q0); }
