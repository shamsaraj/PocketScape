// Thin wrapper around 3Dmol.js: one 3Dmol model per chain object (e.g. 2HYY_A).
// Chain 'A' holds residues with UniProt numbering, 'X' unmapped residues, 'L' ligands (resi = ligand index + 1).
/* global $3Dmol */

const ELEM = { N: 0x3050f8, O: 0xff0d0d, S: 0xe0c020, P: 0xff8000, F: 0x90e050, CL: 0x1ff01f, BR: 0xa62929, I: 0x940094,
  FE: 0xe06633, MG: 0x228b22, ZN: 0x7d80b0, CA: 0x3d3d3d, MN: 0x9c7ac7, NA: 0xab5cf2, K: 0x8f40d4, CU: 0xc88033, CO: 0xf090a0, NI: 0x50d050, SE: 0xffa100, B: 0xffb5b5 };

function scheme(carbonHex) {
  const map = {};
  for (const [k, v] of Object.entries(ELEM)) { map[k] = v; map[k[0] + k.slice(1).toLowerCase()] = v; }
  map.C = carbonHex;
  return { prop: 'elem', map };
}
const hexNum = (h) => parseInt(h.replace('#', ''), 16);

// Atom representations shared by protein, pocket residues and ligands (element colours, carbon = object colour).
function repStyle(rep, cs, part) {
  switch (rep) {
    case 'lines': return { line: { colorscheme: cs } };
    case 'ballstick': return { stick: { radius: 0.1, colorscheme: cs }, sphere: { scale: 0.22, colorscheme: cs } };
    case 'spheres': return { sphere: { colorscheme: cs } };
    case 'sticks':
    default: return { stick: { radius: part === 'ligand' ? 0.2 : part === 'protein' ? 0.12 : 0.14, colorscheme: cs } };
  }
}

export class EnsembleViewer {
  constructor(el, { onPick, onHover } = {}) {
    this.el = el;
    this.bg = '#ffffff';
    this.v = $3Dmol.createViewer(el, { backgroundColor: this.bg, antialias: true });
    this.models = new Map();   // key -> model
    this.keyOfModel = new Map(); // model id -> key
    this.visible = new Set();
    this.colors = new Map();
    this.ligInfo = new Map();  // key -> [{comp, additive}]
    this.mode = { kind: 'global' };
    this.opts = { context: false, ligands: true, additives: false, surface: false };
    this.labels = { residues: [], all: false };
    this.reps = { prot: 'cartoon', res: 'sticks', lig: 'default' };   // defaults = the original look
    this.objStyle = new Map();   // key -> {prot, res, lig} overrides
    this.ligColors = new Map();  // key -> ligand carbon colour, when it differs from the structure colour
    this.onPick = onPick; this.onHover = onHover;
    this.v.setHoverDuration(80);
    this._firstZoom = true;
  }

  has(key) { return this.models.has(key); }

  addModel(key, pdbText, ligands) {
    if (this.models.has(key)) return;
    const m = this.v.addModel(pdbText, 'pdb');
    this.models.set(key, m); this.keyOfModel.set(m.getID(), key); this.ligInfo.set(key, ligands || []);
    m.setStyle({}, {});
    this.v.setClickable({ model: m }, true, (atom) => this._pick(key, atom));
    this.v.setHoverable({ model: m }, true, (atom) => this.onHover && this.onHover(key, atom), () => this.onHover && this.onHover(null));
  }

  _pick(key, atom) {
    if (!this.onPick) return;
    if (atom.chain === 'L') this.onPick({ kind: 'ligand', key, lig: atom.resi - 1, comp: atom.resn });
    else if (atom.chain === 'A') this.onPick({ kind: 'residue', key, unp: atom.resi, resn: atom.resn });
  }

  setVisible(keys) { this.visible = new Set(keys); }
  setColors(map) { this.colors = map; }
  setMode(mode) { this.mode = mode; }
  setLabels(labels) { this.labels = labels; }
  setOption(k, v) { this.opts[k] = v; }
  setBackground(hex) { this.bg = hex; this.v.setBackgroundColor(hex); }
  get dark() { return this.bg !== '#ffffff'; }

  ligandResi(key, pocketOnly) {
    const ligs = this.ligInfo.get(key) || [];
    const allow = (i) => (this.opts.additives || !ligs[i].additive);
    if (pocketOnly) {
      const pk = this.mode.ligByKey?.[key] || [];
      return pk.filter(allow).map((i) => i + 1);
    }
    return ligs.map((_, i) => i).filter(allow).map((i) => i + 1);
  }

  render({ zoom = false } = {}) {
    const v = this.v;
    v.removeAllLabels();
    v.removeAllSurfaces();
    for (const [key, m] of this.models) {
      m.setStyle({}, {});
      if (!this.visible.has(key)) continue;
      const col = this.colors.get(key) || '#9aa7ad';
      const cs = scheme(hexNum(col));
      const lcs = this.ligColors.has(key) ? scheme(hexNum(this.ligColors.get(key))) : cs;   // own ligand colour, if set
      const o = this.objStyle.get(key) || {};
      const prot = o.prot || this.reps.prot, res = o.res || this.reps.res, lig = o.lig || this.reps.lig;
      if (this.mode.kind === 'global') {
        m.setStyle({ chain: ['A', 'X'] }, prot === 'cartoon' ? { cartoon: { color: col, thickness: 0.4 } } : repStyle(prot, cs, 'protein'));
        if (this.opts.ligands) {
          const resi = this.ligandResi(key, false);
          if (resi.length) m.setStyle({ chain: 'L', resi }, lig === 'default' ? { stick: { radius: 0.18, colorscheme: lcs } } : repStyle(lig, lcs, 'ligand'));
        }
      } else {
        const P = this.mode.residues;
        if (this.opts.context) m.setStyle({ chain: ['A', 'X'] }, prot === 'cartoon' ? { cartoon: { color: col, opacity: 0.35, thickness: 0.2 } } : repStyle(prot, cs, 'protein'));
        v.addStyle({ model: m, chain: 'A', resi: P }, repStyle(res, cs, 'residue'));
        v.addStyle({ model: m, chain: 'A', resi: P, atom: 'CA' }, { sphere: { radius: res === 'lines' ? 0.15 : 0.22, color: col } });
        if (this.opts.ligands) {
          const resi = this.ligandResi(key, true);
          if (resi.length) m.setStyle({ chain: 'L', resi }, lig === 'default' ? { stick: { radius: 0.2, colorscheme: lcs }, sphere: { scale: 0.2, colorscheme: lcs } } : repStyle(lig, lcs, 'ligand'));
        }
      }
    }
    // residue labels (UniProt numbers in chain A): on the first shown object that has the residue,
    // or on every shown object
    const L = this.labels;
    if (L && L.residues.length) {
      const keys = [...this.models.keys()].filter((k) => this.visible.has(k));
      const multi = L.all && keys.length > 1;
      const done = new Set();
      let count = 0; const MAX = 400;   // 3Dmol labels are canvas sprites; thousands get slow
      this.labelsCut = false;
      const style = { fontSize: multi ? 10 : 11, fontColor: this.dark ? '#ffffff' : '#0F2F44', backgroundColor: this.dark ? '#0F2F44' : '#ffffff', backgroundOpacity: 0.7, borderThickness: 0, inFront: true, showBackground: true };
      for (const key of keys) {
        if (this.labelsCut) break;
        const m = this.models.get(key);
        for (const a of m.selectedAtoms({ chain: 'A', resi: L.residues, atom: 'CA' })) {
          if (!L.all && done.has(a.resi)) continue;
          if (++count > MAX) { this.labelsCut = true; break; }
          done.add(a.resi);
          v.addLabel(`${a.resn}${a.resi}${multi ? ' ' + key : ''}`, { position: { x: a.x, y: a.y, z: a.z }, ...style });
        }
      }
    }
    if (zoom || this._firstZoom) { this.zoom(); this._firstZoom = false; }
    v.render();
  }

  zoom() {
    const ms = [...this.models].filter(([k]) => this.visible.has(k)).map(([, m]) => m);
    if (!ms.length) return;
    if (this.mode.kind === 'pocket') this.v.zoomTo({ model: ms, chain: 'A', resi: this.mode.residues });
    else this.v.zoomTo({ model: ms });
  }

  resize() { this.v.resize(); this.v.render(); }
  png() { return this.v.pngURI(); }
}
