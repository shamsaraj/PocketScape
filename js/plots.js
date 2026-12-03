// Canvas plots: coverage track with brush, RMSD heatmap, MDS map.

function setupCanvas(cv) {
  const dpr = window.devicePixelRatio || 1;
  const w = cv.clientWidth, h = cv.clientHeight;
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
  const ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}
const INK = '#ffffff', MUTED = '#9FB9C2', RULE = 'rgba(143,224,213,0.25)';

// ------------------------------------------------------------------ coverage track
export class CoverageTrack {
  constructor(cv, onChange) {
    this.cv = cv; this.onChange = onChange; this.prof = null; this.sel = null; this.drag = null;
    cv.addEventListener('pointerdown', (e) => { if (!this.prof) return; cv.setPointerCapture(e.pointerId); const u = this.xToU(e.offsetX); this.drag = { a: u }; this.sel = { lo: u, hi: u }; this.draw(); });
    cv.addEventListener('pointermove', (e) => {
      if (!this.prof) return;
      const u = this.xToU(e.offsetX);
      if (this.drag) { this.sel = { lo: Math.min(this.drag.a, u), hi: Math.max(this.drag.a, u) }; this.draw(); }
      cv.title = `UniProt ${u}: ${this.prof.counts[u - this.prof.lo] ?? 0} chains`;
    });
    cv.addEventListener('pointerup', () => { if (!this.drag) return; this.drag = null; if (this.sel.hi - this.sel.lo >= 10) this.onChange(this.sel); else this.draw(); });
  }
  set(prof, sel, length) { this.prof = prof; this.sel = sel; this.length = length || prof.hi; this.draw(); }
  xToU(x) { const { w } = { w: this.cv.clientWidth }; const L = this.length || this.prof.hi; return Math.max(1, Math.min(L, Math.round(1 + (x - 4) / (w - 8) * (L - 1)))); }
  uToX(u) { const w = this.cv.clientWidth; const L = this.length || this.prof.hi; return 4 + (u - 1) / Math.max(1, L - 1) * (w - 8); }
  draw() {
    const { ctx, w, h } = setupCanvas(this.cv);
    ctx.clearRect(0, 0, w, h);
    if (!this.prof || !this.prof.counts.length) return;
    const { lo, counts } = this.prof;
    let max = 1; for (const c of counts) max = Math.max(max, c);
    const base = h - 14;
    if (this.sel) { ctx.fillStyle = 'rgba(111,208,198,0.18)'; ctx.fillRect(this.uToX(this.sel.lo), 0, Math.max(2, this.uToX(this.sel.hi) - this.uToX(this.sel.lo)), base); }
    ctx.fillStyle = '#8FE0D5';
    for (let i = 0; i < counts.length; i++) {
      if (!counts[i]) continue;
      const x = this.uToX(lo + i), hh = counts[i] / max * (base - 4);
      ctx.fillRect(x, base - hh, Math.max(1, this.uToX(lo + i + 1) - x), hh);
    }
    ctx.strokeStyle = RULE; ctx.beginPath(); ctx.moveTo(4, base + 0.5); ctx.lineTo(w - 4, base + 0.5); ctx.stroke();
    ctx.fillStyle = MUTED; ctx.font = '10px "Red Hat Text", system-ui, sans-serif'; ctx.textBaseline = 'top';
    const L = this.length || this.prof.hi;
    const step = L > 800 ? 200 : L > 300 ? 100 : 50;
    for (let u = step; u < L; u += step) { const x = this.uToX(u); ctx.fillText(String(u), x - 8, base + 2); }
    if (this.sel) { ctx.strokeStyle = '#6FD0C6'; ctx.lineWidth = 1.5; ctx.strokeRect(this.uToX(this.sel.lo), 0.75, this.uToX(this.sel.hi) - this.uToX(this.sel.lo), base - 1); ctx.lineWidth = 1; }
  }
}

// ------------------------------------------------------------------ color scale
function viridisLike(t) {
  // bright (similar) -> dark (different), in brand hues, for the dark tool theme
  const stops = [[0, [236, 250, 247]], [0.2, [143, 224, 213]], [0.45, [35, 149, 142]], [0.7, [31, 90, 125]], [1, [8, 24, 35]]];
  t = Math.max(0, Math.min(1, t));
  for (let i = 1; i < stops.length; i++) {
    if (t <= stops[i][0]) {
      const [t0, a] = stops[i - 1], [t1, b] = stops[i]; const f = (t - t0) / (t1 - t0);
      return [0, 1, 2].map((k) => Math.round(a[k] + f * (b[k] - a[k])));
    }
  }
  return stops[stops.length - 1][1];
}

// ------------------------------------------------------------------ heatmap
export class Heatmap {
  constructor(cv, { onHover, onClick } = {}) {
    this.cv = cv; this.onHover = onHover; this.onClick = onClick; this.data = null;
    cv.addEventListener('mousemove', (e) => { const p = this.pick(e); if (this.onHover) this.onHover(p, e); });
    cv.addEventListener('mouseleave', () => this.onHover && this.onHover(null));
    cv.addEventListener('click', (e) => { const p = this.pick(e); if (p && this.onClick) this.onClick(p); });
  }
  set(data) { this.data = data; this.draw(); }   // {n, Draw, order, labels, colors[], vmax}
  geom() { const w = this.cv.clientWidth, h = this.cv.clientHeight; const pad = 8; const size = Math.min(w, h) - pad - 2; return { x0: pad, y0: pad, size }; }
  pick(e) {
    if (!this.data) return null;
    const { x0, y0, size } = this.geom(); const n = this.data.n;
    const i = Math.floor((e.offsetY - y0) / size * n), j = Math.floor((e.offsetX - x0) / size * n);
    if (i < 0 || j < 0 || i >= n || j >= n) return null;
    const a = this.data.order[i], b = this.data.order[j];
    return { a, b, v: this.data.Draw[a * n + b] };
  }
  draw() {
    const { ctx, w, h } = setupCanvas(this.cv);
    ctx.clearRect(0, 0, w, h);
    if (!this.data) return;
    const { n, Draw, order, labels, colors, vmax } = this.data;
    const { x0, y0, size } = this.geom();
    const img = ctx.createImageData(n, n);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
      const v = Draw[order[i] * n + order[j]]; const o = 4 * (i * n + j);
      if (v !== v) { img.data[o] = 70; img.data[o + 1] = 90; img.data[o + 2] = 104; }
      else { const c = viridisLike(v / vmax); img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; }
      img.data[o + 3] = 255;
    }
    const off = document.createElement('canvas'); off.width = n; off.height = n; off.getContext('2d').putImageData(img, 0, 0);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(off, x0, y0, size, size);
    // cluster bars (left and top)
    const cell = size / n;
    for (let i = 0; i < n; i++) {
      ctx.fillStyle = colors[labels[order[i]]] || '#999';
      ctx.fillRect(x0 - 6, y0 + i * cell, 4, Math.max(1, cell));
      ctx.fillRect(x0 + i * cell, y0 - 6, Math.max(1, cell), 4);
    }
    ctx.strokeStyle = RULE; ctx.strokeRect(x0 - 0.5, y0 - 0.5, size + 1, size + 1);
  }
}

// ------------------------------------------------------------------ MDS scatter
export class Scatter {
  constructor(cv, { onHover, onClick } = {}) {
    this.cv = cv; this.onHover = onHover; this.onClick = onClick; this.data = null; this.hover = -1;
    cv.addEventListener('mousemove', (e) => { const i = this.pick(e); if (i !== this.hover) { this.hover = i; this.draw(); } if (this.onHover) this.onHover(i >= 0 ? i : null, e); });
    cv.addEventListener('mouseleave', () => { this.hover = -1; this.draw(); this.onHover && this.onHover(null); });
    cv.addEventListener('click', (e) => { const i = this.pick(e); if (i >= 0 && this.onClick) this.onClick(i); });
  }
  set(data) { this.data = data; this.draw(); }  // {n, xy, labels, colors, visible:Set(index), ref}
  proj() {
    const { n, xy } = this.data; const w = this.cv.clientWidth, h = this.cv.clientHeight, pad = 12;
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < n; i++) { x0 = Math.min(x0, xy[2 * i]); x1 = Math.max(x1, xy[2 * i]); y0 = Math.min(y0, xy[2 * i + 1]); y1 = Math.max(y1, xy[2 * i + 1]); }
    const s = Math.min((w - 2 * pad) / Math.max(1e-6, x1 - x0), (h - 2 * pad) / Math.max(1e-6, y1 - y0));
    const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
    return (i) => [w / 2 + (xy[2 * i] - cx) * s, h / 2 - (xy[2 * i + 1] - cy) * s];
  }
  pick(e) {
    if (!this.data) return -1;
    const P = this.proj(); let best = -1, bd = 64;
    for (let i = 0; i < this.data.n; i++) { const [x, y] = P(i); const d = (x - e.offsetX) ** 2 + (y - e.offsetY) ** 2; if (d < bd) { bd = d; best = i; } }
    return best;
  }
  draw() {
    const { ctx, w, h } = setupCanvas(this.cv);
    ctx.clearRect(0, 0, w, h);
    if (!this.data) return;
    const { n, labels, colors, visible, ref } = this.data; const P = this.proj();
    ctx.strokeStyle = RULE; ctx.strokeRect(0.5, 0.5, w - 1, h - 1);
    for (let i = 0; i < n; i++) {
      const [x, y] = P(i);
      ctx.beginPath(); ctx.arc(x, y, visible.has(i) ? 5 : 3.5, 0, 2 * Math.PI);
      ctx.fillStyle = colors[labels[i]] || '#999'; ctx.globalAlpha = visible.has(i) ? 1 : 0.55; ctx.fill(); ctx.globalAlpha = 1;
      if (visible.has(i)) { ctx.strokeStyle = INK; ctx.lineWidth = 1.2; ctx.stroke(); ctx.lineWidth = 1; }
      if (i === ref) { ctx.strokeStyle = INK; ctx.beginPath(); ctx.arc(x, y, 8, 0, 2 * Math.PI); ctx.stroke(); }
      if (i === this.hover) { ctx.strokeStyle = '#8FE0D5'; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(x, y, 7, 0, 2 * Math.PI); ctx.stroke(); ctx.lineWidth = 1; }
    }
  }
}
