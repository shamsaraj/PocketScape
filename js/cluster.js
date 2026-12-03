// Average-linkage (UPGMA) hierarchical clustering with the nearest-neighbour-chain
// algorithm (O(n^2) time), tree cutting, leaf order, medoids and classical MDS.
// Shared by the worker and the page.

// D: Float32Array/Float64Array n*n symmetric distance matrix (no NaN).
// Returns merges: [{a, b, h, size}] where a,b are node ids (leaves 0..n-1, internal n+k).
export function upgma(D, n) {
  if (n < 2) return [];
  const d = Float64Array.from(D);
  const size = new Int32Array(n).fill(1);
  const active = new Uint8Array(n).fill(1);
  const node = new Int32Array(n); for (let i = 0; i < n; i++) node[i] = i;
  const merges = [];
  let remaining = n;
  const chain = [];
  while (remaining > 1) {
    if (!chain.length) { for (let i = 0; i < n; i++) if (active[i]) { chain.push(i); break; } }
    for (;;) {
      const a = chain[chain.length - 1];
      const prev = chain.length > 1 ? chain[chain.length - 2] : -1;
      let b = -1, best = Infinity;
      if (prev >= 0) { b = prev; best = d[a * n + prev]; }
      for (let k = 0; k < n; k++) {
        if (!active[k] || k === a) continue;
        const v = d[a * n + k];
        if (v < best) { best = v; b = k; }
      }
      if (b === prev) {
        chain.pop(); chain.pop();
        // merge a and b into slot a
        const sa = size[a], sb = size[b];
        merges.push({ a: node[a], b: node[b], h: best, size: sa + sb });
        for (let k = 0; k < n; k++) {
          if (!active[k] || k === a || k === b) continue;
          const v = (sa * d[a * n + k] + sb * d[b * n + k]) / (sa + sb);
          d[a * n + k] = v; d[k * n + a] = v;
        }
        active[b] = 0; size[a] = sa + sb; node[a] = n + merges.length - 1; remaining--;
        break;
      }
      chain.push(b);
    }
  }
  return merges;
}

// Cut tree at height t: returns labels Int32Array(n) with clusters numbered 0.. by size (desc).
export function cutTree(merges, n, t) {
  const parent = new Int32Array(n); for (let i = 0; i < n; i++) parent[i] = i;
  const find = (x) => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
  const rep = new Int32Array(n + merges.length); for (let i = 0; i < n; i++) rep[i] = i;
  merges.forEach((m, k) => {
    rep[n + k] = rep[m.a];
    if (m.h <= t) { const ra = find(rep[m.a]), rb = find(rep[m.b]); if (ra !== rb) parent[rb] = ra; }
  });
  const groups = new Map();
  for (let i = 0; i < n; i++) { const r = find(i); if (!groups.has(r)) groups.set(r, []); groups.get(r).push(i); }
  const sorted = [...groups.values()].sort((x, y) => y.length - x.length || x[0] - y[0]);
  const labels = new Int32Array(n);
  sorted.forEach((g, ci) => g.forEach((i) => { labels[i] = ci; }));
  return { labels, k: sorted.length };
}

// Leaf order from the dendrogram (DFS from the root).
export function leafOrder(merges, n) {
  if (n === 1) return [0];
  if (!merges.length) return [...Array(n).keys()];
  const out = [];
  const stack = [n + merges.length - 1];
  while (stack.length) {
    const x = stack.pop();
    if (x < n) { out.push(x); continue; }
    const m = merges[x - n];
    stack.push(m.b, m.a);
  }
  return out;
}

export function medoids(D, n, labels, k) {
  const best = new Array(k).fill(-1), bestS = new Array(k).fill(Infinity);
  const members = Array.from({ length: k }, () => []);
  for (let i = 0; i < n; i++) members[labels[i]].push(i);
  members.forEach((mem, c) => {
    for (const i of mem) {
      let s = 0; for (const j of mem) s += D[i * n + j];
      if (s < bestS[c]) { bestS[c] = s; best[c] = i; }
    }
  });
  return best;
}

// Classical MDS to 2D. Returns Float32Array(2n).
export function mds2(D, n) {
  const out = new Float32Array(2 * n);
  if (n < 3) { for (let i = 0; i < n; i++) out[2 * i] = i; return out; }
  const B = new Float64Array(n * n);
  const rowMean = new Float64Array(n); let all = 0;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const v = D[i * n + j] ** 2; B[i * n + j] = v; rowMean[i] += v / n; }
  for (let i = 0; i < n; i++) all += rowMean[i] / n;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) B[i * n + j] = -0.5 * (B[i * n + j] - rowMean[i] - rowMean[j] + all);
  const vecs = [];
  for (let comp = 0; comp < 2; comp++) {
    let v = new Float64Array(n); for (let i = 0; i < n; i++) v[i] = Math.sin(i * 12.9898 + comp * 78.233) + 0.1;
    let lambda = 0;
    for (let it = 0; it < 200; it++) {
      const w = new Float64Array(n);
      for (let i = 0; i < n; i++) { let s = 0; const r = i * n; for (let j = 0; j < n; j++) s += B[r + j] * v[j]; w[i] = s; }
      for (const u of vecs) { let dot = 0; for (let i = 0; i < n; i++) dot += w[i] * u.v[i]; for (let i = 0; i < n; i++) w[i] -= dot * u.v[i]; }
      let norm = 0; for (let i = 0; i < n; i++) norm += w[i] * w[i]; norm = Math.sqrt(norm);
      if (norm < 1e-12) break;
      let diff = 0; for (let i = 0; i < n; i++) { const nv = w[i] / norm; diff += Math.abs(nv - v[i]); v[i] = nv; }
      lambda = norm;
      if (diff < 1e-7) break;
    }
    vecs.push({ v, lambda });
  }
  for (let i = 0; i < n; i++) {
    out[2 * i] = vecs[0].v[i] * Math.sqrt(Math.max(0, vecs[0].lambda));
    out[2 * i + 1] = vecs[1].v[i] * Math.sqrt(Math.max(0, vecs[1].lambda));
  }
  return out;
}

// Replace NaN (non-comparable pairs) with a large value so they end up in separate clusters.
export function fillMissing(D, n) {
  let max = 0; for (let i = 0; i < D.length; i++) if (D[i] === D[i] && D[i] > max) max = D[i];
  const fill = Math.max(max * 1.5, 10);
  let missing = 0;
  for (let i = 0; i < D.length; i++) if (D[i] !== D[i]) { D[i] = fill; missing++; }
  for (let i = 0; i < n; i++) D[i * n + i] = 0;
  return missing;
}
