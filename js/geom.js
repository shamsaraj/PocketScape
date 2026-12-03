// Optimal superposition (Horn's quaternion method) and RMSD helpers.

// Eigen-decomposition of a symmetric 4x4 matrix (Jacobi). a: Float64Array(16), row-major.
// Returns index of the largest eigenvalue, the eigenvalues and eigenvectors (columns of v).
function jacobi4(a) {
  const v = new Float64Array(16); v[0] = v[5] = v[10] = v[15] = 1;
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) off += a[4 * p + q] * a[4 * p + q];
    if (off < 1e-20) break;
    for (let p = 0; p < 4; p++) {
      for (let q = p + 1; q < 4; q++) {
        const apq = a[4 * p + q];
        if (Math.abs(apq) < 1e-300) continue;
        const app = a[5 * p], aqq = a[5 * q];
        const theta = (aqq - app) / (2 * apq);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < 4; k++) {
          const akp = a[4 * k + p], akq = a[4 * k + q];
          a[4 * k + p] = c * akp - s * akq;
          a[4 * k + q] = s * akp + c * akq;
        }
        for (let k = 0; k < 4; k++) {
          const apk = a[4 * p + k], aqk = a[4 * q + k];
          a[4 * p + k] = c * apk - s * aqk;
          a[4 * q + k] = s * apk + c * aqk;
        }
        for (let k = 0; k < 4; k++) {
          const vkp = v[4 * k + p], vkq = v[4 * k + q];
          v[4 * k + p] = c * vkp - s * vkq;
          v[4 * k + q] = s * vkp + c * vkq;
        }
      }
    }
  }
  let best = 0;
  for (let i = 1; i < 4; i++) if (a[5 * i] > a[5 * best]) best = i;
  return { best, vals: [a[0], a[5], a[10], a[15]], v };
}

function hornMatrix(S) {
  const [Sxx, Sxy, Sxz, Syx, Syy, Syz, Szx, Szy, Szz] = S;
  return Float64Array.of(
    Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx,
    Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz,
    Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy,
    Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz);
}

// Accumulator for paired points (mobile x -> target y), one pass.
export class PairAcc {
  constructor() { this.reset(); }
  reset() { this.n = 0; this.sx = [0, 0, 0]; this.sy = [0, 0, 0]; this.S = new Float64Array(9); this.gx = 0; this.gy = 0; }
  add(x0, x1, x2, y0, y1, y2) {
    this.n++;
    const sx = this.sx, sy = this.sy, S = this.S;
    sx[0] += x0; sx[1] += x1; sx[2] += x2; sy[0] += y0; sy[1] += y1; sy[2] += y2;
    S[0] += x0 * y0; S[1] += x0 * y1; S[2] += x0 * y2;
    S[3] += x1 * y0; S[4] += x1 * y1; S[5] += x1 * y2;
    S[6] += x2 * y0; S[7] += x2 * y1; S[8] += x2 * y2;
    this.gx += x0 * x0 + x1 * x1 + x2 * x2; this.gy += y0 * y0 + y1 * y1 + y2 * y2;
  }
  _centered() {
    const n = this.n, cx = this.sx.map((v) => v / n), cy = this.sy.map((v) => v / n);
    const S = new Float64Array(9);
    for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[3 * a + b] = this.S[3 * a + b] - n * cx[a] * cy[b];
    const gx = this.gx - n * (cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]);
    const gy = this.gy - n * (cy[0] * cy[0] + cy[1] * cy[1] + cy[2] * cy[2]);
    return { S, gx, gy, cx, cy };
  }
  // RMSD after optimal superposition (no rotation returned)
  rmsd() {
    if (this.n < 3) return NaN;
    const { S, gx, gy } = this._centered();
    const { best, vals } = jacobi4(hornMatrix(S));
    return Math.sqrt(Math.max(0, (gx + gy - 2 * vals[best]) / this.n));
  }
  // Full fit: returns {R (row-major 3x3), t, rmsd} with y ~ R x + t
  fit() {
    if (this.n < 3) return null;
    const { S, gx, gy, cx, cy } = this._centered();
    const { best, vals, v } = jacobi4(hornMatrix(S));
    const q0 = v[best], q1 = v[4 + best], q2 = v[8 + best], q3 = v[12 + best];
    const R = [
      q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2),
      2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1),
      2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3];
    const t = [
      cy[0] - (R[0] * cx[0] + R[1] * cx[1] + R[2] * cx[2]),
      cy[1] - (R[3] * cx[0] + R[4] * cx[1] + R[5] * cx[2]),
      cy[2] - (R[6] * cx[0] + R[7] * cx[1] + R[8] * cx[2])];
    return { R, t, rmsd: Math.sqrt(Math.max(0, (gx + gy - 2 * vals[best]) / this.n)) };
  }
}

export function applyT(T, x, y, z, out, o) {
  const R = T.R, t = T.t;
  out[o] = R[0] * x + R[1] * y + R[2] * z + t[0];
  out[o + 1] = R[3] * x + R[4] * y + R[5] * z + t[1];
  out[o + 2] = R[6] * x + R[7] * y + R[8] * z + t[2];
}

export function transformAll(T, xyz) {
  const out = new Float32Array(xyz.length);
  for (let i = 0; i < xyz.length; i += 3) applyT(T, xyz[i], xyz[i + 1], xyz[i + 2], out, i);
  return out;
}

export const IDENTITY = { R: [1, 0, 0, 0, 1, 0, 0, 0, 1], t: [0, 0, 0] };
