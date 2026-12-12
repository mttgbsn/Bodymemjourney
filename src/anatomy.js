/* Procedural human anatomy: returns plain buffers (pos/nor/idx) per part. */
import { ell, cone, chain, plane, slab, mirror, both, makeField, polygonize } from './sdf.js';

/* ---------- tubes ---------- */
function crSample(pts, per = 8) {
  if (pts.length < 2) return pts.slice();
  const P = [pts[0], ...pts, pts[pts.length - 1]], out = [];
  for (let i = 1; i < P.length - 2; i++) {
    const p0 = P[i - 1], p1 = P[i], p2 = P[i + 1], p3 = P[i + 2];
    for (let s = 0; s < per; s++) {
      const t = s / per, t2 = t * t, t3 = t2 * t;
      out.push([0, 1, 2].map(k => 0.5 * (2 * p1[k] + (-p0[k] + p2[k]) * t + (2 * p0[k] - 5 * p1[k] + 4 * p2[k] - p3[k]) * t2 + (-p0[k] + 3 * p1[k] - 3 * p2[k] + p3[k]) * t3)));
    }
  }
  out.push(pts[pts.length - 1].slice());
  return out;
}
const sub3 = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add3 = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul3 = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const len3 = a => Math.hypot(a[0], a[1], a[2]);
const nrm3 = a => { const l = len3(a) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
const mx = p => [-p[0], p[1], p[2]];

function tube(ctrl, r, o = {}) {
  const dense = crSample(ctrl, o.per ?? 10);
  // arc-length resample
  const cum = [0];
  for (let i = 1; i < dense.length; i++) cum.push(cum[i - 1] + len3(sub3(dense[i], dense[i - 1])));
  const L = cum[cum.length - 1];
  const rmax = typeof r === 'number' ? r : Array.isArray(r) ? Math.max(...r) : 0.01;
  const ds = o.ds ?? Math.max(0.0015, Math.min(0.006, rmax * 1.2));
  const n = Math.max(2, Math.ceil(L / ds) + 1), pts = [];
  let j = 0;
  for (let i = 0; i < n; i++) {
    const s = (L * i) / (n - 1);
    while (j < cum.length - 2 && cum[j + 1] < s) j++;
    const t = (s - cum[j]) / ((cum[j + 1] - cum[j]) || 1);
    pts.push(lerp(dense[j], dense[j + 1], t));
  }
  const rf = typeof r === 'function' ? r : Array.isArray(r) ? (u => r[0] + (r[1] - r[0]) * u) : (() => r);
  const RS = o.rs ?? Math.max(6, Math.min(16, Math.round(rmax * 900)));
  const pos = [], nor = [], idx = [];
  let T = nrm3(sub3(pts[1], pts[0]));
  let N = nrm3(cross(T, Math.abs(T[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0]));
  for (let i = 0; i < n; i++) {
    const Tn = nrm3(sub3(pts[Math.min(n - 1, i + 1)], pts[Math.max(0, i - 1)]));
    // parallel transport
    const ax = cross(T, Tn), sa = len3(ax);
    if (sa > 1e-6) {
      const a = nrm3(ax), ang = Math.asin(Math.min(1, sa)), c = Math.cos(ang), s = Math.sin(ang);
      N = add3(add3(mul3(N, c), mul3(cross(a, N), s)), mul3(a, dot(a, N) * (1 - c)));
    }
    T = Tn;
    N = nrm3(sub3(N, mul3(T, dot(N, T))));
    const B = cross(T, N), u = i / (n - 1), rr = rf(u, u * L);
    for (let k = 0; k < RS; k++) {
      const th = (k / RS) * Math.PI * 2, cs = Math.cos(th), sn = Math.sin(th);
      const d = [N[0] * cs + B[0] * sn, N[1] * cs + B[1] * sn, N[2] * cs + B[2] * sn];
      pos.push(pts[i][0] + d[0] * rr, pts[i][1] + d[1] * rr, pts[i][2] + d[2] * rr);
      nor.push(...d);
    }
  }
  for (let i = 0; i < n - 1; i++) for (let k = 0; k < RS; k++) {
    const a = i * RS + k, b = i * RS + ((k + 1) % RS), c = (i + 1) * RS + k, d = (i + 1) * RS + ((k + 1) % RS);
    idx.push(a, c, b, b, c, d);
  }
  if (o.caps !== false) {
    for (const [end, sign] of [[0, -1], [n - 1, 1]]) {
      const Tc = nrm3(sub3(pts[Math.min(n - 1, end + (sign < 0 ? 1 : 0))], pts[Math.max(0, end - (sign > 0 ? 1 : 0))]));
      const ci = pos.length / 3; pos.push(...pts[end]); nor.push(...mul3(Tc, sign));
      for (let k = 0; k < RS; k++) {
        const a = end * RS + k, b = end * RS + ((k + 1) % RS);
        if (sign > 0) idx.push(ci, a, b); else idx.push(ci, b, a);
      }
    }
  }
  return { pos: new Float32Array(pos), nor: new Float32Array(nor), idx: pos.length / 3 > 65535 ? new Uint32Array(idx) : new Uint16Array(idx) };
}

function merge(geos) {
  let nv = 0, ni = 0;
  geos.forEach(g => { nv += g.pos.length / 3; ni += g.idx.length; });
  const pos = new Float32Array(nv * 3), nor = new Float32Array(nv * 3), idx = nv > 65535 ? new Uint32Array(ni) : new Uint16Array(ni);
  let ov = 0, oi = 0;
  for (const g of geos) {
    pos.set(g.pos, ov * 3); nor.set(g.nor, ov * 3);
    for (let i = 0; i < g.idx.length; i++) idx[oi + i] = g.idx[i] + ov;
    ov += g.pos.length / 3; oi += g.idx.length;
  }
  return { pos, nor, idx };
}

/* ---------- landmarks (body's LEFT side = +x; mirrored for right) ---------- */
const SJ = [0.172, 1.455, -0.012], EJ = [0.203, 1.168, -0.028], WJ = [0.222, 0.918, 0.0];
const HJ = [0.085, 0.915, 0.0], KJ = [0.096, 0.5, 0.004], AJ = [0.101, 0.085, -0.014];

// finger centerlines (left hand; palm faces -x)
const FINGERS = (() => {
  const zs = [0.031, 0.011, -0.009, -0.027], lens = [[0.040, 0.025, 0.020], [0.045, 0.028, 0.021], [0.042, 0.027, 0.020], [0.033, 0.020, 0.018]];
  const spread = [0.12, 0.03, -0.06, -0.15], rad = [0.0088, 0.0092, 0.0086, 0.0076];
  return zs.map((z, f) => {
    const pts = [[0.229, 0.829, z]];
    let a = 0.06;
    for (let s = 0; s < 3; s++) {
      const d = nrm3([-Math.sin(a), -Math.cos(a), spread[f] * 0.5]);
      pts.push(add3(pts[pts.length - 1], mul3(d, lens[f][s])));
      a += 0.2;
    }
    return { pts, r: rad[f], mcpBase: [0.228, 0.893, z * 0.55] };
  });
})();
const THUMB = [[0.224, 0.897, 0.024], [0.221, 0.866, 0.048], [0.218, 0.842, 0.061], [0.216, 0.822, 0.068]];
// toes (left foot; medial = smaller x)
const TOES = [0.083, 0.101, 0.114, 0.125, 0.135].map((x, i) => {
  const tip = [x, 0.014, [0.172, 0.165, 0.155, 0.145, 0.132][i]], L = [0.052, 0.04, 0.036, 0.031, 0.026][i];
  return { tip, base: [x - (i === 0 ? 0.002 : 0), 0.02, tip[2] - L], r: [0.0118, 0.0078, 0.0073, 0.0068, 0.0062][i], mt: [x * 0.92 + 0.008, 0.036, 0.02] };
});

/* ---------- spine ---------- */
const SPINE_ZC = [[0.93, -0.075], [0.985, -0.048], [1.06, -0.038], [1.13, -0.045], [1.25, -0.062], [1.33, -0.066], [1.42, -0.06], [1.5, -0.047], [1.56, -0.036], [1.63, -0.032]];
function spineZ(y) {
  if (y <= SPINE_ZC[0][0]) return SPINE_ZC[0][1];
  for (let i = 1; i < SPINE_ZC.length; i++) if (y <= SPINE_ZC[i][0]) {
    const [y0, z0] = SPINE_ZC[i - 1], [y1, z1] = SPINE_ZC[i], t = (y - y0) / (y1 - y0), s = t * t * (3 - 2 * t);
    return z0 + (z1 - z0) * s;
  }
  return SPINE_ZC[SPINE_ZC.length - 1][1];
}
const VERTS = (() => {
  const out = []; let y = 0.985;
  for (let i = 0; i < 5; i++) { out.push({ y, kind: 'L', n: 5 - i }); y += 0.036; }
  for (let i = 0; i < 12; i++) { out.push({ y, kind: 'T', n: 12 - i }); y += 0.0265; }
  for (let i = 0; i < 7; i++) { out.push({ y, kind: 'C', n: 7 - i }); y += 0.0172; }
  return out;
})();

/* ===================================================================== */
export function buildAnatomy(sex = 'M', progress = () => {}) {
  const parts = [];
  const F = sex === 'F';
  const push = (name, geo, mat, region = null, layer = 'internal') => parts.push({ name, mat, region, layer, ...geo });
  const sdf = (prims, h, opts) => polygonize(makeField(prims, opts), h, opts);

  /* ---------------- SKIN ---------------- */
  const central = [
    ell([0, 1.700, -0.012], [0.073, 0.086, 0.094], null, 0.03),
    ell([0, 1.712, 0.030], [0.066, 0.062, 0.062], null, 0.03),
    ell([0, 1.638, 0.042], [0.045, 0.054, 0.05], null, 0.03),
    ell([0, 1.594, 0.062], [0.022, 0.02, 0.02], null, 0.02),
    ell([0, 1.690, 0.077], [0.050, 0.010, 0.012], null, 0.015),
    cone([0, 1.690, 0.083], [0, 1.655, 0.100], 0.0072, 0.0105, 0.012),
    ell([0, 1.652, 0.101], [0.0115, 0.0105, 0.012], null, 0.01),
    ell([0, 1.6245, 0.084], [0.020, 0.0062, 0.0095], null, 0.01),
    ell([0, 1.6125, 0.082], [0.0175, 0.0062, 0.009], null, 0.01),
    ell([0, 1.6185, 0.093], [0.0155, 0.0008, 0.0095], null, 0.003, 's'),
    cone([0, 1.505, -0.010], [0, 1.625, -0.012], 0.054, 0.047, 0.03),
    ell([0, 1.565, 0.037], [0.011, 0.014, 0.011], null, 0.012),
    ell([0, 1.330, -0.005], [0.140, 0.170, 0.098], null, 0.05),
    ell([0, 1.425, -0.005], [F ? 0.14 : 0.150, 0.065, 0.085], null, 0.05),
    ell([0, 1.140, 0.005], [F ? 0.115 : 0.125, 0.125, 0.09], null, 0.06),
    ell([0, 0.975, -0.005], [F ? 0.158 : 0.145, 0.085, 0.098], null, 0.05),
    ell([0, 0.875, 0.005], [0.05, 0.05, 0.06], null, 0.04),
    ell([0, 1.055, 0.093], [0.0055, 0.008, 0.012], null, 0.006, 's'),
    plane([0, 0, 0], [0, -1, 0], 0.004)
  ];
  const lerpA = (t, off = [0, 0, 0]) => add3(lerp(SJ, EJ, t), off), lerpF = (t, off = [0, 0, 0]) => add3(lerp(EJ, WJ, t), off);
  const lerpT = (t, off = [0, 0, 0]) => add3(lerp(HJ, KJ, t), off), lerpS = (t, off = [0, 0, 0]) => add3(lerp(KJ, AJ, t), off);
  const side = [
    ell([0.031, 1.672, 0.081], [0.016, 0.0095, 0.013], null, 0.012, 's'),
    ell([0.04, 1.663, 0.057], [0.015, 0.011, 0.014], null, 0.018),
    cone([0.05, 1.655, -0.008], [0.026, 1.6, 0.058], 0.013, 0.01, 0.022),
    ell([0.0105, 1.649, 0.094], [0.0075, 0.0065, 0.008], null, 0.008),
    ell([0.0098, 1.6445, 0.098], [0.003, 0.0022, 0.004], null, 0.002, 's'),
    ell([0.075, 1.664, -0.006], [0.0075, 0.026, 0.016], [0, 0.25, 0], 0.008),
    ell([0.0815, 1.664, -0.004], [0.0028, 0.016, 0.0095], [0, 0.25, 0], 0.004, 's'),
    cone([0.034, 1.625, -0.012], [0.012, 1.518, 0.048], 0.014, 0.012, 0.02),
    cone([0.022, 1.56, -0.045], [0.14, 1.475, -0.035], 0.02, 0.016, 0.04),
    ell([0.186, 1.438, -0.006], [0.046, 0.075, 0.052], [0, 0, 0.12], 0.05),
    cone([0.022, 1.47, 0.062], [0.15, 1.485, 0.006], 0.008, 0.008, 0.03),
    ell([0.105, 1.462, -0.02], [0.075, 0.03, 0.062], [0, 0, -0.32], 0.04),
    ell([0.073, 1.368, 0.068], [0.076, 0.052, 0.034], [0, 0, 0.12], 0.03),
    ell([0.118, 1.285, -0.035], [0.05, 0.11, 0.065], null, 0.04),
    ell([0.088, 1.385, -0.085], [0.05, 0.062, 0.02], [0, 0, -0.2], 0.03),
    cone([0.028, 0.99, -0.07], [0.028, 1.34, -0.082], 0.02, 0.018, 0.045),
    ell([0.108, 1.10, 0.012], [0.036, 0.09, 0.064], null, 0.05),
    ell([F ? 0.078 : 0.07, 0.925, -0.062], [F ? 0.082 : 0.074, 0.085, 0.068], null, 0.04),
    // arm
    cone([0.19, 1.44, -0.01], EJ, 0.044, 0.033, 0.03),
    ell(lerpA(0.45, [0, 0, 0.022]), [0.028, 0.075, 0.028], null, 0.025),
    ell(lerpA(0.42, [0.002, 0, -0.028]), [0.031, 0.085, 0.03], null, 0.025),
    ell(add3(EJ, [0, 0, -0.012]), [0.028, 0.024, 0.028], null, 0.02),
    cone(EJ, WJ, 0.035, 0.022, 0.025),
    ell(lerpF(0.25, [0.006, 0, 0.01]), [0.034, 0.065, 0.031], null, 0.03),
    ell(lerpF(0.3, [-0.004, 0, -0.012]), [0.028, 0.06, 0.026], null, 0.03),
    ell(WJ, [0.0185, 0.015, 0.026], null, 0.015),
    // hand
    ell([0.228, 0.868, 0.004], [0.0125, 0.042, 0.037], null, 0.014),
    ell([0.222, 0.878, 0.032], [0.013, 0.024, 0.015], null, 0.014),
    ...FINGERS.flatMap(fg => chain(fg.pts, [fg.r * 1.05, fg.r * 0.95, fg.r * 0.85, fg.r * 0.72], 0.004)),
    ...chain(THUMB, [0.0125, 0.0105, 0.0095, 0.0078], 0.006),
    // leg
    cone([0.088, 0.9, 0.0], KJ, 0.082, 0.05, 0.04),
    ell(lerpT(0.42, [0.006, 0, 0.038]), [0.056, 0.15, 0.045], null, 0.04),
    ell([0.072, 0.565, 0.03], [0.032, 0.05, 0.03], null, 0.03),
    ell(lerpT(0.45, [0, 0, -0.033]), [0.05, 0.15, 0.045], null, 0.04),
    ell([0.048, 0.79, 0.005], [0.04, 0.1, 0.05], null, 0.04),
    ell(add3(KJ, [0, 0, 0.043]), [0.022, 0.026, 0.014], null, 0.02),
    ell(KJ, [0.044, 0.04, 0.043], null, 0.03),
    cone(KJ, AJ, 0.044, 0.025, 0.03),
    ell([0.1, 0.355, -0.03], [0.042, 0.095, 0.04], null, 0.04),
    ell([0.083, 0.375, -0.022], [0.03, 0.07, 0.035], null, 0.035),
    ell([0.12, 0.083, -0.016], [0.011, 0.014, 0.014], null, 0.012),
    ell([0.081, 0.09, -0.01], [0.011, 0.014, 0.014], null, 0.012),
    // foot
    ell([0.1, 0.038, -0.042], [0.029, 0.034, 0.033], null, 0.02),
    ell([0.102, 0.034, 0.038], [0.037, 0.026, 0.072], [-0.1, 0, 0], 0.025),
    ell([0.108, 0.02, 0.1], [0.043, 0.018, 0.03], null, 0.02),
    ...TOES.flatMap(t => [cone(t.base, t.tip, t.r, t.r * 0.85, 0.006)])
  ];
  if (F) side.push(ell([0.075, 1.33, 0.085], [0.056, 0.052, 0.045], [0, 0, 0.1], 0.03));
  progress('Sculpting skin');
  push('skin', sdf([...central, ...both(side)], 0.0036, { margin: 0.03, bin: 0.04 }), 'skin', null, 'skin');

  /* ---------------- SKULL ---------------- */
  progress('Building skeleton');
  const teeth = (y, zc, r0) => { const t = []; for (let i = -7; i <= 7; i++) { const a = i * 0.2; t.push(ell([Math.sin(a) * r0, y, zc + Math.cos(a) * r0 * 1.1], [0.0034 + (Math.abs(i) > 4 ? 0.0012 : 0), 0.005, 0.0032], [0, a, 0], 0.001)); } return t; };
  const skullSide = [
    ell([0.045, 1.66, 0.045], [0.016, 0.011, 0.017], null, 0.01),
    cone([0.05, 1.655, 0.035], [0.064, 1.657, -0.012], 0.0045, 0.004, 0.006),
    ell([0.031, 1.672, 0.072], [0.0175, 0.0155, 0.025], null, 0.006, 's'),
    ell([0.058, 1.645, -0.015], [0.009, 0.014, 0.01], null, 0.008) // mastoid
  ];
  const skull = [
    ell([0, 1.700, -0.012], [0.067, 0.080, 0.087], null, 0.02),
    ell([0, 1.645, 0.040], [0.046, 0.044, 0.045], null, 0.02),
    ell([0, 1.627, 0.058], [0.030, 0.012, 0.024], null, 0.012),
    cone([0, 1.688, 0.078], [0, 1.665, 0.088], 0.0055, 0.0038, 0.006),
    ell([0, 1.705, -0.012], [0.0615, 0.0745, 0.0815], null, 0.004, 's'),
    ell([0, 1.649, 0.082], [0.0095, 0.016, 0.016], null, 0.004, 's'),
    ell([0, 1.632, -0.032], [0.013, 0.02, 0.016], null, 0.004, 's'),
    ...both(skullSide),
    ...teeth(1.619, 0.032, 0.026)
  ];
  push('skull', sdf(skull, 0.0026, { margin: 0.02, bin: 0.03 }), 'boneT');
  const mandible = [
    ...both([cone([0.056, 1.655, -0.008], [0.051, 1.6, 0.0], 0.0065, 0.008, 0.006), cone([0.051, 1.6, 0.0], [0.036, 1.59, 0.042], 0.0075, 0.0072, 0.006),
      cone([0.036, 1.59, 0.042], [0.012, 1.587, 0.066], 0.0072, 0.0075, 0.006), ell([0.054, 1.659, -0.006], [0.005, 0.004, 0.006], null, 0.003)]),
    ell([0, 1.585, 0.068], [0.016, 0.011, 0.009], null, 0.008),
    ...teeth(1.609, 0.031, 0.024)
  ];
  push('mandible', sdf(mandible, 0.0025, { margin: 0.02, bin: 0.03 }), 'bone');

  /* ---------------- SPINE ---------------- */
  const vert = v => {
    const z = spineZ(v.y), L = v.kind === 'L', T = v.kind === 'T';
    const r = L ? [0.021, 0.0125, 0.016] : T ? [0.0145 + (12 - v.n) * -0.0004, 0.01, 0.0125] : [0.0115, 0.0068, 0.0095];
    const back = z - r[2];
    const spLen = L ? 0.024 : T ? 0.021 : 0.017, spDrop = L ? 0.004 : T ? 0.016 : 0.006;
    const tw = L ? 0.034 : T ? 0.027 : 0.022;
    const out = [
      ell([0, v.y, z], r, null, 0.002),
      ...both([cone([0.008, v.y, back + 0.003], [0.0, v.y - 0.001, back - 0.011], 0.0032, 0.0032, 0.003)]),
      cone([0, v.y - 0.001, back - 0.011], [0, v.y - spDrop, back - 0.011 - spLen], 0.0045, L ? 0.0045 : 0.003, 0.003),
      ...both([cone([0.006, v.y, back - 0.006], [tw, v.y + (T ? 0.002 : 0), back - (T ? 0.012 : 0.004)], 0.0035, 0.0028, 0.003)])
    ];
    if (v.kind === 'C' && v.n === 1) return [ell([0, v.y, z - 0.004], [0.017, 0.005, 0.012], null, 0.003), ...both([ell([0.02, v.y, z - 0.006], [0.006, 0.006, 0.008], null, 0.003)])];
    return out;
  };
  const groups = { spine_lumbar: [], spine_thoracic: [], spine_cervical: [] };
  VERTS.forEach(v => groups[v.kind === 'L' ? 'spine_lumbar' : v.kind === 'T' ? 'spine_thoracic' : 'spine_cervical'].push(...vert(v)));
  // sacrum + coccyx
  groups.spine_lumbar.push(
    ell([0, 0.935, -0.068], [0.042, 0.045, 0.014], [-0.55, 0, 0], 0.006),
    ell([0, 0.955, -0.06], [0.026, 0.012, 0.016], null, 0.006),
    ...chain([[0, 0.9, -0.088], [0, 0.885, -0.085], [0, 0.873, -0.078]], [0.007, 0.005, 0.0035], 0.003));
  for (const [rid, prims] of Object.entries(groups)) push(rid, sdf(prims, 0.0022, { margin: 0.012, bin: 0.025 }), 'bone', rid);
  // discs
  const discs = [];
  for (let i = 0; i < VERTS.length - 1; i++) {
    const a = VERTS[i], b = VERTS[i + 1], y = (a.y + b.y) / 2, z = spineZ(y);
    const r = a.kind === 'L' ? [0.0195, 0.0045, 0.015] : a.kind === 'T' ? [0.0135, 0.003, 0.0118] : [0.0105, 0.0025, 0.009];
    discs.push(ell([0, y, z], r, null, 0.001));
  }
  push('discs', sdf(discs, 0.0018, { margin: 0.008, bin: 0.03 }), 'disc');

  /* ---------------- RIBCAGE ---------------- */
  const thor = VERTS.filter(v => v.kind === 'T').sort((a, b) => b.n - a.n).reverse(); // T1..T12
  const RX = [0.058, 0.082, 0.098, 0.108, 0.116, 0.121, 0.124, 0.125, 0.123, 0.118, 0.108, 0.094];
  const sternY = y => y;
  const ribGeos = [], cartGeos = [];
  const sternum = [
    ell([0, 1.452, 0.078], [0.024, 0.017, 0.006], [0.2, 0, 0], 0.004),
    cone([0, 1.43, 0.082], [0, 1.30, 0.096], 0.013, 0.014, 0.006),
    cone([0, 1.295, 0.097], [0, 1.268, 0.094], 0.007, 0.003, 0.004)
  ];
  const sternEnd = i => [0.012, 1.45 - [0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.12][i], i === 0 ? 0.08 : 0.084 + i * 0.002];
  const ribEnds = [];
  for (let i = 0; i < 12; i++) {
    const v = thor[i], y = v.y, z = spineZ(y), rx = RX[i];
    const drop = [0.035, 0.05, 0.065, 0.08, 0.092, 0.1, 0.105, 0.105, 0.1, 0.09, 0.07, 0.05][i];
    const front = 0.06 + Math.min(i, 6) * 0.004;
    const short = i >= 10;
    const pts = [
      [0.012, y, z - 0.008],
      [0.035, y + 0.004, z - 0.026],
      [rx * 0.7, y - drop * 0.08, z - 0.03],
      [rx, y - drop * 0.3, z + 0.02],
      ...(short ? [[rx * 0.95, y - drop * 0.75, 0.03]] : [[rx * 0.9, y - drop * 0.6, front * 0.6], [rx * 0.62, y - drop * 0.85, front + 0.008], [rx * 0.42, y - drop * 0.95, front + 0.014]])
    ];
    ribGeos.push(tube(pts, i < 2 ? 0.005 : 0.0046, { rs: 8 }));
    ribEnds.push(pts[pts.length - 1]);
  }
  for (let i = 0; i < 10; i++) {
    const s = ribEnds[i];
    const target = i < 7 ? sternEnd(i) : lerp(ribEnds[i - 1], sternEnd(6), 0.35 + (i - 7) * 0.05);
    cartGeos.push(tube([s, lerp(s, target, 0.5).map((c, k) => k === 1 ? c + (i > 4 ? 0.008 : 0.002) : c), target], 0.0036, { rs: 8 }));
  }
  const ribL = merge(ribGeos), cartL = merge(cartGeos);
  const mirrorGeo = g => { const p = g.pos.slice(), n = g.nor.slice(); for (let i = 0; i < p.length; i += 3) { p[i] = -p[i]; n[i] = -n[i]; } const id = g.idx.slice(); for (let i = 0; i < id.length; i += 3) { const t = id[i + 1]; id[i + 1] = id[i + 2]; id[i + 2] = t; } return { pos: p, nor: n, idx: id }; };
  push('ribs', merge([ribL, mirrorGeo(ribL)]), 'bone');
  push('costal cartilage', merge([cartL, mirrorGeo(cartL)]), 'cartilage');
  push('sternum', sdf(sternum, 0.002, { margin: 0.01, bin: 0.03 }), 'bone');

  /* ---------------- LIMB BONES (per side) ---------------- */
  for (const s of [1, -1]) {
    const S = s > 0 ? 'L' : 'R';
    const P = p => s > 0 ? p : mx(p);
    const side = list => s > 0 ? list : list.map(mirror);
    // shoulder: scapula, clavicle, humeral head
    const shoulder = side([
      ell([0.1, 1.39, -0.083], [0.045, 0.062, 0.005], [0.05, -0.45, -0.25], 0.004),
      cone([0.065, 1.43, -0.09], [0.158, 1.478, -0.05], 0.004, 0.006, 0.004),
      ell([0.165, 1.487, -0.022], [0.018, 0.005, 0.02], [0, 0.3, 0], 0.004),
      cone([0.133, 1.462, -0.03], [0.143, 1.456, 0.018], 0.005, 0.004, 0.004),
      ell([0.155, 1.453, -0.017], [0.007, 0.018, 0.014], null, 0.004),
      ell(SJ, [0.023, 0.023, 0.023], null, 0.004),
      ell(add3(SJ, [0.01, 0.012, 0.012]), [0.011, 0.01, 0.01], null, 0.006),
      cone(SJ, lerp(SJ, EJ, 0.2), 0.014, 0.011, 0.006)
    ]);
    const shG = sdf(shoulder, 0.0022, { margin: 0.012, bin: 0.03 });
    const clav = tube([P([0.022, 1.472, 0.072]), P([0.075, 1.486, 0.068]), P([0.122, 1.492, 0.04]), P([0.162, 1.5, -0.008])], 0.0058, { rs: 10 });
    push('shoulder' + S, merge([shG, clav]), 'bone', 'shoulder' + S);
    // elbow & forearm
    push('humerus' + S, tube([lerp(SJ, EJ, 0.18), lerp(SJ, EJ, 0.55), lerp(SJ, EJ, 0.88)].map(P), [0.0108, 0.0105], { rs: 12 }), 'bone', 'bones');
    const elbow = side([
      cone(lerp(SJ, EJ, 0.85), EJ, 0.011, 0.012, 0.006),
      ell(add3(EJ, [0, 0.004, 0.002]), [0.026, 0.01, 0.012], null, 0.006),
      ell(add3(EJ, [0.004, -0.004, 0.006]), [0.014, 0.01, 0.011], null, 0.004),
      ell(add3(EJ, [-0.004, -0.002, -0.016]), [0.008, 0.013, 0.008], null, 0.004),   // olecranon
      cone(add3(EJ, [-0.004, -0.008, -0.01]), lerpF(0.16, [-0.005, 0, -0.008]), 0.008, 0.007, 0.004), // ulna prox
      cone(add3(EJ, [0.008, -0.012, 0.006]), lerpF(0.16, [0.006, 0, 0.006]), 0.0075, 0.006, 0.004)     // radius head
    ]);
    push('elbow' + S, sdf(elbow, 0.002, { margin: 0.01, bin: 0.03 }), 'bone', 'elbow' + S);
    push('forearm' + S, merge([
      tube([lerpF(0.14, [-0.005, 0, -0.008]), lerpF(0.5, [-0.004, 0, -0.01]), lerpF(0.9, [-0.003, 0, -0.012])].map(P), [0.0065, 0.0055], { rs: 10 }),
      tube([lerpF(0.14, [0.006, 0, 0.006]), lerpF(0.5, [0.006, 0, 0.012]), lerpF(0.9, [0.002, 0, 0.012])].map(P), [0.0055, 0.0075], { rs: 10 })
    ]), 'bone', 'bones');
    // wrist & hand
    const hand = side([
      cone(lerpF(0.88, [0.002, 0, 0.012]), add3(WJ, [0.002, 0.004, 0.01]), 0.0075, 0.011, 0.004),
      cone(lerpF(0.88, [-0.003, 0, -0.012]), add3(WJ, [-0.002, 0.006, -0.012]), 0.0058, 0.0065, 0.004),
      ...[[0.004, 0.006], [-0.006, 0.006], [0.012, 0.007], [-0.013, 0.006]].flatMap(([dz, r], i) => [ell([0.226, 0.903 - (i % 2) * 0.004, dz], [0.008, 0.006, r], null, 0.003), ell([0.227, 0.89, dz * 1.2], [0.008, 0.0065, r], null, 0.003)]),
      ...FINGERS.flatMap(fg => [cone(fg.mcpBase, add3(fg.pts[0], [0.001, 0.004, 0]), 0.0042, 0.0048, 0.003),
        ...[0, 1, 2].map(k => cone(lerp(fg.pts[k], fg.pts[k + 1], 0.06), lerp(fg.pts[k], fg.pts[k + 1], 0.92), fg.r * 0.47 * (1 - k * 0.12), fg.r * 0.38 * (1 - k * 0.15), 0.002))]),
      ...[0, 1, 2].map(k => cone(lerp(THUMB[k], THUMB[k + 1], 0.06), lerp(THUMB[k], THUMB[k + 1], 0.92), 0.0055 - k * 0.0005, 0.0045 - k * 0.0006, 0.002))
    ]);
    push('hand' + S, sdf(hand, 0.0016, { margin: 0.008, bin: 0.02 }), 'bone', 'wrist' + S);
    // hip: acetabulum cup + femoral head/neck/trochanter
    const hip = side([
      ell(HJ, [0.024, 0.024, 0.024], null, 0.003),
      cone(HJ, [0.118, 0.882, -0.004], 0.015, 0.015, 0.006),
      ell([0.123, 0.888, -0.01], [0.016, 0.022, 0.017], null, 0.008),
      ell([0.104, 0.858, -0.016], [0.008, 0.009, 0.008], null, 0.006),
      cone([0.118, 0.875, -0.004], [0.115, 0.82, 0.0], 0.015, 0.0135, 0.008)
    ]);
    push('hip' + S, sdf(hip, 0.0022, { margin: 0.012, bin: 0.03 }), 'bone', 'hip' + S);
    push('femur' + S, tube([[0.115, 0.83, 0.0], lerp([0.112, 0.8, 0.003], add3(KJ, [0, 0.06, 0]), 0.5), add3(KJ, [0, 0.05, -0.002])].map(P), [0.0125, 0.0118], { rs: 14 }), 'bone', 'bones');
    const knee = side([
      cone(add3(KJ, [0, 0.065, -0.002]), add3(KJ, [0, 0.025, -0.004]), 0.0125, 0.018, 0.008),
      ell(add3(KJ, [0.019, 0.012, -0.006]), [0.017, 0.019, 0.024], null, 0.008),
      ell(add3(KJ, [-0.019, 0.012, -0.006]), [0.018, 0.019, 0.024], null, 0.008),
      ell(add3(KJ, [0, 0.016, 0.036]), [0.019, 0.022, 0.008], null, 0.002),
      ell(add3(KJ, [0, -0.012, -0.002]), [0.037, 0.01, 0.027], null, 0.004),
      cone(add3(KJ, [0, -0.016, 0]), add3(KJ, [0, -0.06, 0.004]), 0.028, 0.016, 0.01),
      ell(add3(KJ, [0, -0.045, 0.022]), [0.008, 0.012, 0.006], null, 0.006),
      ell(add3(KJ, [0.03, -0.045, -0.016]), [0.008, 0.009, 0.008], null, 0.004)
    ]);
    push('knee' + S, sdf(knee, 0.002, { margin: 0.012, bin: 0.03 }), 'bone', 'knee' + S);
    push('tibia' + S, merge([
      tube([add3(KJ, [0, -0.055, 0.004]), lerp(KJ, AJ, 0.5), add3(AJ, [-0.004, 0.04, 0.004])].map(P), [0.0135, 0.011], { rs: 12 }),
      tube([add3(KJ, [0.03, -0.05, -0.016]), lerp(add3(KJ, [0.03, -0.05, -0.016]), add3(AJ, [0.02, 0.0, -0.006]), 0.5), add3(AJ, [0.02, 0.02, -0.006])].map(P), [0.0055, 0.0048], { rs: 8 })
    ]), 'bone', 'bones');
    const foot = side([
      cone(add3(AJ, [-0.004, 0.04, 0.004]), add3(AJ, [-0.004, 0.01, 0.004]), 0.011, 0.016, 0.006),
      ell(add3(AJ, [-0.019, -0.002, 0.004]), [0.006, 0.013, 0.009], null, 0.006),
      ell(add3(AJ, [0.02, -0.004, -0.004]), [0.0055, 0.014, 0.008], null, 0.005),
      ell(add3(AJ, [0, -0.022, 0.006]), [0.016, 0.012, 0.02], null, 0.004),
      ell([0.1, 0.033, -0.042], [0.016, 0.02, 0.034], [0.3, 0, 0], 0.005),
      ell([0.092, 0.042, 0.012], [0.013, 0.01, 0.012], null, 0.003),
      ell([0.113, 0.03, 0.005], [0.011, 0.01, 0.016], null, 0.003),
      ...[0.085, 0.098, 0.11].map(x => ell([x, 0.04, 0.03], [0.007, 0.009, 0.012], null, 0.002)),
      ...TOES.flatMap((t, i) => [cone(t.mt, add3(t.base, [0, 0.002, 0]), 0.0045 + (i === 0 ? 0.002 : 0), 0.004 + (i === 0 ? 0.002 : 0), 0.002),
        cone(add3(t.base, [0, 0.001, 0.003]), lerp(t.base, t.tip, 0.92), t.r * 0.48, t.r * 0.36, 0.002)])
    ]);
    push('foot' + S, sdf(foot, 0.0018, { margin: 0.008, bin: 0.025 }), 'bone', 'ankle' + S);
  }
  // pelvis (both sides, translucent)
  const pelvisSide = [
    ell([0.088, 1.005, -0.02], [0.058, 0.062, 0.009], [-0.25, -0.95, 0.25], 0.008),
    cone([0.045, 1.0, -0.065], [0.13, 1.045, -0.005], 0.006, 0.0075, 0.008),
    cone([0.13, 1.045, -0.005], [0.118, 1.0, 0.04], 0.0075, 0.006, 0.006),
    cone([0.04, 0.975, -0.065], [0.082, 0.925, -0.008], 0.012, 0.014, 0.01),
    ell([HJ[0] - 0.004, HJ[1], HJ[2]], [0.03, 0.03, 0.03], null, 0.01),
    ell([HJ[0] + 0.004, HJ[1], HJ[2]], [0.0255, 0.0255, 0.0255], null, 0.003, 's'),
    cone([0.078, 0.912, 0.012], [0.012, 0.897, 0.055], 0.0085, 0.0085, 0.008),
    cone([0.076, 0.905, -0.012], [0.062, 0.862, -0.028], 0.012, 0.011, 0.008),
    ell([0.062, 0.86, -0.03], [0.012, 0.012, 0.014], null, 0.006),
    cone([0.058, 0.862, -0.024], [0.018, 0.88, 0.048], 0.006, 0.0065, 0.006),
    ell([0.048, 0.885, 0.018], [0.014, 0.019, 0.017], [0.5, 0, 0.3], 0.004, 's')
  ];
  push('pelvis', sdf(both(pelvisSide), 0.0024, { margin: 0.014, bin: 0.03 }), 'boneT');

  /* ---------------- ORGANS ---------------- */
  progress('Building organs');
  // brain
  const gyri = (x, y, z) => {
    if (z < -0.045 && y < 1.67) { // cerebellum folia
      return 0.0006 * Math.sin(y * 900 + Math.sin(x * 120) * 2);
    }
    if (y < 1.62) return 0;
    const s = Math.sin(x * 175 + Math.sin(y * 95) * 2.2) * Math.sin(y * 165 + Math.sin(z * 85) * 2.2) * Math.sin(z * 150 + Math.sin(x * 90) * 2.2);
    const a = 1 - Math.min(1, Math.abs(s) * 2.2);
    return 0.0024 * a * a * a;
  };
  const brain = [
    ...both([ell([0.0305, 1.703, -0.008], [0.0315, 0.05, 0.077], null, 0.008), ell([0.04, 1.672, 0.012], [0.025, 0.022, 0.035], null, 0.012), ell([0.042, 1.672, -0.04], [0.024, 0.022, 0.03], null, 0.012)]),
    ell([0, 1.655, -0.058], [0.044, 0.02, 0.026], null, 0.006),
    cone([0, 1.67, -0.03], [0, 1.6, -0.03], 0.012, 0.009, 0.008),
    ell([0, 1.664, -0.03], [0.012, 0.008, 0.011], null, 0.006)
  ];
  push('brain', sdf(brain, 0.0016, { margin: 0.01, bin: 0.02, disp: gyri }), 'brain', 'brain');
  // eyes + optic nerves
  const eyes = [], optic = [];
  for (const s of [1, -1]) {
    eyes.push({ c: [s * 0.031, 1.672, 0.0705], r: 0.0118 });
    optic.push(tube([[s * 0.031, 1.672, 0.06], [s * 0.022, 1.668, 0.04], [s * 0.008, 1.664, 0.022], [0, 1.664, 0.015]], 0.0022, { rs: 8 }));
  }
  push('optic nerves', merge(optic), 'nerve');
  // ears (inner): cochlea + canals + ear canal
  const earGeos = [];
  for (const s of [1, -1]) {
    const c0 = [s * 0.046, 1.658, -0.014], spiral = [];
    for (let i = 0; i <= 40; i++) { const t = i / 40, a = t * Math.PI * 5, r = 0.0048 * (1 - t * 0.7); spiral.push([c0[0] + s * t * 0.004, c0[1] + Math.cos(a) * r, c0[2] + Math.sin(a) * r]); }
    earGeos.push(tube(spiral, [0.0016, 0.0009], { rs: 6, per: 2 }));
    const cc = [s * 0.052, 1.668, -0.022];
    const ring = (ax) => { const p = []; for (let i = 0; i <= 24; i++) { const a = (i / 24) * Math.PI * 1.7; const u = Math.cos(a) * 0.0042, v = Math.sin(a) * 0.0042; p.push(ax === 0 ? [cc[0], cc[1] + u, cc[2] + v] : ax === 1 ? [cc[0] + u * s, cc[1], cc[2] + v] : [cc[0] + u * s, cc[1] + v, cc[2]]); } return p; };
    [0, 1, 2].forEach(ax => earGeos.push(tube(ring(ax), 0.0008, { rs: 6, per: 2 })));
    earGeos.push(tube([[s * 0.077, 1.664, -0.004], [s * 0.066, 1.663, -0.008], [s * 0.056, 1.662, -0.012]], [0.0038, 0.003], { rs: 10 }));
  }
  push('inner ear', merge(earGeos), 'cochlea', 'ears');
  // tongue, salivary glands
  push('tongue', sdf([ell([0, 1.627, 0.045], [0.02, 0.009, 0.03], [0.15, 0, 0], 0.01), ell([0, 1.62, 0.02], [0.017, 0.012, 0.018], null, 0.012)], 0.0018, { margin: 0.01, bin: 0.03 }), 'tongue', 'face');
  push('salivary glands', sdf(both([ell([0.058, 1.632, 0.005], [0.01, 0.018, 0.011], [0, 0.3, 0], 0.006), ell([0.03, 1.59, 0.035], [0.009, 0.007, 0.011], null, 0.005)]), 0.002, { margin: 0.01, bin: 0.03 }), 'gland', 'face');
  // larynx & thyroid
  push('larynx', merge([
    sdf([...both([ell([0.011, 1.567, 0.03], [0.012, 0.015, 0.0035], [0, 0.65, 0], 0.003)]), ell([0, 1.587, 0.022], [0.008, 0.01, 0.003], [-0.3, 0, 0], 0.003)], 0.0015, { margin: 0.008, bin: 0.02 }),
    tube((() => { const p = []; for (let i = 0; i <= 24; i++) { const a = (i / 24) * Math.PI * 2; p.push([Math.sin(a) * 0.011, 1.548 + (Math.cos(a) < 0 ? 0.004 : 0) * -Math.cos(a), 0.017 + Math.cos(a) * 0.011]); } return p; })(), 0.0022, { rs: 6, per: 2, caps: false })
  ]), 'larynx', 'throat');
  push('thyroid', sdf([...both([ell([0.0145, 1.533, 0.026], [0.0075, 0.017, 0.0085], [0, 0, -0.15], 0.004)]), cone([-0.012, 1.527, 0.031], [0.012, 1.527, 0.031], 0.004, 0.004, 0.004)], 0.0016, { margin: 0.008, bin: 0.02 }), 'thyroid', 'thyroid');
  // trachea with rings + bronchial tree
  const airway = [tube([[0, 1.54, 0.017], [0, 1.47, 0.005], [0, 1.43, -0.005]], 0.0085, { rs: 14 })];
  for (let y = 1.537; y > 1.435; y -= 0.0055) {
    const z = 0.017 - (1.54 - y) * 0.2, p = [];
    for (let i = 0; i <= 16; i++) { const a = -Math.PI * 0.8 + (i / 16) * Math.PI * 1.6; p.push([Math.sin(a) * 0.0091, y, z + Math.cos(a) * 0.0091]); }
    airway.push(tube(p, 0.0015, { rs: 5, per: 2 }));
  }
  const bronch = (p0, dir, len, r, depth, sgn) => {
    const p1 = add3(p0, mul3(nrm3(dir), len));
    airway.push(tube([p0, lerp(p0, p1, 0.5), p1], [r, r * 0.8], { rs: Math.max(6, Math.round(r * 1400)), per: 3 }));
    if (depth <= 0) return;
    const side = nrm3(cross(dir, [0.3, 0.2, 1])), down = nrm3(dir);
    const d1 = nrm3(add3(down, mul3(side, 0.7))), d2 = nrm3(add3(down, mul3(side, -0.7)));
    const tw = [0.0, 0.5 * sgn, -0.4];
    bronch(p1, add3(d1, mul3(tw, 0.3)), len * 0.78, r * 0.72, depth - 1, sgn);
    bronch(p1, add3(d2, mul3(tw, -0.3)), len * 0.78, r * 0.72, depth - 1, sgn);
  };
  bronch([0, 1.43, -0.005], [0.7, -0.6, -0.05], 0.038, 0.006, 4, 1);
  bronch([0, 1.43, -0.005], [-0.8, -0.45, -0.05], 0.03, 0.0065, 4, -1);
  push('airways', merge(airway), 'airway', 'lungs');
  // lungs with fissures
  for (const s of [1, -1]) {
    const L = s > 0;
    const prims = [
      ell([s * 0.072, 1.335, -0.008], [0.062, 0.128, 0.076], null, 0.02),
      ell([s * 0.06, 1.24, -0.02], [0.065, 0.05, 0.072], null, 0.03),
      { k: 0.012, op: 'i', global: true, d: (x) => 0.021 - x * s }, // medial cut
      ell([s * 0.078, 1.168, 0.0], [0.088, 0.055, 0.095], null, 0.015, 's'),
      ell([0.03, 1.28, 0.055], [0.05, 0.065, 0.05], null, 0.01, 's'),
      slab([0, 1.31, 0], [0, 0.14, 0.2], 0.0009, [-0.2, 1.15, -0.12, 0.2, 1.5, 0.12], 0.0012)
    ];
    if (!L) prims.push({ k: 0.0012, op: 's', bb: [-0.2, 1.3, -0.1, 0, 1.36, 0.12], d: (x, y, z) => Math.max(Math.abs(y - 1.338) - 0.0009, -((y - 1.31) * 0.14 + z * 0.2) / 0.244) });
    const lungDisp = (x, y, z) => 0.0005 * Math.sin(x * 260) * Math.sin(y * 240) * Math.sin(z * 250);
    push('lung' + (L ? 'L' : 'R'), sdf(prims, 0.0024, { margin: 0.015, bin: 0.03, disp: lungDisp }), 'lung', 'lungs');
  }
  // heart + coronaries
  const heart = [
    ell([0.026, 1.284, 0.036], [0.031, 0.046, 0.031], [0, 0, -0.75], 0.012),
    ell([0.003, 1.29, 0.052], [0.03, 0.04, 0.024], [0, 0, -0.6], 0.012),
    ell([-0.022, 1.322, 0.032], [0.022, 0.024, 0.022], null, 0.01),
    ell([0.018, 1.338, 0.002], [0.026, 0.018, 0.019], null, 0.01),
    ell([-0.012, 1.346, 0.052], [0.011, 0.008, 0.01], null, 0.006),
    ell([0.032, 1.344, 0.04], [0.01, 0.008, 0.01], [0, 0, 0.4], 0.006),
    cone([0.0, 1.318, 0.036], [-0.004, 1.385, 0.026], 0.0125, 0.012, 0.008),
    cone([0.006, 1.322, 0.058], [0.012, 1.372, 0.042], 0.0115, 0.011, 0.008),
    cone([-0.022, 1.33, 0.03], [-0.022, 1.392, 0.022], 0.0095, 0.0095, 0.008),
    cone([-0.018, 1.31, 0.02], [-0.02, 1.27, 0.002], 0.01, 0.011, 0.008)
  ];
  const cor = [
    [[0.008, 1.336, 0.062], [0.016, 1.3, 0.074], [0.03, 1.265, 0.07], [0.046, 1.243, 0.05]],
    [[0.01, 1.336, 0.056], [0.038, 1.333, 0.036], [0.052, 1.313, 0.004], [0.046, 1.29, -0.02]],
    [[-0.006, 1.332, 0.057], [-0.026, 1.315, 0.058], [-0.04, 1.29, 0.035], [-0.03, 1.262, 0.006], [0.0, 1.252, -0.008]],
    [[0.03, 1.3, 0.066], [0.045, 1.285, 0.058], [0.056, 1.265, 0.035]],
    [[-0.026, 1.315, 0.058], [-0.012, 1.28, 0.075], [0.008, 1.255, 0.065]]
  ];
  push('heart', sdf(heart, 0.0017, { margin: 0.012, bin: 0.025 }), 'heart', 'heart');
  push('coronary arteries', merge(cor.map((p, i) => tube(p, i < 3 ? 0.0019 : 0.0013, { rs: 6 }))), 'coronary', 'heart');
  // breast tissue
  if (F) push('breast tissue', sdf(both([ell([0.075, 1.335, 0.08], [0.045, 0.042, 0.032], [0, 0, 0.1], 0.02)]), 0.002, { margin: 0.01, bin: 0.03 }), 'gland', 'breast');
  // liver, gallbladder
  const liverDisp = (x, y, z) => 0.0007 * Math.sin(x * 120 + z * 40) * Math.sin(y * 110);
  push('liver', sdf([
    ell([-0.045, 1.192, 0.02], [0.102, 0.06, 0.078], [0, 0, 0.25], 0.02),
    ell([0.035, 1.215, 0.036], [0.052, 0.027, 0.045], [0, 0, -0.18], 0.02),
    ell([-0.015, 1.125, 0.005], [0.085, 0.035, 0.075], null, 0.02, 's'),
    ell([0.0, 1.205, 0.075], [0.004, 0.03, 0.01], null, 0.004, 's')
  ], 0.0022, { margin: 0.012, bin: 0.03, disp: liverDisp }), 'liver', 'liver');
  push('gallbladder', sdf([cone([-0.03, 1.152, 0.045], [-0.037, 1.138, 0.068], 0.0055, 0.0115, 0.006)], 0.0016, { margin: 0.008, bin: 0.03 }), 'gall', 'liver');
  // esophagus, stomach, duodenum
  push('esophagus', tube([[0, 1.565, -0.026], [0.002, 1.47, -0.036], [0.006, 1.38, -0.044], [0.012, 1.3, -0.038], [0.018, 1.25, -0.03], [0.024, 1.228, -0.02]], 0.0062, { rs: 10 }), 'stomach', 'stomach');
  push('stomach', sdf([
    ...chain([[0.024, 1.228, -0.02], [0.046, 1.226, -0.006], [0.07, 1.205, 0.012], [0.082, 1.17, 0.03], [0.07, 1.135, 0.046], [0.04, 1.116, 0.053], [0.012, 1.116, 0.05], [-0.008, 1.126, 0.042]], [0.0075, 0.03, 0.04, 0.041, 0.036, 0.029, 0.021, 0.012], 0.018)
  ], 0.0022, { margin: 0.012, bin: 0.03, disp: (x, y, z) => 0.0005 * Math.sin(y * 300 + x * 80) }), 'stomach', 'stomach');
  push('duodenum', tube([[-0.008, 1.126, 0.042], [-0.028, 1.118, 0.025], [-0.036, 1.09, 0.006], [-0.028, 1.066, -0.002], [0.0, 1.065, -0.006], [0.024, 1.078, -0.008]], 0.0105, { rs: 12 }), 'intestine', 'stomach');
  push('spleen', sdf([ell([0.1, 1.186, -0.045], [0.022, 0.046, 0.03], [0.3, 0, -0.3], 0.01), ell([0.085, 1.19, -0.035], [0.012, 0.02, 0.012], null, 0.004, 's')], 0.002, { margin: 0.01, bin: 0.03 }), 'spleen', 'vessels');
  push('pancreas', sdf(chain([[-0.022, 1.098, 0.01], [0.008, 1.11, 0.0], [0.045, 1.12, -0.01], [0.082, 1.142, -0.03]], [0.017, 0.0115, 0.0105, 0.0075], 0.012), 0.0018, { margin: 0.01, bin: 0.03, disp: (x, y, z) => 0.0011 * Math.sin(x * 320) * Math.sin(y * 300) * Math.sin(z * 310) }), 'pancreas', 'pancreas');
  // kidneys, adrenals, ureters
  const urinary = [];
  for (const s of [1, -1]) {
    const yk = 1.095 - (s < 0 ? 0.012 : 0);
    push('kidney' + (s > 0 ? 'L' : 'R'), sdf([ell([s * 0.063, yk, -0.05], [0.022, 0.044, 0.019], [0, 0, s * 0.2], 0.006), ell([s * 0.043, yk, -0.045], [0.011, 0.015, 0.013], null, 0.006, 's')], 0.0018, { margin: 0.01, bin: 0.03 }), 'kidney', 'kidneys');
    push('adrenal' + (s > 0 ? 'L' : 'R'), sdf([ell([s * 0.054, yk + 0.047, -0.047], [0.014, 0.011, 0.0055], [0, 0, s * 0.55], 0.004)], 0.0016, { margin: 0.008, bin: 0.03 }), 'adrenal', 'kidneys');
    urinary.push(tube([[s * 0.046, yk - 0.004, -0.045], [s * 0.042, 1.03, -0.035], [s * 0.046, 0.97, -0.02], [s * 0.04, 0.93, 0.0], [s * 0.018, 0.92, 0.03]], 0.0022, { rs: 6 }));
  }
  urinary.push(tube([[0, 0.896, 0.045], [0, 0.875, 0.05], [0, 0.86, 0.06]], 0.0025, { rs: 6 }));
  push('ureters', merge(urinary), 'ureter', 'bladder');
  push('bladder', sdf([ell([0, 0.918, 0.045], [0.03, 0.025, 0.027], null, 0.01), ell([0, 0.94, 0.05], [0.018, 0.012, 0.016], null, 0.01)], 0.0018, { margin: 0.01, bin: 0.03 }), 'bladder', 'bladder');
  // reproductive
  if (F) {
    push('uterus & ovaries', merge([
      sdf([ell([0, 0.94, 0.018], [0.022, 0.03, 0.016], [-0.45, 0, 0], 0.01), cone([0, 0.915, 0.0], [0, 0.885, -0.01], 0.009, 0.008, 0.008), ...both([ell([0.046, 0.945, 0.005], [0.01, 0.007, 0.008], null, 0.003)])], 0.0016, { margin: 0.01, bin: 0.03 }),
      tube([[0.016, 0.958, 0.024], [0.03, 0.962, 0.018], [0.045, 0.958, 0.01], [0.052, 0.948, 0.0]], [0.0022, 0.0035], { rs: 6 }),
      tube([[-0.016, 0.958, 0.024], [-0.03, 0.962, 0.018], [-0.045, 0.958, 0.01], [-0.052, 0.948, 0.0]], [0.0022, 0.0035], { rs: 6 })
    ]), 'repro', 'reproductive');
  } else {
    push('prostate', sdf([ell([0, 0.888, 0.036], [0.014, 0.012, 0.012], null, 0.004), ...both([ell([0.017, 0.903, 0.02], [0.012, 0.005, 0.005], [0, 0.3, 0.6], 0.004)])], 0.0016, { margin: 0.008, bin: 0.03 }), 'repro', 'reproductive');
  }
  // small intestine (space-filling coil)
  const si = [];
  const layers = [0.012, 0.033, 0.054];
  let dir = 1;
  layers.forEach((z, li) => {
    const rows = li % 2 === 0 ? [1.07, 1.047, 1.024, 1.001, 0.978] : [0.978, 1.001, 1.024, 1.047, 1.07];
    rows.forEach((y, ri) => {
      for (let k = 0; k <= 10; k++) {
        const t = k / 10, x = dir * (-0.068 + t * 0.136);
        si.push([x, y + 0.008 * Math.sin(t * Math.PI * 5 + ri + li), z + 0.007 * Math.sin(t * Math.PI * 4 + ri * 1.7)]);
      }
      dir *= -1;
    });
  });
  push('small intestine', tube(si, 0.0098, { rs: 12, per: 5 }), 'intestine', 'intestines');
  const colonPts = [[-0.083, 0.965, 0.022], [-0.09, 1.0, 0.02], [-0.092, 1.06, 0.015], [-0.085, 1.1, 0.02], [-0.06, 1.108, 0.05], [-0.02, 1.085, 0.07], [0.02, 1.085, 0.07], [0.065, 1.11, 0.045], [0.093, 1.12, 0.0], [0.097, 1.06, -0.008], [0.095, 0.99, -0.005], [0.075, 0.945, 0.02], [0.04, 0.93, 0.035], [0.02, 0.945, -0.01], [0.004, 0.935, -0.045]];
  const haustra = (u, s) => 0.0155 * (0.84 + 0.22 * Math.abs(Math.sin(Math.PI * s / 0.021)));
  push('colon', merge([
    tube(colonPts, haustra, { rs: 16, ds: 0.0025 }),
    tube([[-0.083, 0.97, 0.022], [-0.083, 0.955, 0.024]], [0.016, 0.012], { rs: 14 }),
    tube([[-0.08, 0.955, 0.026], [-0.076, 0.935, 0.03], [-0.066, 0.925, 0.025], [-0.06, 0.93, 0.015]], [0.0035, 0.003], { rs: 8 }),
    tube([[0.004, 0.935, -0.045], [0.0, 0.905, -0.058], [0.0, 0.875, -0.05], [0.0, 0.86, -0.04]], [0.014, 0.008], { rs: 14 })
  ]), 'colon', 'intestines');

  /* ---------------- VESSELS & NERVES ---------------- */
  progress('Routing vessels and nerves');
  const art = [], vein = [], nerve = [];
  const A = (pts, r) => art.push(tube(pts, r, { rs: Math.max(6, Math.round((Array.isArray(r) ? r[0] : r) * 1500)) }));
  const Vn = (pts, r) => vein.push(tube(pts, r, { rs: Math.max(6, Math.round((Array.isArray(r) ? r[0] : r) * 1500)) }));
  const N = (pts, r) => nerve.push(tube(pts, r, { rs: 6 }));
  // aorta
  A([[-0.004, 1.385, 0.026], [-0.004, 1.418, 0.014], [0.004, 1.428, -0.01], [0.016, 1.405, -0.04], [0.018, 1.36, -0.048], [0.014, 1.25, -0.046], [0.008, 1.14, -0.038], [0.004, 1.04, -0.03], [0.0, 0.985, -0.022]], [0.0122, 0.0092]);
  // arch branches
  A([[-0.004, 1.426, 0.006], [-0.012, 1.46, 0.012], [-0.017, 1.475, 0.014]], 0.0062);
  A([[0.004, 1.43, -0.004], [0.016, 1.48, 0.014], [0.022, 1.52, 0.022], [0.026, 1.585, 0.018]], 0.0045);
  A([[0.012, 1.427, -0.018], [0.03, 1.47, -0.01], [0.06, 1.485, -0.004], [0.11, 1.475, -0.006], [0.15, 1.432, -0.006]], 0.0048);
  A([[-0.017, 1.475, 0.014], [-0.022, 1.52, 0.022], [-0.026, 1.585, 0.018]], 0.0045);
  A([[-0.017, 1.475, 0.014], [-0.03, 1.485, 0.002], [-0.06, 1.487, -0.004], [-0.11, 1.475, -0.006], [-0.15, 1.432, -0.006]], 0.0048);
  for (const s of [1, -1]) {
    const P = p => s > 0 ? p : mx(p);
    // carotids
    A([[0.026, 1.585, 0.018], [0.03, 1.62, 0.005], [0.028, 1.645, -0.012], [0.02, 1.665, -0.015]].map(P), 0.0032);
    A([[0.026, 1.585, 0.018], [0.036, 1.615, 0.03], [0.045, 1.625, 0.05], [0.038, 1.64, 0.075]].map(P), 0.0024);
    A([[0.036, 1.615, 0.03], [0.055, 1.66, 0.02], [0.06, 1.71, 0.01], [0.05, 1.75, 0.02]].map(P), 0.0016);
    // arm
    const ax0 = [0.15, 1.432, -0.006];
    A([ax0, lerpA(0.3, [-0.022, 0, 0.018]), lerpA(0.7, [-0.02, 0, 0.02]), add3(EJ, [-0.01, 0, 0.026])].map(P), [0.0038, 0.0034]);
    A([add3(EJ, [-0.01, 0, 0.026]), lerpF(0.4, [0.004, 0, 0.024]), add3(WJ, [0.0, 0.006, 0.024]), [0.221, 0.88, 0.03], [0.216, 0.866, 0.01]].map(P), [0.0028, 0.0022]);
    A([add3(EJ, [-0.01, 0, 0.026]), lerpF(0.35, [-0.014, 0, 0.0]), add3(WJ, [-0.006, 0.006, -0.018]), [0.219, 0.872, -0.018], [0.216, 0.866, 0.01]].map(P), [0.0028, 0.0022]);
    FINGERS.forEach(fg => A([[0.216, 0.866, fg.pts[0][2] * 0.7], add3(fg.pts[0], [-0.006, 0, 0]), add3(fg.pts[2], [-0.005, 0, 0]), add3(fg.pts[3], [-0.003, 0.004, 0])].map(P), 0.001));
    // abdominal branches
    A([[0.003, 1.075, -0.03], [0.025, 1.09, -0.04], [0.042, 1.09, -0.045]].map(P), 0.0028);
    A([[0.0, 0.985, -0.022], [0.025, 0.96, -0.018], [0.045, 0.94, -0.008]].map(P), 0.0062);
    A([[0.045, 0.94, -0.008], [0.048, 0.93, -0.035], [0.05, 0.91, -0.05]].map(P), 0.0035);
    // leg
    A([[0.045, 0.94, -0.008], [0.072, 0.905, 0.022], [0.082, 0.85, 0.032], lerpT(0.35, [-0.015, 0, 0.03]), lerpT(0.75, [-0.022, 0, 0.0]), add3(KJ, [-0.004, 0.02, -0.03])].map(P), [0.0052, 0.0045]);
    A([[0.082, 0.85, 0.032], lerpT(0.25, [0.01, 0, 0.0]), lerpT(0.5, [0.012, 0, -0.02])].map(P), 0.003);
    A([add3(KJ, [-0.004, 0.02, -0.03]), add3(KJ, [0.0, -0.04, -0.03]), lerpS(0.45, [-0.01, 0, -0.025]), add3(AJ, [-0.016, 0.006, -0.012]), [0.09, 0.02, 0.01], [0.1, 0.014, 0.08]].map(P), [0.0036, 0.0022]);
    A([add3(KJ, [0.0, -0.05, -0.028]), add3(KJ, [0.016, -0.07, 0.008]), lerpS(0.5, [0.012, 0, 0.018]), add3(AJ, [0.0, 0.01, 0.026]), [0.098, 0.05, 0.06], [0.09, 0.03, 0.11]].map(P), [0.0028, 0.0018]);
    // veins
    Vn([[0.0, 1.43, 0.024], [0.03, 1.47, 0.012], [0.04, 1.52, 0.016], [0.042, 1.6, 0.006], [0.036, 1.645, -0.02]].map(P), 0.0045);
    Vn([[0.06, 1.49, 0.01], [0.05, 1.55, 0.035], [0.052, 1.62, 0.04]].map(P), 0.0018);
    Vn([[0.0, 1.43, 0.024], [0.045, 1.477, 0.012], [0.1, 1.468, 0.004], [0.152, 1.425, 0.004]].map(P), 0.0052);
    Vn([[0.152, 1.425, 0.004], lerpA(0.35, [-0.026, 0, 0.004]), add3(EJ, [-0.024, 0, 0.012]), lerpF(0.5, [-0.024, 0, -0.008]), add3(WJ, [-0.012, 0, -0.02]), [0.234, 0.88, -0.022]].map(P), [0.0035, 0.0022]);
    Vn([[0.168, 1.47, 0.03], lerpA(0.3, [0.022, 0, 0.026]), add3(EJ, [0.022, 0, 0.022]), lerpF(0.5, [0.022, 0, 0.02]), add3(WJ, [0.016, 0, 0.02]), [0.238, 0.88, 0.02]].map(P), [0.0022, 0.0018]);
    Vn([[0.0, 0.99, -0.012], [0.03, 0.965, -0.005], [0.06, 0.935, 0.012], [0.075, 0.905, 0.03], [0.074, 0.85, 0.035], lerpT(0.35, [-0.022, 0, 0.022]), lerpT(0.75, [-0.028, 0, -0.006]), add3(KJ, [-0.012, 0.02, -0.036]), add3(KJ, [-0.008, -0.04, -0.036]), lerpS(0.45, [-0.016, 0, -0.032]), add3(AJ, [-0.02, 0.01, -0.018])].map(P), [0.0062, 0.003]);
    Vn([[0.074, 0.87, 0.045], lerpT(0.3, [-0.035, 0, 0.032]), lerpT(0.8, [-0.045, 0, 0.0]), add3(KJ, [-0.042, 0, -0.012]), lerpS(0.5, [-0.03, 0, 0.0]), add3(AJ, [-0.025, 0.012, 0.01]), [0.085, 0.04, 0.05]].map(P), [0.0028, 0.0018]);
    Vn([[0.0, 1.085, -0.012], [0.025, 1.093, -0.035], [0.043, 1.092, -0.043]].map(P), 0.0032);
    // nerves
    N([[0.025, 1.52, -0.045], [0.07, 1.48, -0.022], [0.15, 1.425, -0.012], lerpA(0.3, [-0.026, 0, 0.012]), lerpA(0.75, [-0.024, 0, 0.014]), add3(EJ, [-0.016, 0, 0.022]), lerpF(0.5, [-0.002, 0, 0.012]), add3(WJ, [-0.004, 0.004, 0.008]), [0.218, 0.87, 0.008]].map(P), 0.0018);
    N([[0.15, 1.425, -0.012], lerpA(0.5, [-0.026, 0, -0.008]), add3(EJ, [-0.022, 0, -0.024]), lerpF(0.5, [-0.012, 0, -0.016]), add3(WJ, [-0.006, 0.003, -0.022]), [0.222, 0.86, -0.026]].map(P), 0.0015);
    N([[0.15, 1.425, -0.012], lerpA(0.3, [0.0, 0, -0.03]), lerpA(0.7, [0.022, 0, -0.012]), add3(EJ, [0.022, 0, 0.012]), lerpF(0.5, [0.018, 0, 0.012]), add3(WJ, [0.012, 0, 0.014])].map(P), 0.0015);
    N([[0.035, 0.95, -0.068], [0.062, 0.89, -0.078], [0.088, 0.8, -0.06], lerpT(0.6, [0, 0, -0.04]), add3(KJ, [0, 0.07, -0.034])].map(P), 0.0034);
    N([add3(KJ, [0, 0.07, -0.034]), add3(KJ, [0, -0.02, -0.034]), lerpS(0.4, [-0.004, 0, -0.028]), add3(AJ, [-0.018, 0.01, -0.022]), [0.088, 0.02, 0.02]].map(P), 0.0024);
    N([add3(KJ, [0, 0.07, -0.034]), add3(KJ, [0.026, 0.01, -0.026]), add3(KJ, [0.034, -0.05, 0.0]), lerpS(0.4, [0.02, 0, 0.02]), add3(AJ, [0.008, 0.012, 0.03]), [0.1, 0.04, 0.08]].map(P), 0.002);
    N([[0.04, 1.02, -0.02], [0.062, 0.94, 0.02], [0.078, 0.89, 0.038], lerpT(0.2, [0.0, 0, 0.042])].map(P), 0.002);
    for (let i = 0; i < 12; i++) { const v = thor[i], y = v.y - 0.006, z = spineZ(y); N([[0.012, y, z - 0.014], [0.04, y - 0.003, z - 0.03], [RX[i] * 0.95, y - 0.02, z + 0.018]].map(P), 0.0008); }
  }
  // venae cavae, pulmonary vessels, celiac/SMA, portal
  Vn([[-0.022, 1.392, 0.022], [-0.018, 1.42, 0.02], [0.0, 1.43, 0.024]], 0.0075);
  Vn([[-0.019, 1.27, 0.002], [-0.022, 1.2, -0.022], [-0.022, 1.1, -0.035], [-0.016, 1.03, -0.03], [0.0, 0.99, -0.012]], [0.0095, 0.0075]);
  Vn([[-0.022, 1.21, -0.018], [-0.03, 1.2, 0.0], [-0.035, 1.17, 0.012]], 0.004);
  Vn([[-0.018, 1.165, 0.0], [0.0, 1.12, 0.005], [0.04, 1.135, -0.01], [0.08, 1.16, -0.035]], 0.0045);
  Vn([[0.0, 1.12, 0.005], [0.0, 1.07, 0.02], [0.005, 1.02, 0.035]], 0.0035);
  A([[0.012, 1.372, 0.042], [0.02, 1.39, 0.02], [0.045, 1.385, 0.0], [0.065, 1.37, -0.005]], 0.0065);
  A([[0.012, 1.372, 0.042], [0.0, 1.392, 0.015], [-0.04, 1.385, 0.0], [-0.062, 1.37, -0.005]], 0.0065);
  for (const s of [1, -1]) for (const dy of [0.012, -0.022]) Vn([[s * 0.06, 1.345 + dy, -0.005], [s * 0.035, 1.338 + dy * 0.4, 0.0], [0.018 * (s > 0 ? 1 : 0.2), 1.338, 0.002]], 0.0038);
  A([[0.006, 1.16, -0.034], [0.005, 1.165, -0.012], [-0.01, 1.165, -0.005], [-0.03, 1.165, 0.005]], 0.0028);
  A([[0.005, 1.165, -0.012], [0.04, 1.17, -0.02], [0.08, 1.18, -0.035]], 0.0028);
  A([[0.004, 1.13, -0.034], [0.002, 1.1, 0.0], [0.0, 1.06, 0.025], [-0.005, 1.0, 0.04]], 0.0034);
  for (const [y, dx] of [[1.08, 0.04], [1.05, -0.05], [1.03, 0.05], [1.0, -0.04]]) A([[0.0, y, 0.03], [dx * 0.6, y - 0.01, 0.04], [dx, y - 0.02, 0.045]], 0.0015);
  // spinal cord
  const cord = [[0, 1.63, -0.036]];
  for (let y = 1.6; y >= 1.08; y -= 0.04) { const L = y < 1.13, r = L ? 0.0125 : y < 1.5 ? 0.0115 : 0.0085; cord.push([0, y, spineZ(y) - r - 0.006]); }
  N(cord, [0.0048, 0.0032]);
  push('arteries', merge(art), 'artery', 'vessels');
  push('veins', merge(vein), 'vein', 'vessels');
  push('nerves', merge(nerve), 'nerve');
  return { parts, eyes, anchors: F ? {} : { breast: [0, 1.345, 0.085] } };
}
