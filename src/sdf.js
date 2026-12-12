/* Signed-distance sculpting + narrow-band surface nets (no dependencies). */
const smin = (a, b, k) => { if (k <= 0) return a < b ? a : b; const h = Math.max(k - Math.abs(a - b), 0) / k; return (a < b ? a : b) - h * h * k * 0.25; };
const smax = (a, b, k) => -smin(-a, -b, k);

function rotMat(rx = 0, ry = 0, rz = 0) {
  const cx = Math.cos(rx), sx = Math.sin(rx), cy = Math.cos(ry), sy = Math.sin(ry), cz = Math.cos(rz), sz = Math.sin(rz);
  // R = Rz * Ry * Rx (row-major)
  return [
    cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx,
    sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx,
    -sy,     cy * sx,                cy * cx
  ];
}

// Ellipsoid (approximate bound), optional rotation [rx,ry,rz]
function ell(c, r, rot, k = 0.02, op = 'u') {
  const R = rot ? rotMat(...rot) : null;
  const [cx, cy, cz] = c, [a, b, d] = r, m = Math.max(a, b, d);
  const ia = 1 / a, ib = 1 / b, id = 1 / d, ia2 = ia * ia, ib2 = ib * ib, id2 = id * id;
  return { k, op, bb: [cx - m, cy - m, cz - m, cx + m, cy + m, cz + m], d: (x, y, z) => {
    let px = x - cx, py = y - cy, pz = z - cz;
    if (R) { const qx = R[0] * px + R[3] * py + R[6] * pz, qy = R[1] * px + R[4] * py + R[7] * pz, qz = R[2] * px + R[5] * py + R[8] * pz; px = qx; py = qy; pz = qz; }
    const k0 = Math.sqrt(px * px * ia2 + py * py * ib2 + pz * pz * id2);
    const k1 = Math.sqrt(px * px * ia2 * ia2 + py * py * ib2 * ib2 + pz * pz * id2 * id2);
    return k1 < 1e-12 ? -Math.min(a, b, d) : k0 * (k0 - 1) / k1;
  } };
}

// Round cone from a (radius r1) to b (radius r2)
function cone(a, b, r1, r2 = r1, k = 0.02, op = 'u') {
  const bax = b[0] - a[0], bay = b[1] - a[1], baz = b[2] - a[2];
  const l2 = bax * bax + bay * bay + baz * baz, rr = r1 - r2, a2 = l2 - rr * rr, il2 = 1 / l2, m = Math.max(r1, r2);
  const sr = Math.sign(rr);
  return { k, op, bb: [Math.min(a[0], b[0]) - m, Math.min(a[1], b[1]) - m, Math.min(a[2], b[2]) - m, Math.max(a[0], b[0]) + m, Math.max(a[1], b[1]) + m, Math.max(a[2], b[2]) + m],
    d: (x, y, z) => {
      const pax = x - a[0], pay = y - a[1], paz = z - a[2];
      const yy = pax * bax + pay * bay + paz * baz, zz = yy - l2;
      const qx = pax * l2 - bax * yy, qy = pay * l2 - bay * yy, qz = paz * l2 - baz * yy;
      const x2 = qx * qx + qy * qy + qz * qz, y2 = yy * yy * l2, z2 = zz * zz * l2;
      const kk = sr * rr * rr * x2;
      if (Math.sign(zz) * a2 * z2 > kk) return Math.sqrt(x2 + z2) * il2 - r2;
      if (Math.sign(yy) * a2 * y2 < kk) return Math.sqrt(x2 + y2) * il2 - r1;
      return (Math.sqrt(x2 * a2 * il2) + yy * rr) * il2 - r1;
    } };
}

// Chain of round cones through points with radii
function chain(pts, radii, k = 0.01, op = 'u') {
  const out = [];
  for (let i = 0; i < pts.length - 1; i++) out.push(cone(pts[i], pts[i + 1], radii[i], radii[i + 1], k, op));
  return out;
}

// Half-space keep side where n·(p - p0) <= 0  (use with op 'i')
function plane(p0, n, k = 0.005) {
  const l = Math.hypot(...n), nx = n[0] / l, ny = n[1] / l, nz = n[2] / l;
  return { k, op: 'i', global: true, d: (x, y, z) => (x - p0[0]) * nx + (y - p0[1]) * ny + (z - p0[2]) * nz };
}
// Thin slab around a plane (use as subtraction for fissures)
function slab(p0, n, half, bb, k = 0.001) {
  const l = Math.hypot(...n), nx = n[0] / l, ny = n[1] / l, nz = n[2] / l;
  return { k, op: 's', bb, d: (x, y, z) => Math.abs((x - p0[0]) * nx + (y - p0[1]) * ny + (z - p0[2]) * nz) - half };
}

function mirror(p) {
  const d = p.d;
  return { ...p, bb: p.bb ? [-p.bb[3], p.bb[1], p.bb[2], -p.bb[0], p.bb[4], p.bb[5]] : p.bb, d: (x, y, z) => d(-x, y, z) };
}
const both = list => [...list, ...list.map(mirror)];

function makeField(prims, opts = {}) {
  const U = prims.filter(p => p.op === 'u'), S = prims.filter(p => p.op === 's' && !p.global), I = prims.filter(p => p.op === 'i' && !p.global);
  const G = prims.filter(p => p.global);
  const M = opts.margin ?? 0.03, B = opts.bin ?? 0.04;
  const bb = [Infinity, Infinity, Infinity, -Infinity, -Infinity, -Infinity];
  for (const p of U) for (let i = 0; i < 3; i++) { bb[i] = Math.min(bb[i], p.bb[i]); bb[i + 3] = Math.max(bb[i + 3], p.bb[i + 3]); }
  const o = [bb[0] - M, bb[1] - M, bb[2] - M];
  const nx = Math.ceil((bb[3] - bb[0] + 2 * M) / B) + 1, ny = Math.ceil((bb[4] - bb[1] + 2 * M) / B) + 1, nz = Math.ceil((bb[5] - bb[2] + 2 * M) / B) + 1;
  const bins = new Array(nx * ny * nz);
  const add = (p, list) => {
    const e = M + p.k;
    const i0 = Math.max(0, Math.floor((p.bb[0] - e - o[0]) / B)), i1 = Math.min(nx - 1, Math.floor((p.bb[3] + e - o[0]) / B));
    const j0 = Math.max(0, Math.floor((p.bb[1] - e - o[1]) / B)), j1 = Math.min(ny - 1, Math.floor((p.bb[4] + e - o[1]) / B));
    const k0 = Math.max(0, Math.floor((p.bb[2] - e - o[2]) / B)), k1 = Math.min(nz - 1, Math.floor((p.bb[5] + e - o[2]) / B));
    for (let k = k0; k <= k1; k++) for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
      const id = i + nx * (j + ny * k);
      (bins[id] ??= { u: [], s: [], i: [] })[list].push(p);
    }
  };
  U.forEach(p => add(p, 'u')); S.forEach(p => add(p, 's')); I.forEach(p => add(p, 'i'));
  const disp = opts.disp;
  const f = (x, y, z) => {
    const i = Math.floor((x - o[0]) / B), j = Math.floor((y - o[1]) / B), k = Math.floor((z - o[2]) / B);
    if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return M;
    const bin = bins[i + nx * (j + ny * k)];
    if (!bin || !bin.u.length) return M;
    let d = 1e9;
    for (const p of bin.u) d = smin(d, p.d(x, y, z), p.k);
    if (d > M) return d;
    for (const p of bin.s) d = smax(d, -p.d(x, y, z), p.k);
    for (const p of bin.i) d = smax(d, p.d(x, y, z), p.k);
    for (const p of G) d = p.op === 'i' ? smax(d, p.d(x, y, z), p.k) : smax(d, -p.d(x, y, z), p.k);
    if (disp) d += disp(x, y, z);
    return d;
  };
  f.bb = bb;
  return f;
}

// Narrow-band naive surface nets
function polygonize(f, h, opts = {}) {
  const pad = 2 * h, bb = f.bb;
  const ox = bb[0] - pad, oy = bb[1] - pad, oz = bb[2] - pad;
  const NX = Math.ceil((bb[3] - bb[0] + 2 * pad) / h), NY = Math.ceil((bb[4] - bb[1] + 2 * pad) / h), NZ = Math.ceil((bb[5] - bb[2] + 2 * pad) / h);
  const BS = 8, half = BS * h * 0.5 * Math.sqrt(3);
  const vmap = new Map(), pos = [], cellKeys = [];
  const edges = []; // [cellKey, axis, insideAtStart]
  const V = new Float32Array((BS + 1) ** 3);
  const S1 = BS + 1, S2 = S1 * S1;
  const EDGE = [[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[4,6],[5,7],[0,4],[1,5],[2,6],[3,7]];
  const COR = [[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[0,1,1],[1,1,1]];
  const cv = new Float32Array(8);
  for (let bk = 0; bk < NZ; bk += BS) for (let bj = 0; bj < NY; bj += BS) for (let bi = 0; bi < NX; bi += BS) {
    const cxp = ox + (bi + BS / 2) * h, cyp = oy + (bj + BS / 2) * h, czp = oz + (bk + BS / 2) * h;
    const dc = f(cxp, cyp, czp);
    if (Math.abs(dc) > half * 1.6 + 0.004) continue;
    for (let c = 0; c <= BS; c++) for (let b = 0; b <= BS; b++) for (let a = 0; a <= BS; a++)
      V[a + b * S1 + c * S2] = f(ox + (bi + a) * h, oy + (bj + b) * h, oz + (bk + c) * h);
    for (let c = 0; c < BS; c++) for (let b = 0; b < BS; b++) for (let a = 0; a < BS; a++) {
      const gi = bi + a, gj = bj + b, gk = bk + c;
      if (gi >= NX || gj >= NY || gk >= NZ) continue;
      let mask = 0;
      for (let q = 0; q < 8; q++) { cv[q] = V[(a + COR[q][0]) + (b + COR[q][1]) * S1 + (c + COR[q][2]) * S2]; if (cv[q] < 0) mask |= 1 << q; }
      const key = gi + NX * (gj + NY * gk);
      // edges owned by this cell's min corner (for quads)
      const in0 = cv[0] < 0;
      if (in0 !== (cv[1] < 0)) edges.push(key, 0, in0 ? 1 : 0);
      if (in0 !== (cv[2] < 0)) edges.push(key, 1, in0 ? 1 : 0);
      if (in0 !== (cv[4] < 0)) edges.push(key, 2, in0 ? 1 : 0);
      if (mask === 0 || mask === 255) continue;
      let sx = 0, sy = 0, sz = 0, n = 0;
      for (const [e0, e1] of EDGE) {
        const v0 = cv[e0], v1 = cv[e1];
        if ((v0 < 0) === (v1 < 0)) continue;
        const t = v0 / (v0 - v1);
        sx += COR[e0][0] + t * (COR[e1][0] - COR[e0][0]);
        sy += COR[e0][1] + t * (COR[e1][1] - COR[e0][1]);
        sz += COR[e0][2] + t * (COR[e1][2] - COR[e0][2]);
        n++;
      }
      vmap.set(key, pos.length / 3);
      pos.push(ox + (gi + sx / n) * h, oy + (gj + sy / n) * h, oz + (gk + sz / n) * h);
    }
  }
  // project to surface + normals
  const nv = pos.length / 3, P = new Float32Array(pos), N = new Float32Array(nv * 3), e = h * 0.5;
  for (let v = 0; v < nv; v++) {
    let x = P[v * 3], y = P[v * 3 + 1], z = P[v * 3 + 2];
    for (let it = 0; it < (opts.project ?? 1); it++) {
      const d = f(x, y, z);
      let gx = f(x + e, y, z) - f(x - e, y, z), gy = f(x, y + e, z) - f(x, y - e, z), gz = f(x, y, z + e) - f(x, y, z - e);
      const gl = Math.hypot(gx, gy, gz) || 1; gx /= gl; gy /= gl; gz /= gl;
      const step = Math.max(-h, Math.min(h, d));
      x -= gx * step; y -= gy * step; z -= gz * step;
    }
    let gx = f(x + e, y, z) - f(x - e, y, z), gy = f(x, y + e, z) - f(x, y - e, z), gz = f(x, y, z + e) - f(x, y, z - e);
    const gl = Math.hypot(gx, gy, gz) || 1;
    P[v * 3] = x; P[v * 3 + 1] = y; P[v * 3 + 2] = z;
    N[v * 3] = gx / gl; N[v * 3 + 1] = gy / gl; N[v * 3 + 2] = gz / gl;
  }
  const idx = [];
  const dX = 1, dY = NX, dZ = NX * NY;
  for (let q = 0; q < edges.length; q += 3) {
    const key = edges[q], axis = edges[q + 1];
    let c0, c1, c2, c3;
    if (axis === 0) { c0 = key - dY - dZ; c1 = key - dZ; c2 = key; c3 = key - dY; }
    else if (axis === 1) { c0 = key - dX - dZ; c1 = key - dX; c2 = key; c3 = key - dZ; }
    else { c0 = key - dX - dY; c1 = key - dY; c2 = key; c3 = key - dX; }
    const a = vmap.get(c0), b = vmap.get(c1), c = vmap.get(c2), d = vmap.get(c3);
    if (a === undefined || b === undefined || c === undefined || d === undefined) continue;
    // orientation from geometry vs. gradient normal
    const ux = P[b * 3] - P[a * 3], uy = P[b * 3 + 1] - P[a * 3 + 1], uz = P[b * 3 + 2] - P[a * 3 + 2];
    const wx = P[c * 3] - P[a * 3], wy = P[c * 3 + 1] - P[a * 3 + 1], wz = P[c * 3 + 2] - P[a * 3 + 2];
    const fx = uy * wz - uz * wy, fy = uz * wx - ux * wz, fz = ux * wy - uy * wx;
    const sn = fx * (N[a * 3] + N[c * 3]) + fy * (N[a * 3 + 1] + N[c * 3 + 1]) + fz * (N[a * 3 + 2] + N[c * 3 + 2]);
    if (sn >= 0) idx.push(a, b, c, a, c, d); else idx.push(a, c, b, a, d, c);
  }
  return { pos: P, nor: N, idx: nv > 65535 ? new Uint32Array(idx) : new Uint16Array(idx) };
}

export { smin, smax, ell, cone, chain, plane, slab, mirror, both, makeField, polygonize, rotMat };
