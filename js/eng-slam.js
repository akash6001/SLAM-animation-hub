/* eng-slam.js: pose-graph solver, correlative matcher, and SLAM engines (EKF-SLAM, FastSLAM, SEIF, RBPF, DP-SLAM, PGO, iSAM, BA, factor graphs, LiDAR graph SLAM, loop closure) */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot } = Math;
const L = H.L, D = PI / 180, TAU = H.TAU;

/* ---------- sparse pose-graph solver (analytic Jacobians, block Cholesky with a minimum-degree ordering) ---------- */
/* Solve H x = b for a symmetric positive definite H made of 3×3 blocks: diagonal blocks D (n × 9) and off-diagonal blocks off = [i, j, H_ij].
   Variables are eliminated in minimum-degree order. A pose with only two odometry neighbours costs almost nothing, so long trajectories stay cheap. */
const blockChol = (n, D9, off, b) => {
  const A = Array.from({ length: n }, () => new Map()), x = Float64Array.from(b), add = (i, j, k, v) => { let B = A[i].get(j); if (!B) A[i].set(j, B = new Float64Array(9)); B[k] += v; };
  for (const [i, j, B] of off) for (let u = 0; u < 3; u++) for (let v = 0; v < 3; v++) { add(i, j, u * 3 + v, B[u * 3 + v]); add(j, i, v * 3 + u, B[u * 3 + v]); }
  const Q = [], put = i => { const d = A[i].size; (Q[d] = Q[d] || []).push(i); }, done = new Uint8Array(n), Di = new Float64Array(n * 9), order = []; for (let i = n - 1; i >= 0; i--) put(i);
  let d0 = 0;
  while (order.length < n) {
    while (!Q[d0] || !Q[d0].length) d0++;
    const i = Q[d0].pop(); if (done[i] || A[i].size !== d0) continue; // an old queue entry: its degree has changed since
    done[i] = 1; order.push(i);
    const o = i * 9, a = D9[o], p = D9[o + 1], q = D9[o + 2], d = D9[o + 4], r = D9[o + 5], f = D9[o + 8], c0 = d * f - r * r, c1 = q * r - p * f, c2 = p * r - q * d, det = 1 / (a * c0 + p * c1 + q * c2);
    const V = [c0 * det, c1 * det, c2 * det, c1 * det, (a * f - q * q) * det, (p * q - a * r) * det, c2 * det, (p * q - a * r) * det, (a * d - p * p) * det]; for (let k = 0; k < 9; k++) Di[o + k] = V[k];
    const nb = [...A[i]], W = nb.map(([, B]) => { const w = new Float64Array(9); for (let u = 0; u < 3; u++) for (let v = 0; v < 3; v++) w[u * 3 + v] = B[u] * V[v] + B[3 + u] * V[3 + v] + B[6 + u] * V[6 + v]; return w; }); // H_ji D⁻¹
    for (let s = 0; s < nb.length; s++) {
      const j = nb[s][0], w = W[s], Bj = nb[s][1]; A[j].delete(i);
      for (let u = 0; u < 3; u++) { x[j * 3 + u] -= w[u * 3] * x[i * 3] + w[u * 3 + 1] * x[i * 3 + 1] + w[u * 3 + 2] * x[i * 3 + 2]; for (let v = 0; v < 3; v++) D9[j * 9 + u * 3 + v] -= w[u * 3] * Bj[v] + w[u * 3 + 1] * Bj[3 + v] + w[u * 3 + 2] * Bj[6 + v]; }
      for (let t = 0; t < s; t++) { const k = nb[t][0], Bk = nb[t][1]; let M = A[j].get(k), N = A[k].get(j); if (!M) { A[j].set(k, M = new Float64Array(9)); A[k].set(j, N = new Float64Array(9)); }
        for (let u = 0; u < 3; u++) for (let v = 0; v < 3; v++) { const h = w[u * 3] * Bk[v] + w[u * 3 + 1] * Bk[3 + v] + w[u * 3 + 2] * Bk[6 + v]; M[u * 3 + v] -= h; N[v * 3 + u] -= h; } }
    }
    for (const [j] of nb) { put(j); if (A[j].size < d0) d0 = A[j].size; }
  }
  for (let s = n - 1; s >= 0; s--) { // back-substitution: x_i = D⁻¹ (b_i − Σ H_ij x_j)
    const i = order[s], y = [x[i * 3], x[i * 3 + 1], x[i * 3 + 2]], o = i * 9; for (const [j, B] of A[i]) for (let u = 0; u < 3; u++) y[u] -= B[u * 3] * x[j * 3] + B[u * 3 + 1] * x[j * 3 + 1] + B[u * 3 + 2] * x[j * 3 + 2];
    for (let u = 0; u < 3; u++) x[i * 3 + u] = Di[o + u * 3] * y[0] + Di[o + u * 3 + 1] * y[1] + Di[o + u * 3 + 2] * y[2];
  }
  return x;
};
class PG {
  constructor() { this.p = []; this.e = []; this.fix = new Set([0]); this.lam = 0; this.it = 0; }
  add(p) { this.p.push({ x: p.x, y: p.y, th: p.th }); return this.p.length - 1; }
  edge(i, j, z, w = [10, 10, 20], o = {}) { const e = Object.assign({ i, j, z: { x: z.x, y: z.y, th: z.th }, w, rob: null, lc: false, out: false, wr: 1 }, o); this.e.push(e); return e; }
  res(e) { const a = this.p[e.i], b = this.p[e.j], c = cos(a.th), s = sin(a.th), dx = b.x - a.x, dy = b.y - a.y; return [(c * dx + s * dy - e.z.x) * e.w[0], (-s * dx + c * dy - e.z.y) * e.w[1], H.wrap(b.th - a.th - e.z.th) * e.w[2]]; }
  rw(e, e2) { const R = e.rob; if (!R || R === 'none') return [e2, 1]; const k = e.k || 1; if (R === 'huber') { const r = sqrt(e2); return r <= k ? [e2, 1] : [2 * k * r - k * k, k / r]; } if (R === 'cauchy') return [k * k * log(1 + e2 / (k * k)), 1 / (1 + e2 / (k * k))]; return [e2, 1]; }
  chi2() { let c = 0; for (const e of this.e) { const r = this.res(e); c += this.rw(e, r[0] * r[0] + r[1] * r[1] + r[2] * r[2])[0]; } return c; }
  step(lam = 0) {
    const n = this.p.length, Dg = new Float64Array(n * 9), b = new Float64Array(n * 3), off = [];
    let chi = 0;
    for (const e of this.e) {
      const a = this.p[e.i], q = this.p[e.j], c = cos(a.th), s = sin(a.th), dx = q.x - a.x, dy = q.y - a.y, r = this.res(e), e2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], [cc, wr] = this.rw(e, e2); chi += cc; e.wr = wr; if (this.fix.has(e.i) && this.fix.has(e.j)) continue;
      const w = e.w, A = [[-c * w[0], -s * w[0], (-s * dx + c * dy) * w[0]], [s * w[1], -c * w[1], (-c * dx - s * dy) * w[1]], [0, 0, -w[2]]], B = [[c * w[0], s * w[0], 0], [-s * w[1], c * w[1], 0], [0, 0, w[2]]];
      const fi = this.fix.has(e.i), fj = this.fix.has(e.j), blk = new Float64Array(9);
      for (let u = 0; u < 3; u++) {
        let bi = 0, bj = 0; for (let k = 0; k < 3; k++) { bi += A[k][u] * r[k]; bj += B[k][u] * r[k]; }
        if (!fi) b[e.i * 3 + u] += wr * bi; if (!fj) b[e.j * 3 + u] += wr * bj;
        for (let v = 0; v < 3; v++) { let aa = 0, bb = 0, ab = 0; for (let k = 0; k < 3; k++) { aa += A[k][u] * A[k][v]; bb += B[k][u] * B[k][v]; ab += A[k][u] * B[k][v]; } if (!fi) Dg[e.i * 9 + u * 3 + v] += wr * aa; if (!fj) Dg[e.j * 9 + u * 3 + v] += wr * bb; blk[u * 3 + v] = wr * ab; }
      }
      if (!fi && !fj) off.push([e.i, e.j, blk]);
    }
    for (const f of this.fix) { for (let k = 0; k < 9; k++) Dg[f * 9 + k] = k % 4 === 0 ? 1 : 0; b[f * 3] = b[f * 3 + 1] = b[f * 3 + 2] = 0; }
    for (let i = 0; i < n; i++) for (let u = 0; u < 3; u++) Dg[i * 9 + u * 4] = Dg[i * 9 + u * 4] * (1 + lam) + 1e-9;
    for (let k = 0; k < n * 3; k++) b[k] = -b[k];
    const x = blockChol(n, Dg, off, b);
    let dn = 0; for (let i = 0; i < n; i++) { if (this.fix.has(i)) continue; const P = this.p[i]; P.x += x[i * 3]; P.y += x[i * 3 + 1]; P.th = H.wrap(P.th + x[i * 3 + 2]); dn += x[i * 3] ** 2 + x[i * 3 + 1] ** 2; }
    this.it++; return { chi, dx: sqrt(dn) };
  }
  stepLM() { // one Levenberg-Marquardt iteration with accept/reject
    if (!this.lam) this.lam = 1e-4; const bk = this.p.map(q => ({ ...q })), r = this.step(this.lam), c2 = this.chi2();
    if (c2 > r.chi) { this.p = bk; this.lam = min(this.lam * 10, 1e4); return { chi: r.chi, dx: 1, ok: false }; }
    this.lam = max(this.lam / 3, 1e-7); return { chi: c2, dx: r.dx, ok: true };
  }
  solve(k = 5, lm = false) { let r; for (let i = 0; i < k; i++) { r = lm ? this.stepLM() : this.step(); if (r.dx < 1e-5) break; } return r; }
}
H.PG = PG;

/* ---------- correlative scan matcher on a smoothed lookup grid ---------- */
H.lookup = (pts, res, pad = 0.5, sg = 1.5) => {
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity; for (const p of pts) { x0 = min(x0, p[0]); y0 = min(y0, p[1]); x1 = max(x1, p[0]); y1 = max(y1, p[1]); }
  if (!pts.length) { x0 = y0 = 0; x1 = y1 = 1; }
  const G = new H.Grid(x1 - x0 + 2 * pad, y1 - y0 + 2 * pad, res, x0 - pad, y0 - pad), R = ceil(3 * sg), ker = [];
  for (let j = -R; j <= R; j++) for (let i = -R; i <= R; i++) ker.push([i, j, exp(-(i * i + j * j) / (2 * sg * sg))]);
  for (const p of pts) { const ci = floor((p[0] - G.x0) / res), cj = floor((p[1] - G.y0) / res); for (const [i, j, v] of ker) { const a = ci + i, b2 = cj + j; if (a < 0 || b2 < 0 || a >= G.nx || b2 >= G.ny) continue; const k = b2 * G.nx + a; if (G.d[k] < v) G.d[k] = v; } }
  return G;
};
H.csm = (G, pts, init, win, awin, step, astep) => {
  let best = { s: -1, x: init.x, y: init.y, th: init.th }; const nt = Math.round(win / step), na = Math.round(awin / astep), n = pts.length || 1, d = G.d, nx = G.nx, ny = G.ny, res = G.res; let resp = [];
  for (let ia = -na; ia <= na; ia++) {
    const cur = []; let won = false; const th = init.th + ia * astep, c = cos(th), s = sin(th), rx = new Float64Array(pts.length), ry = new Float64Array(pts.length);
    for (let k = 0; k < pts.length; k++) { rx[k] = c * pts[k][0] - s * pts[k][1]; ry[k] = s * pts[k][0] + c * pts[k][1]; }
    for (let iy = -nt; iy <= nt; iy++) for (let ix = -nt; ix <= nt; ix++) {
      const tx = init.x + ix * step - G.x0, ty = init.y + iy * step - G.y0; let sc = 0;
      for (let k = 0; k < pts.length; k++) { const i = floor((rx[k] + tx) / res), j = floor((ry[k] + ty) / res); if (i >= 0 && j >= 0 && i < nx && j < ny) sc += d[j * nx + i]; }
      sc /= n; cur.push(sc); if (sc > best.s) { best = { s: sc, x: init.x + ix * step, y: init.y + iy * step, th }; won = true; }
    }
    if (won) resp = cur; // the response surface at the best angle so far
  }
  best.resp = resp; best.nt = nt; best.step = step; best.cx = init.x; best.cy = init.y; return best;
};
H.match = (G, pts, init, win, awin, res) => { const a = H.csm(G, pts, init, win, awin, res * 1.5, 1.5 * D), b = H.csm(G, pts, a, res * 1.5, 1.5 * D, res * 0.5, 0.5 * D); b.resp = a.resp; b.nt = a.nt; b.step = a.step; b.cx = a.cx; b.cy = a.cy; return b; };
// positional covariance from the response surface, using candidates scoring within 0.1 of the best (Karto's rule)
H.csmCov = m => { const R = m.resp, w = 2 * m.nt + 1, s0 = max(...R) - 0.1; let s = 0, ux = 0, uy = 0, xx = 0, xy = 0, yy = 0; for (let j = 0; j < w; j++) for (let i = 0; i < w; i++) { const v = R[j * w + i]; if (v < s0 || v <= 0) continue; const x = (i - m.nt) * m.step, y = (j - m.nt) * m.step; s += v; ux += v * x; uy += v * y; xx += v * x * x; xy += v * x * y; yy += v * y * y; } if (!s) return null; ux /= s; uy /= s; const q = m.step * m.step / 12; return [xx / s - ux * ux + q, xy / s - ux * uy, yy / s - uy * uy + q]; };
H.scanPts = (sc, every = 1, maxR) => { const o = []; for (let i = 0; i < sc.z.length; i += every) { const z = sc.z[i]; if (z < (maxR ?? sc.maxR)) o.push([z * cos(sc.a[i]), z * sin(sc.a[i])]); } return o; };
H.xf = (p, pts) => pts.map(q => H.tf(p, q[0], q[1]));

/* =============== landmark SLAM: EKF-SLAM, FastSLAM 1.0/2.0, SEIF =============== */
const rbJ = (x, y, th, lx, ly) => { const dx = lx - x, dy = ly - y, q = dx * dx + dy * dy, r = sqrt(q); return { zh: [r, H.wrap(atan2(dy, dx) - th)], Hr: [[-dx / r, -dy / r, 0], [dy / q, -dx / q, -1]], Hl: [[dx / r, dy / r], [-dy / q, dx / q]] }; };
const inv2 = m => { const d = m[0][0] * m[1][1] - m[0][1] * m[1][0]; return [[m[1][1] / d, -m[0][1] / d], [-m[1][0] / d, m[0][0] / d]]; };
H.eng('lmslam', {
  sim: true, P: { cols: 7, rows: 5, braid: 0.35, lm: 0.5, an: 1, sr: 0.06, sb: 2, maxR: 2.5, every: 2, n: 30, ver: 2, act: 6, gs: 1, da: 'known', newg: 30, mode: 'ekf' },
  A(p) { const k = 0.02 * p.an; return [k, k * 0.2, k * 0.4, k * 1.2]; },
  init(e) {
    const s = e.sim.p, p = e.p; e.obs = []; e.err = H.err(); e.lerr = H.series(); e.ms = 0; e.est = []; e.neffS = H.series(); e.dens = H.series();
    if (p.mode === 'fast') { e.P = []; const root = { x: s.x, y: s.y, par: null }; for (let i = 0; i < p.n; i++) e.P.push({ x: s.x, y: s.y, th: s.th, w: 1 / p.n, lm: {}, nd: root }); e.neff = 1; }
    else { e.mu = [s.x, s.y, s.th]; e.S = L.z(3); e.slot = {}; e.ids = []; e.tid = {}; e.dup = 0; if (p.mode === 'seif') { e.Om = L.eye(3, 1e6); e.xi = Float64Array.from(e.mu, v => v * 1e6); e.act = []; } }
  },
  step(e) {
    const p = e.p, u = e.sim.step(), A = this.A(p), o = e.sim.odo(u, A), t0 = performance.now();
    const M = [[A[0] * o.v * o.v + A[1] * o.w * o.w + 1e-6, 0], [0, A[2] * o.v * o.v + A[3] * o.w * o.w + 1e-6]], Q = [[p.sr * p.sr, 0], [0, (p.sb * D) ** 2]];
    const upd = e.t % p.every === 0; e.obs = upd ? e.sim.lms(e.sim.p, p.maxR, TAU, p.sr, p.sb * D) : [];
    if (p.mode === 'ekf') this.ekf(e, o, M, Q); else if (p.mode === 'seif') this.seif(e, o, M, Q); else this.fast(e, o, M, Q, A);
    e.ms = 0.9 * e.ms + 0.1 * (performance.now() - t0);
    const r = this.rob(e); e.err.push(hypot(r.x - e.sim.p.x, r.y - e.sim.p.y));
    if (e.t % 3 === 0) { e.est.push({ x: r.x, y: r.y }); if (e.est.length > 1500) e.est.shift(); } { const lm = this.lms(e); let s = 0; for (const l of lm) { const t = e.w.lms[l.tid]; if (t) s += hypot(l.x - t.x, l.y - t.y); } e.lerr.push(lm.length ? s / lm.length : 0); }
  },
  rob(e) { if (e.p.mode === 'fast') { const b = e.P.reduce((a, q) => q.w > a.w ? q : a, e.P[0]); return b; } return { x: e.mu[0], y: e.mu[1], th: e.mu[2] }; },
  lms(e) { if (e.p.mode === 'fast') { const b = this.rob(e); return Object.entries(b.lm).map(([id, l]) => ({ id: +id, tid: +id, x: l[0], y: l[1], a: l[2], b: l[3], c: l[4] })); } return e.ids.map((id, k) => { const i = 3 + 2 * k, o = { id, x: e.mu[i], y: e.mu[i + 1], tid: e.tid[id] ?? id }; if (e.p.mode === 'seif') o.act = e.act.includes(id); else { o.a = e.S[i][i]; o.b = e.S[i][i + 1]; o.c = e.S[i + 1][i + 1]; } return o; }); },
  assoc(e, z, Q) { // maximum-likelihood association for EKF-SLAM when identities are unknown
    let best = -1, bd = Infinity; const x = e.mu[0], y = e.mu[1], th = e.mu[2];
    e.ids.forEach((id, k) => { const i = 3 + 2 * k, J = rbJ(x, y, th, e.mu[i], e.mu[i + 1]), nu = [z.r - J.zh[0], H.wrap(z.b - J.zh[1])], idx = [0, 1, 2, i, i + 1], Hm = [[...J.Hr[0], ...J.Hl[0]], [...J.Hr[1], ...J.Hl[1]]]; const S = [[Q[0][0], 0], [0, Q[1][1]]]; for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let u = 0; u < 5; u++) for (let v = 0; v < 5; v++) S[a][b] += Hm[a][u] * e.S[idx[u]][idx[v]] * Hm[b][v]; const Si = inv2(S), d2 = nu[0] * (Si[0][0] * nu[0] + Si[0][1] * nu[1]) + nu[1] * (Si[1][0] * nu[0] + Si[1][1] * nu[1]); if (d2 < bd) { bd = d2; best = id; } });
    return bd < 9.2 ? best : bd > e.p.newg ? null : -1;
  },
  ekf(e, o, M, Q) {
    const n = e.mu.length, h = e.mu[2] + o.w * o.dt / 2, G = [[1, 0, -o.v * o.dt * sin(h)], [0, 1, o.v * o.dt * cos(h)], [0, 0, 1]], V = [[o.dt * cos(h), 0], [o.dt * sin(h), 0], [0, o.dt]];
    e.mu[0] += o.v * o.dt * cos(h); e.mu[1] += o.v * o.dt * sin(h); e.mu[2] = H.wrap(e.mu[2] + o.w * o.dt);
    const S = e.S, Srr = [0, 1, 2].map(i => [0, 1, 2].map(j => S[i][j])), nr = L.add(L.mul(L.mul(G, Srr), L.T(G)), L.mul(L.mul(V, M), L.T(V)));
    for (let j = 3; j < n; j++) { const c = [S[0][j], S[1][j], S[2][j]]; for (let i = 0; i < 3; i++) { const v = G[i][0] * c[0] + G[i][1] * c[1] + G[i][2] * c[2]; S[i][j] = S[j][i] = v; } }
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) S[i][j] = nr[i][j];
    for (const z of e.obs) {
      let id = z.id; if (e.p.da === 'ml') { const a = this.assoc(e, z, Q); if (a === -1) continue; if (a === null) { id = 'n' + e.ids.length; e.tid[id] = z.id; if (Object.values(e.tid).filter(t => t === z.id).length > 1) e.dup++; } else id = a; }
      if (!(id in e.slot)) { this.ekfAdd(e, id, z, Q); continue; }
      const k = e.slot[id], i = 3 + 2 * k, J = rbJ(e.mu[0], e.mu[1], e.mu[2], e.mu[i], e.mu[i + 1]), idx = [0, 1, 2, i, i + 1], Hm = [[...J.Hr[0], ...J.Hl[0]], [...J.Hr[1], ...J.Hl[1]]], N2 = e.mu.length;
      const PHt = L.z(N2, 2); for (let r = 0; r < N2; r++) for (let c2 = 0; c2 < 2; c2++) { let s = 0; for (let u = 0; u < 5; u++) s += e.S[r][idx[u]] * Hm[c2][u]; PHt[r][c2] = s; }
      const Sm = [[Q[0][0], 0], [0, Q[1][1]]]; for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let u = 0; u < 5; u++) Sm[a][b] += Hm[a][u] * PHt[idx[u]][b];
      const Si = inv2(Sm), K = PHt.map(r => [r[0] * Si[0][0] + r[1] * Si[1][0], r[0] * Si[0][1] + r[1] * Si[1][1]]), nu = [z.r - J.zh[0], H.wrap(z.b - J.zh[1])];
      for (let r = 0; r < N2; r++) e.mu[r] += K[r][0] * nu[0] + K[r][1] * nu[1]; e.mu[2] = H.wrap(e.mu[2]);
      for (let r = 0; r < N2; r++) for (let c2 = 0; c2 < N2; c2++) e.S[r][c2] -= K[r][0] * PHt[c2][0] + K[r][1] * PHt[c2][1];
    }
    if (e.t % 20 === 0) L.sym(e.S);
  },
  ekfAdd(e, id, z, Q) {
    const n = e.mu.length, [x, y, th] = e.mu, a = th + z.b, lx = x + z.r * cos(a), ly = y + z.r * sin(a), Gx = [[1, 0, -z.r * sin(a)], [0, 1, z.r * cos(a)]], Gz = [[cos(a), -z.r * sin(a)], [sin(a), z.r * cos(a)]];
    const S = e.S, NS = L.z(n + 2); for (let i = 0; i < n; i++) NS[i].set(S[i].subarray ? S[i] : S[i], 0);
    for (let j = 0; j < n; j++) for (let r = 0; r < 2; r++) { const v = Gx[r][0] * S[0][j] + Gx[r][1] * S[1][j] + Gx[r][2] * S[2][j]; NS[n + r][j] = NS[j][n + r] = v; }
    const Srr = [0, 1, 2].map(i => [0, 1, 2].map(j => S[i][j])), Pll = L.add(L.mul(L.mul(Gx, Srr), L.T(Gx)), L.mul(L.mul(Gz, Q), L.T(Gz)));
    NS[n][n] = Pll[0][0]; NS[n][n + 1] = Pll[0][1]; NS[n + 1][n] = Pll[1][0]; NS[n + 1][n + 1] = Pll[1][1];
    e.S = NS; e.mu.push(lx, ly); e.slot[id] = e.ids.length; e.ids.push(id);
  },
  seif(e, o, M, Q) {
    // motion update in information form: only the robot block and its links to active landmarks change
    const n = e.mu.length, mu = e.mu, Om = e.Om, h = mu[2] + o.w * o.dt / 2, dl = [o.v * o.dt * cos(h), o.v * o.dt * sin(h), o.w * o.dt], Dl = [[0, 0, -dl[1]], [0, 0, dl[0]], [0, 0, 0]];
    const V = [[o.dt * cos(h), 0], [o.dt * sin(h), 0], [0, o.dt]], R = L.add(L.mul(L.mul(V, M), L.T(V)), L.eye(3, 1e-7));
    const Psi = L.sub(L.inv(L.add(L.eye(3), Dl)), L.eye(3)), lnk = []; for (let i = 0; i < n; i++) if (i < 3 || Om[i][0] || Om[i][1] || Om[i][2]) lnk.push(i);
    const lam = new Map(), add = (i, j, v) => { const k = i * n + j; lam.set(k, (lam.get(k) || 0) + v); };
    for (const i of lnk) for (let c = 0; c < 3; c++) { let s = 0; for (let k = 0; k < 3; k++) s += Om[i][k] * Psi[k][c]; add(i, c, s); add(c, i, s); }
    for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) { let s = 0; for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) s += Psi[k][a] * Om[k][l] * Psi[l][b]; add(a, b, s); }
    // symmetrise as we go: with an asymmetric robot block, kappa would double any round-off asymmetry each step
    const Phi = (i, j) => (Om[i][j] + Om[j][i]) / 2 + (lam.get(i * n + j) || 0);
    const Prr = [0, 1, 2].map(a => [0, 1, 2].map(b => Phi(a, b))), Aa = L.sym(L.mul(R, L.inv(L.add(L.eye(3), L.mul(Prr, R))))), Pc = lnk.map(i => [Phi(i, 0), Phi(i, 1), Phi(i, 2)]);
    const kap = new Map(); lnk.forEach((i, a) => lnk.forEach((j, b) => { let s = 0; for (let u = 0; u < 3; u++) for (let v = 0; v < 3; v++) s += Pc[a][u] * Aa[u][v] * Pc[b][v]; kap.set(i * n + j, s); }));
    const dxi = new Float64Array(n), keys = new Set([...lam.keys(), ...kap.keys()]);
    for (const k of keys) { const i = floor(k / n), j = k % n, dv = (lam.get(k) || 0) - (kap.get(k) || 0); dxi[i] += dv * mu[j]; Om[i][j] += dv; }
    for (const k of keys) { const i = floor(k / n), j = k % n; if (i < j) { const a = (Om[i][j] + Om[j][i]) / 2; Om[i][j] = Om[j][i] = a; } }
    for (let i = 0; i < n; i++) { let s = 0; for (let k = 0; k < 3; k++) s += Om[i][k] * dl[k]; e.xi[i] += dxi[i] + s; }
    mu[0] += dl[0]; mu[1] += dl[1]; mu[2] += dl[2]; // heading kept unwrapped so that xi = Omega mu stays consistent
    // new landmarks enter with zero information; the measurement update below links them to the robot
    for (const z of e.obs) if (!(z.id in e.slot)) {
      const a = mu[2] + z.b, N2 = mu.length + 2; e.slot[z.id] = e.ids.length; e.ids.push(z.id); mu.push(mu[0] + z.r * cos(a), mu[1] + z.r * sin(a));
      e.Om = e.Om.map(r => { const q = new Float64Array(N2); q.set(r); return q; }); e.Om.push(new Float64Array(N2), new Float64Array(N2)); const xi = new Float64Array(N2); xi.set(e.xi); e.xi = xi;
    }
    const O2 = e.Om, Qi = [1 / Q[0][0], 1 / Q[1][1]];
    for (const z of e.obs) {
      const i = 3 + 2 * e.slot[z.id], J = rbJ(mu[0], mu[1], mu[2], mu[i], mu[i + 1]), idx = [0, 1, 2, i, i + 1], Hm = [[...J.Hr[0], ...J.Hl[0]], [...J.Hr[1], ...J.Hl[1]]], nu = [z.r - J.zh[0], H.wrap(z.b - J.zh[1])];
      const Hmu = [0, 0]; for (let a = 0; a < 2; a++) for (let u = 0; u < 5; u++) Hmu[a] += Hm[a][u] * mu[idx[u]]; const v = [Qi[0] * (nu[0] + Hmu[0]), Qi[1] * (nu[1] + Hmu[1])];
      for (let u = 0; u < 5; u++) { e.xi[idx[u]] += Hm[0][u] * v[0] + Hm[1][u] * v[1]; for (let w = 0; w < 5; w++) O2[idx[u]][idx[w]] += Hm[0][u] * Qi[0] * Hm[0][w] + Hm[1][u] * Qi[1] * Hm[1][w]; }
      e.act = e.act.filter(a => a !== z.id); e.act.push(z.id);
    }
    while (e.act.length > e.p.act) this.sparsify(e, e.act.shift());
    this.recover(e);
    const N = mu.length, dg = []; for (let i = 0; i < N; i++) dg.push(sqrt(abs(O2[i][i])) || 1); let nz = 0; for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) if (abs(O2[i][j]) / (dg[i] * dg[j]) >= 0.005) nz++; e.dens.push(100 * nz / (N * N));
  },
  recover(e) { // mean recovery: exact solve, or a few block Gauss-Seidel sweeps warm-started from the last mean (SEIF's amortised approach)
    const mu = e.mu, Om = e.Om, n = mu.length, sw = e.p.gs;
    if (!sw) { const A = new Float64Array(n * n); for (let i = 0; i < n; i++) A.set(Om[i], i * n); const x = H.chol(A, Float64Array.from(e.xi), n); for (let i = 0; i < n; i++) mu[i] = x[i]; return; }
    const blocks = [[0, 1, 2]]; for (let k = 0; k < e.ids.length; k++) blocks.push([3 + 2 * k, 4 + 2 * k]);
    for (let s = 0; s < sw; s++) for (const b of blocks) {
      const r = b.map(i => { let t = e.xi[i]; const row = Om[i]; for (let j = 0; j < n; j++) if (!b.includes(j) && row[j]) t -= row[j] * mu[j]; return t; }), A = b.map(i => b.map(j => Om[i][j]));
      if (abs(A[0][0]) < 1e-12) continue; const x = L.mv(L.inv(A), r); b.forEach((i, k) => mu[i] = x[k]);
    }
  },
  sparsify(e, id0) {
    const Om = e.Om, k0 = e.slot[id0], m0 = [3 + 2 * k0, 4 + 2 * k0], mp = []; for (const a of e.act) { const k = e.slot[a]; mp.push(3 + 2 * k, 4 + 2 * k); }
    const U = [0, 1, 2, ...m0, ...mp], nu = U.length, O = U.map(i => U.map(j => (Om[i][j] + Om[j][i]) / 2)), loc = (list) => list.map(i => U.indexOf(i));
    const term = (ix) => { const S = ix.map(a => ix.map(b => O[a][b])), Si = L.inv(S), Z = L.z(nu); for (let i = 0; i < nu; i++) for (let j = 0; j < nu; j++) { let s = 0; for (let a = 0; a < ix.length; a++) { if (!O[i][ix[a]]) continue; for (let b = 0; b < ix.length; b++) s += O[i][ix[a]] * Si[a][b] * O[ix[b]][j]; } Z[i][j] = s; } return Z; };
    const T1 = term(loc(m0)), T2 = term(loc([0, 1, 2, ...m0])), T3 = term(loc([0, 1, 2]));
    const dO = L.z(nu); for (let i = 0; i < nu; i++) for (let j = 0; j < nu; j++) dO[i][j] = -T1[i][j] + T2[i][j] - T3[i][j]; L.sym(dO);
    for (let i = 0; i < nu; i++) { let s = 0; for (let j = 0; j < nu; j++) { s += dO[i][j] * e.mu[U[j]]; Om[U[i]][U[j]] += dO[i][j]; } e.xi[U[i]] += s; }
    for (const a of [0, 1, 2]) for (const b of m0) { Om[a][b] = Om[b][a] = 0; }
  },
  fast(e, o, M, Q, A) {
    const p = e.p, r = e.r, Qi = inv2(Q);
    for (const P of e.P) {
      const h0 = P.th + o.w * o.dt / 2; let mx = [P.x + o.v * o.dt * cos(h0), P.y + o.v * o.dt * sin(h0), H.wrap(P.th + o.w * o.dt)];
      const V = [[o.dt * cos(h0), 0], [o.dt * sin(h0), 0], [0, o.dt]]; let Px = L.add(L.mul(L.mul(V, M), L.T(V)), L.eye(3, 1e-7)), lw = 0;
      if (p.ver === 2) for (const z of e.obs) { // improved proposal
        const l = P.lm[z.id]; if (!l) continue; const J = rbJ(mx[0], mx[1], mx[2], l[0], l[1]), Sl = [[l[2], l[3]], [l[3], l[4]]], Qj = L.add(Q, L.mul(L.mul(J.Hl, Sl), L.T(J.Hl))), Qji = inv2(Qj);
        const nu = [z.r - J.zh[0], H.wrap(z.b - J.zh[1])], Sp = L.add(L.mul(L.mul(J.Hr, Px), L.T(J.Hr)), Qj); lw += log(max(1e-300, H.gpdf2(nu, Sp)));
        const Sx = L.inv(L.add(L.mul(L.mul(L.T(J.Hr), Qji), J.Hr), L.inv(Px))), g = L.mv(L.mul(L.mul(Sx, L.T(J.Hr)), Qji), nu); mx = [mx[0] + g[0], mx[1] + g[1], H.wrap(mx[2] + g[2])]; Px = L.sym(Sx);
      }
      const C = chol(Px), n3 = [r.n(), r.n(), r.n()]; P.x = mx[0] + C[0][0] * n3[0]; P.y = mx[1] + C[1][0] * n3[0] + C[1][1] * n3[1]; P.th = H.wrap(mx[2] + C[2][0] * n3[0] + C[2][1] * n3[1] + C[2][2] * n3[2]);
      if (p.ver === 1) { P.x += 0; }
      const lm = Object.assign({}, P.lm);
      for (const z of e.obs) {
        const l = lm[z.id];
        if (!l) { const a = P.th + z.b, Gz = [[cos(a), -z.r * sin(a)], [sin(a), z.r * cos(a)]], S0 = L.mul(L.mul(Gz, Q), L.T(Gz)); lm[z.id] = [P.x + z.r * cos(a), P.y + z.r * sin(a), S0[0][0], S0[0][1], S0[1][1]]; lw += log(0.05); continue; }
        const J = rbJ(P.x, P.y, P.th, l[0], l[1]), Sl = [[l[2], l[3]], [l[3], l[4]]], Sm = L.add(L.mul(L.mul(J.Hl, Sl), L.T(J.Hl)), Q), K = L.mul(L.mul(Sl, L.T(J.Hl)), inv2(Sm)), nu = [z.r - J.zh[0], H.wrap(z.b - J.zh[1])];
        if (p.ver === 1) lw += log(max(1e-300, H.gpdf2(nu, Sm)));
        const Sn = L.sym(L.mul(L.sub(L.eye(2), L.mul(K, J.Hl)), Sl)); lm[z.id] = [l[0] + K[0][0] * nu[0] + K[0][1] * nu[1], l[1] + K[1][0] * nu[0] + K[1][1] * nu[1], Sn[0][0], Sn[0][1], Sn[1][1]];
      }
      P.lm = lm; P.lw = lw;
      if (e.t % 4 === 0) P.nd = { x: P.x, y: P.y, par: P.nd };
    }
    if (e.obs.length) {
      const mxl = max(...e.P.map(P => P.lw)); let tot = 0; for (const P of e.P) { P.w *= exp(P.lw - mxl); tot += P.w; } for (const P of e.P) P.w /= tot;
      e.neff = 1 / e.P.reduce((a, P) => a + P.w * P.w, 0) / e.P.length; e.neffS.push(e.neff * 100);
      if (e.neff < 0.5) { const N = e.P.length, out = []; let u = r() / N, c = e.P[0].w, i = 0; for (let j = 0; j < N; j++) { while (u > c && i < N - 1) { i++; c += e.P[i].w; } const s = e.P[i]; out.push({ x: s.x, y: s.y, th: s.th, w: 1 / N, lm: s.lm, nd: s.nd }); u += 1 / N; } e.P = out; }
    }
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.32), w = e.w, v = e.v = H.view(m, 0, 0, w.w, w.h), c = g.ctx, tp = e.sim.p, p = e.p;
    H.dMaze(g, v, w, { a: 0.35 }); H.dLms(g, v, w.lms, g.c.a('ink', 0.35), 5);
    const R = this.rob(e); c.strokeStyle = g.c.a('blue', 0.6); c.lineWidth = 1; c.beginPath(); for (const z of e.obs) { const a = R.th + z.b; c.moveTo(v.X(R.x), v.Y(R.y)); c.lineTo(v.X(R.x + z.r * cos(a)), v.Y(R.y + z.r * sin(a))); } c.stroke();
    if (p.mode === 'fast') { c.fillStyle = g.c.a('acc', 0.6); for (const P of e.P) c.fillRect(v.X(P.x) - 1.5, v.Y(P.y) - 1.5, 3, 3); const pts = []; let nd = R.nd, k = 0; while (nd && k++ < 800) { pts.push(nd); nd = nd.par; } H.dPath(g, v, pts, g.c.acc, 1.8); }
    else H.dPath(g, v, e.est, g.c.acc, 1.8);
    H.dPath(g, v, e.sim.traj.slice(-600), g.c.a('ink', 0.45), 1.2);
    for (const l of this.lms(e)) { if (p.mode !== 'seif') H.dEll(g, v, l.x, l.y, l.a, l.b, l.c, g.c.acc, 2, g.c.a('acc', 0.1), 1.4); c.fillStyle = g.c.acc; c.fillRect(v.X(l.x) - 3, v.Y(l.y) - 3, 6, 6); if (l.act) { c.strokeStyle = g.c.blue; c.lineWidth = 1.5; c.beginPath(); c.arc(v.X(l.x), v.Y(l.y), 8, 0, TAU); c.stroke(); c.setLineDash([3, 3]); c.beginPath(); c.moveTo(v.X(R.x), v.Y(R.y)); c.lineTo(v.X(l.x), v.Y(l.y)); c.stroke(); c.setLineDash([]); } }
    H.dRobot(g, v, tp, g.c.ink, 0.13); if (p.mode !== 'seif' && p.mode !== 'fast') H.dEll(g, v, R.x, R.y, e.S[0][0], e.S[0][1], e.S[1][1], g.c.acc, 2, null, 2); H.dRobot(g, v, R, g.c.acc, 0.11, { fill: 'transparent' });
    const rr = H.rows(s, 2);
    if (p.mode === 'ekf') { const n = e.mu.length, sd = []; for (let i = 0; i < n; i++) sd.push(sqrt(max(e.S[i][i], 1e-12))); H.heat(g, rr[0], n, n, (i, j) => abs(e.S[i][j]) / (sd[i] * sd[j]), { title: `Correlation matrix |ρ| (${n}×${n})` }); }
    else if (p.mode === 'seif') { const n = e.mu.length, dg = []; for (let i = 0; i < n; i++) dg.push(sqrt(abs(e.Om[i][i])) || 1); H.heat(g, rr[0], n, n, (i, j) => { const q = abs(e.Om[i][j]) / (dg[i] * dg[j]); return q < 0.005 ? null : 0.3 + 0.7 * min(1, q * 2); }, { title: `Normalised information matrix (${n}×${n})`, col: 'blue' }); }
    else H.plot(g, rr[0], [{ d: e.neffS.d, c: 'blue' }], { title: 'Effective sample size (%)', lo: 0, hi: 100 });
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc', l: 'robot' }, { d: e.lerr.d, c: 'blue', l: 'landmarks (mean)' }], { title: 'Error (m)', lo: 0, lab: true });
  },
  stats(e) {
    const p = e.p, lm = this.lms(e), o = [['Robot error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Landmarks', lm.length], ['Landmark error', ((e.lerr.d.at(-1) || 0) * 100).toFixed(1) + ' cm']];
    if (p.mode === 'ekf') o.push(['State size', e.mu.length]); if (p.mode === 'ekf' && p.da === 'ml') o.push(['Duplicate landmarks', e.dup]); if (p.mode === 'seif') { let k = 0; for (let i = 3; i < e.mu.length; i += 2) if (e.Om[0][i] || e.Om[1][i] || e.Om[2][i] || e.Om[0][i + 1] || e.Om[1][i + 1] || e.Om[2][i + 1]) k++; o.push(['Robot–landmark links', k], ['Links above 0.5%', (e.dens.d.at(-1) || 0).toFixed(0) + '% of Ω']); } if (p.mode === 'fast') o.push(['Neff', ((e.neff || 1) * 100).toFixed(0) + '%']);
    o.push(['Update time', e.ms.toFixed(2) + ' ms']); return o;
  },
  leg: e => [['ink', 'True robot and landmarks'], ['acc', e && e.p.mode === 'fast' ? 'Particles, best particle’s map and path' : 'Estimate with 2σ ellipses'], ['blue', e && e.p.mode === 'seif' ? 'Active landmarks (linked to robot)' : 'Range–bearing observations']],
});
H.gpdf2 = (nu, S) => { const d = S[0][0] * S[1][1] - S[0][1] * S[1][0], Si = [[S[1][1] / d, -S[0][1] / d], [-S[1][0] / d, S[0][0] / d]], q = nu[0] * (Si[0][0] * nu[0] + Si[0][1] * nu[1]) + nu[1] * (Si[1][0] * nu[0] + Si[1][1] * nu[1]); return exp(-0.5 * q) / (TAU * sqrt(max(d, 1e-300))); };
function chol(A) { const n = A.length, C = L.z(n); for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) { let s = A[i][j]; for (let k = 0; k < j; k++) s -= C[i][k] * C[j][k]; C[i][j] = i === j ? sqrt(max(s, 1e-14)) : s / C[j][j]; } return C; }
H.cholA = chol;

/* =============== grid-based Rao-Blackwellised particle filter (GMapping) and DP-SLAM ancestry =============== */
H.eng('gridslam', {
  sim: true, P: { cols: 6, rows: 5, braid: 0.35, n: 20, beams: 60, res: 0.1, an: 1.5, prop: true, neff: 0.5, every: 3, maxR: 3, mode: 'rbpf' },
  init(e) {
    const p = e.p, w = e.w, s = e.sim.p, G0 = new H.Grid(w.w + 1, w.h + 1, p.res, -0.5, -0.5); e.P = []; e.gen = []; e.nid = 0;
    const root = { id: e.nid++, par: null, x: s.x, y: s.y, gen: 0, upd: 0 };
    for (let i = 0; i < p.n; i++) e.P.push({ x: s.x, y: s.y, th: s.th, w: 1 / p.n, G: G0.clone(), nd: root });
    e.gen.push([root]); e.err = H.err(); e.neffS = H.series(); e.neff = 1; e.res = 0; e.ms = 0; e.scan = null; e.best = e.P[0]; e.dpS = 0;
    e.root = { par: null, kids: new Set(), c: null }; for (const P of e.P) P.s = e.root; // DP-SLAM store: the root is the shared map, every other node holds only the cells changed below it
  },
  score(G, x, y, th, pts) { let s = 0; const c = cos(th), sn = sin(th); for (const q of pts) { const l = G.at(x + c * q[0] - sn * q[1], y + sn * q[0] + c * q[1], 0); s += log(0.08 + 0.92 / (1 + exp(-l))); } return s; },
  step(e) {
    const p = e.p, r = e.r, u = e.sim.step(), k = 0.02 * p.an, A = [k, k * 0.2, k * 0.4, k * 1.2], o = e.sim.odo(u, A);
    for (const P of e.P) { const v = o.v + r.n(sqrt(A[0] * o.v * o.v + A[1] * o.w * o.w) + 0.002), w = o.w + r.n(sqrt(A[2] * o.v * o.v + A[3] * o.w * o.w) + 0.005), h = P.th + w * o.dt / 2; P.x += v * o.dt * cos(h); P.y += v * o.dt * sin(h); P.th = H.wrap(P.th + w * o.dt); }
    if (e.t % p.every) return;
    for (const P of e.P) P.pre = [P.x, P.y]; // the motion-model sample, before scan matching
    const t0 = performance.now(), sc = e.scan = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, 0.02), pts = H.scanPts(sc, 2); const first = e.t < 2;
    const lws = [];
    for (const P of e.P) {
      if (p.prop && !first) { let st = [0.06, 0.06, 2.5 * D], best = this.score(P.G, P.x, P.y, P.th, pts); for (let lev = 0; lev < 4; lev++) { let imp = true, it = 0; while (imp && it++ < 6) { imp = false; for (const [dx, dy, dt] of [[st[0], 0, 0], [-st[0], 0, 0], [0, st[1], 0], [0, -st[1], 0], [0, 0, st[2]], [0, 0, -st[2]]]) { const s2 = this.score(P.G, P.x + dx, P.y + dy, P.th + dt, pts); if (s2 > best) { best = s2; P.x += dx; P.y += dy; P.th = H.wrap(P.th + dt); imp = true; } } } st = st.map(x => x / 2); } P.x += r.n(0.01); P.y += r.n(0.01); P.th += r.n(0.4 * D); }
      P.post = [P.x, P.y];
      lws.push(first ? 0 : 0.5 * this.score(P.G, P.x, P.y, P.th, pts));
    }
    const mx = max(...lws); let tot = 0; e.P.forEach((P, i) => { P.w *= exp(lws[i] - mx); tot += P.w; }); e.P.forEach(P => P.w /= tot);
    e.neff = 1 / e.P.reduce((a, P) => a + P.w * P.w, 0) / e.P.length; e.neffS.push(e.neff * 100);
    // ancestry: one node per particle per update
    const g2 = e.P.map(P => (P.nd = { id: e.nid++, par: P.nd, x: P.x, y: P.y, gen: e.gen.length, upd: 0 })); e.gen.push(g2); if (e.gen.length > 60) e.gen.shift();
    if (e.neff < p.neff) { const N = e.P.length, out = [], used = new Set(); let uu = r() / N, c = e.P[0].w, i = 0; for (let j = 0; j < N; j++) { while (uu > c && i < N - 1) { i++; c += e.P[i].w; } const s = e.P[i]; out.push({ x: s.x, y: s.y, th: s.th, w: 1 / N, G: used.has(i) ? s.G.clone() : s.G, nd: s.nd, s: s.s, pre: s.pre, post: s.post }); used.add(i); uu += 1 / N; } e.cloud = e.P.map(P => [P.pre, P.post]); e.P = out; e.res++; } else e.cloud = e.P.map(P => [P.pre, P.post]);
    e.tru = [e.sim.p.x, e.sim.p.y];
    for (const P of e.P) P.G.insert(P, sc, -0.4, 0.9, -4, 4);
    if (p.mode === 'dp') this.store(e);
    e.best = e.P.reduce((a, P) => P.w > a.w ? P : a, e.P[0]); e.err.push(hypot(e.best.x - e.sim.p.x, e.best.y - e.sim.p.y)); e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
  },
  // DP-SLAM bookkeeping, as in the paper: dead branches are deleted, a node left with one child absorbs it, and each
  // particle records the cells its scan changed in a node of its own. The storage bar counts these cells.
  store(e) {
    const live = new Set(e.P.map(P => P.s)), st = [e.root], order = [];
    while (st.length) { const n = st.pop(); order.push(n); for (const q of n.kids) st.push(q); }
    for (let i = order.length - 1; i > 0; i--) { const n = order[i]; if (!n.kids.size && !live.has(n)) n.par.kids.delete(n); }
    for (let i = order.length - 1; i >= 0; i--) { const n = order[i]; if (n.kids.size !== 1 || live.has(n)) continue; const q = [...n.kids][0]; if (n.c) for (const k of q.c) n.c.add(k); n.kids = q.kids; for (const m of n.kids) m.par = n; for (const P of e.P) if (P.s === q) P.s = n; }
    const sharers = new Map(); for (const P of e.P) sharers.set(P.s, (sharers.get(P.s) || 0) + 1);
    for (const P of e.P) {
      if (P.s === e.root ? e.P.length > 1 : sharers.get(P.s) > 1) { const n = { par: P.s, kids: new Set(), c: new Set() }; P.s.kids.add(n); P.s = n; }
      if (!P.s.c) continue; const G = P.G, sh = G._sn * 2, a = G._st, c = P.s.c; for (let k = 0; k < a.length; k++) if (a[k] === sh || a[k] === sh + 1) c.add(k);
    }
    let S = e.P[0].G.d.length; const q = [...e.root.kids]; while (q.length) { const n = q.pop(); S += n.c.size; for (const m of n.kids) q.push(m); } e.dpS = S;
  },
  mrca(e) { let cur = new Set(e.P.map(P => P.nd)), cnt = 0, depth = 0; while (cur.size > 1 && depth < 400) { cnt += cur.size; const nx = new Set(); for (const n of cur) if (n.par) nx.add(n.par); if (!nx.size) break; cur = nx; depth++; } return { cnt, depth }; },
  alive(e) { const set = new Set(); for (const P of e.P) { let n = P.nd, k = 0; while (n && k++ < 200) { if (set.has(n.id)) break; set.add(n.id); n = n.par; } } return set; },
  draw(e, g) {
    const { m, s } = H.lay(g, e.p.mode === 'dp' ? 0.38 : 0.3), w = e.w, v = e.v = H.view(m, -0.3, -0.3, w.w + 0.3, w.h + 0.3), c = g.ctx, b = e.best;
    H.dGrid(g, v, b.G, H.occFn(g));
    H.dPath(g, v, e.sim.traj.slice(-600), g.c.a('ink', 0.35), 1.2);
    const pts = []; let nd = b.nd, k = 0; while (nd && k++ < 1500) { pts.push(nd); nd = nd.par; } H.dPath(g, v, pts, g.c.acc, 1.8);
    if (e.p.mode === 'dp') { const G = b.G, cs = G.res * v.s, own = new Set(); for (let n = b.s; n && n.c; n = n.par) for (const q of n.c) own.add(q); c.fillStyle = g.c.a('gold', 0.3); for (const q of own) c.fillRect(v.X(G.x0 + (q % G.nx + 0.5) * G.res) - cs / 2, v.Y(G.y0 + (((q / G.nx) | 0) + 0.5) * G.res) - cs / 2, cs, cs); }
    if (e.scan) H.dScan(g, v, b, e.scan, g.c.blue, false, 0.2, 1.4);
    c.fillStyle = g.c.acc; for (const P of e.P) c.fillRect(v.X(P.x) - 2, v.Y(P.y) - 2, 4, 4);
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); H.dRobot(g, v, b, g.c.acc, 0.11, { fill: 'transparent' });
    const rr = H.rows(s, e.p.mode === 'dp' ? 2 : 3);
    if (e.p.mode === 'dp') {
      const bx = H.box(g, rr[0], 'Particle ancestry tree (time →)'), al = this.alive(e), G = e.gen, ng = G.length; const X = i => bx.x + bx.w * i / max(1, ng - 1), Y = (j, n) => bx.y + bx.h * (j + 0.5) / n;
      const pos = new Map(); G.forEach((row, i) => row.forEach((n2, j) => pos.set(n2.id, [X(i), Y(j, row.length)])));
      c.lineWidth = 1.2; G.forEach((row, i) => { if (!i) return; row.forEach(n2 => { const a = pos.get(n2.id), q = n2.par && pos.get(n2.par.id); if (!a || !q) return; c.strokeStyle = al.has(n2.id) ? g.c.acc : g.c.a('mut', 0.25); c.beginPath(); c.moveTo(q[0], q[1]); c.lineTo(a[0], a[1]); c.stroke(); }); });
      const rows2 = H.rows(rr[1], 1); H.box(g, rows2[0], 'Map storage'); const dpS = e.dpS, fullS = e.P.length * b.G.d.length; const bb = { x: rows2[0].x + 12, y: rows2[0].y + 34, w: rows2[0].w - 24 };
      [['RBPF (a grid per particle)', fullS, 'ink'], ['DP-SLAM (shared tree)', dpS, 'acc']].forEach(([l, val, col], i) => { const y = bb.y + i * 46, ww = bb.w * min(1, val / max(fullS, dpS)); c.fillStyle = g.c[col]; c.fillRect(bb.x, y + 16, max(2, ww), 12); H.text(g, `${l}: ${val < 1e5 ? (val / 1000).toFixed(1) : Math.round(val / 1000)}k cells`, bb.x, y + 10, { sz: 12.5, col: g.c.mut }); });
    } else { H.plot(g, rr[0], [{ d: e.neffS.d, c: 'blue' }], { title: 'Effective sample size (%)', lo: 0, hi: 100 }); H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Best particle pose error (m)', lo: 0 });
      const bx = H.box(g, rr[2], 'Proposal, magnified'), C = e.cloud || []; if (C.length && e.tru) { const T = e.tru, R = 0.15, k = min(bx.w, bx.h) / 2 / R, cx = bx.x + bx.w / 2, cy = bx.y + bx.h / 2; c.save(); c.beginPath(); c.rect(bx.x, bx.y, bx.w, bx.h); c.clip(); const at = q => [cx + (q[0] - T[0]) * k, cy - (q[1] - T[1]) * k];
        for (const [a, q] of C) { const A = at(a), Q = at(q || a); c.strokeStyle = g.c.a('mut', 0.35); c.lineWidth = 1; c.beginPath(); c.moveTo(A[0], A[1]); c.lineTo(Q[0], Q[1]); c.stroke(); c.fillStyle = g.c.mut; c.fillRect(A[0] - 1.5, A[1] - 1.5, 3, 3); }
        c.fillStyle = g.c.acc; for (const [a, q] of C) { const Q = at(q || a); c.beginPath(); c.arc(Q[0], Q[1], 2.6, 0, TAU); c.fill(); } c.strokeStyle = g.c.ink; c.lineWidth = 1.6; c.beginPath(); c.moveTo(cx - 6, cy); c.lineTo(cx + 6, cy); c.moveTo(cx, cy - 6); c.lineTo(cx, cy + 6); c.stroke(); c.restore(); } }
  },
  stats(e) { const o = [['Particles', e.P.length], ['Neff', (e.neff * 100).toFixed(0) + '%'], ['Resamplings', e.res], ['Pose error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(0) + ' cm'], ['Update time', e.ms.toFixed(0) + ' ms']]; if (e.p.mode === 'dp') o.splice(3, 0, ['Generations to common ancestor', this.mrca(e).depth]); return o; },
  leg: e => [['ink', 'Occupied cells (best particle) and true robot'], ['acc', 'Particles and best particle’s path'], ['blue', 'Current scan'], e && e.p.mode === 'dp' ? ['gold', 'Cells of this map not shared by every particle', 's'] : ['mut', 'Box: odometry samples; orange, after scan matching; cross, truth', 's']],
});

/* =============== pose-graph optimisation and iSAM-style incremental smoothing =============== */
H.eng('posegraph', {
  sim: true, P: { cols: 8, rows: 6, braid: 0.4, an: 1.5, sp: 0.5, lc: 0.6, out: 0, kern: 'none', solver: 'lm', thr: 0.02, mode: 'pgo' },
  init(e) {
    const p = e.p; e.g = new PG(); e.chi = H.series(); e.ate = H.series(); e.phase = 0; e.cnt = 0; e.iter = 0; e.truth = []; e.lc = 0; e.oc = 0; e.touch = H.series(); e.batch = H.series(); e.hi = new Set(); e.re = new Set();
    e.dr = { ...e.sim.p }; e.last = { ...e.sim.p }; e.lastT = { ...e.sim.p }; e.trav = 0; e.g.add(e.dr); e.truth.push({ ...e.sim.p });
    if (p.mode === 'pgo') { let n = 0; while (e.sim.ri < e.sim.route.length && n++ < 6000) this.adv(e, true); e.phase = 1; e.chi.push(e.g.chi2()); this.ate(e); }
  },
  adv(e, batch) {
    const p = e.p, u = e.sim.step(), k = 0.012 * p.an, o = e.sim.odo(u, [k, k * 0.2, k * 0.15, k * 0.5]);
    e.dr = H.motion(e.dr, o.v, o.w, o.dt); e.trav += abs(o.v * o.dt) + 0.15 * abs(o.w * o.dt);
    if (e.trav < p.sp || e.g.p.length > 170) return false; e.trav = 0;
    const g = e.g, i = g.p.length - 1, z = H.rel(e.last, e.dr), j = g.add(H.oplus(g.p[i], z)); e.last = { ...e.dr }; e.truth.push({ ...e.sim.p });
    g.edge(i, j, z, [1 / 0.05, 1 / 0.05, 1 / (2 * D)]);
    // loop closures: revisit a place seen long ago
    const T = e.truth[j]; let added = 0;
    for (let a = 0; a < j - 12 && added < 1; a++) { const q = e.truth[a]; if (hypot(q.x - T.x, q.y - T.y) < 0.45 && e.r() < p.lc) { let zz = H.rel(q, T); zz = { x: zz.x + e.r.n(0.02), y: zz.y + e.r.n(0.02), th: zz.th + e.r.n(D) }; let out = false; if (e.r() < p.out) { zz = { x: e.r.u(-0.6, 0.6), y: e.r.u(-0.6, 0.6), th: e.r.u(-PI, PI) }; out = true; e.oc++; } g.edge(a, j, zz, [1 / 0.03, 1 / 0.03, 1 / (1.5 * D)], { lc: true, out, rob: p.kern, k: 2 }); added++; e.lc++; } }
    if (!batch) this.inc(e, j, added);
    return true;
  },
  inc(e, j, newLc) {
    const g = e.g, before = g.p.map(q => ({ ...q })); let lo = j - 1; for (const ed of g.e) if (ed.j === j && ed.lc) lo = min(lo, ed.i);
    for (let k = 0; k < (newLc ? 4 : 1); k++) g.step(newLc ? 1e-4 : 0);
    e.re = new Set(); for (let a = lo; a <= j; a++) e.re.add(a); e.hi = new Set(); g.p.forEach((q, i) => { if (hypot(q.x - before[i].x, q.y - before[i].y) > e.p.thr) e.hi.add(i); });
    e.touch.push(new Set([...e.re, ...e.hi]).size); // variables touched: the union of relinearised and re-eliminated ones
    e.batch.push(g.p.length); e.chi.push(g.chi2()); this.ate(e);
  },
  ate(e) { let s = 0; e.g.p.forEach((q, i) => { s += (q.x - e.truth[i].x) ** 2 + (q.y - e.truth[i].y) ** 2; }); e.ate.push(sqrt(s / e.g.p.length)); },
  step(e) {
    const p = e.p;
    if (p.mode === 'isam') { this.adv(e, false); if (e.g.p.length > 170) { this.init(e); } return; }
    e.cnt++;
    if (e.phase === 1 && e.cnt > 50) { e.phase = 2; e.cnt = 0; }
    if (e.phase === 2 && e.cnt % 14 === 0) { const r = p.solver === 'lm' ? e.g.stepLM() : e.g.step(0); e.iter++; e.chi.push(e.g.chi2()); this.ate(e); if ((r.ok !== false && r.dx < 1e-3) || e.iter >= 15) { e.phase = 3; e.cnt = 0; } }
    if (e.phase === 3 && e.cnt > 160) { e.seed += 1; const s = e.seed; e.r = H.rng(s * 31); e.sim = new H.Sim(e.w, s, {}); this.init(e); }
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, -0.5, -0.5, w.w + 0.5, w.h + 0.5), c = g.ctx, G = e.g;
    H.dMaze(g, v, w, { a: 0.25 }); H.dPath(g, v, e.truth, g.c.a('ink', 0.55), 1.2);
    for (const ed of G.e) { if (!ed.lc) continue; const a = G.p[ed.i], b = G.p[ed.j], al = 0.25 + 0.75 * ed.wr; c.strokeStyle = ed.out ? g.c.a('red', al) : g.c.a('teal', al); c.lineWidth = 1.6; c.setLineDash(ed.out ? [4, 3] : []); c.beginPath(); c.moveTo(v.X(a.x), v.Y(a.y)); c.lineTo(v.X(b.x), v.Y(b.y)); c.stroke(); } c.setLineDash([]);
    H.dPath(g, v, G.p, g.c.acc, 1.8); c.fillStyle = g.c.acc; for (const q of G.p) c.fillRect(v.X(q.x) - 2, v.Y(q.y) - 2, 4, 4);
    if (e.p.mode === 'isam') { for (const i of e.re) { const q = G.p[i]; c.strokeStyle = g.c.blue; c.lineWidth = 1.5; c.beginPath(); c.arc(v.X(q.x), v.Y(q.y), 5, 0, TAU); c.stroke(); } H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); }
    if (e.p.mode === 'pgo') H.text(g, e.phase === 1 ? 'Initial guess from odometry' : e.phase === 2 ? `Optimising: iteration ${e.iter}` : 'Converged', m.x + 12, m.y + 22, { col: g.c.mut });
    const rr = H.rows(s, 2);
    if (e.p.mode === 'isam') H.plot(g, rr[0], [{ d: e.batch.d, c: 'mut', l: 'batch: all poses' }, { d: e.touch.d, c: 'blue', l: 'iSAM2: re-eliminated + relinearised' }], { title: 'Variables touched per update', lo: 0, lab: true });
    else H.plot(g, rr[0], [{ d: e.chi.d.map(x => log(1 + x) / log(10)), c: 'acc' }], { title: 'log₁₀(1 + χ²) per iteration', lo: 0 });
    H.plot(g, rr[1], [{ d: e.ate.d, c: 'blue' }], { title: 'Trajectory error, RMSE (m)', lo: 0 });
  },
  stats(e) { return [['Poses', e.g.p.length], ['Loop closures', e.lc + (e.oc ? ` (${e.oc} wrong)` : '')], ['χ²', H.fmt(e.chi.d.at(-1) || 0)], ['Trajectory RMSE', ((e.ate.d.at(-1) || 0) * 100).toFixed(1) + ' cm']]; },
  leg: e => [['ink', 'True trajectory'], ['acc', 'Pose-graph estimate'], ['teal', 'Loop-closure constraints'], ['red', 'Wrong loop closures', 'd']].concat(e && e.p.mode === 'isam' ? [['blue', 'Re-eliminated by the last update', 'o']] : []),
});

/* =============== 2D bundle adjustment (bearing cameras) =============== */
H.eng('ba2d', {
  P: { ncam: 6, npt: 40, px: 0.5, init: 1, out: 0, kern: 'none', f: 80, W: 160 },
  init(e) {
    const p = e.p, r = e.r; e.cams = []; e.pts = []; e.obs = []; e.it = 0; e.cnt = 0; e.phase = 0; e.rms = H.series();
    for (let i = 0; i < p.npt; i++) e.pts.push({ x: r.u(-2.4, 2.4), y: r.u(1.6, 4.2) });
    for (let i = 0; i < p.ncam; i++) { const x = -2 + 4 * i / max(1, p.ncam - 1); e.cams.push({ x, y: r.u(-0.3, 0.3), th: PI / 2 + r.n(0.25) - x * 0.12 }); }
    const ns = new H.NLS(); e.ns = ns; e.cv = e.cams.map((c2, i) => ns.add([c2.x + (i > 1 ? r.n(0.25 * p.init) : 0), c2.y + (i > 1 ? r.n(0.25 * p.init) : 0), c2.th + (i > 1 ? r.n(4 * D * p.init) : 0)], i < 2, [2]));
    e.pv = e.pts.map(q => ns.add([q.x + r.n(0.35 * p.init), q.y + r.n(0.35 * p.init)]));
    const f = p.f, W = p.W;
    e.cams.forEach((c2, ci) => e.pts.forEach((q, pi) => { const [cx, cy] = H.itf(c2, q.x, q.y); if (cx < 0.2) return; let u = f * cy / cx + W / 2; if (u < 0 || u >= W) return; let out = false; if (r() < p.out) { u = r() * W; out = true; } u += r.n(p.px); e.obs.push({ ci, pi, u, out });
      ns.fac([e.cv[ci], e.pv[pi]], xs => { const c3 = xs[0], P = xs[1], dx = P[0] - c3[0], dy = P[1] - c3[1], cc = cos(c3[2]), ss = sin(c3[2]), X = cc * dx + ss * dy, Y = -ss * dx + cc * dy; return [f * Y / max(X, 0.05) + W / 2 - u]; }, 1, p.kern === 'none' ? null : { t: p.kern, k: (p.kern === 'huber' ? 1.345 : 2.385) * p.px }); })); // kernel width scales with the pixel noise (the usual 95%-efficiency constants), so inliers stay inliers at any noise level
    e.rms.push(this.rms(e));
  },
  rms(e) { let s = 0, n = 0; e.ns.f.forEach((f, k) => { if (e.obs[k].out) return; const r = f.res(f.vars.map(i => e.ns.v[i].x)); s += r[0] * r[0]; n++; }); e.perr = H.mean(e.pts.map((q, i) => { const x = e.ns.v[e.pv[i]].x; return hypot(x[0] - q.x, x[1] - q.y); })); return sqrt(s / max(n, 1)); },
  step(e) { e.cnt++; if (e.phase === 0 && e.cnt > 40) { e.phase = 1; e.cnt = 0; } if (e.phase === 1 && e.cnt % 12 === 0) { const r = e.ns.step(true); e.it++; e.rms.push(this.rms(e)); if ((r.ok && r.dx < 1e-6) || e.it > 25) { e.phase = 2; e.cnt = 0; } } if (e.phase === 2 && e.cnt > 150) { e.r = H.rng(e.seed + e.t); this.init(e); } },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.36), v = H.view(m, -3, -0.9, 3, 4.6), c = g.ctx, p = e.p, ns = e.ns;
    c.fillStyle = g.c.a('ink', 0.5); for (const q of e.pts) { c.beginPath(); c.arc(v.X(q.x), v.Y(q.y), 2.5, 0, TAU); c.fill(); }
    for (const o of e.obs) { const C = ns.v[e.cv[o.ci]].x, b = atan2(o.u - p.W / 2, p.f), a = C[2] + b; c.strokeStyle = o.out ? g.c.a('red', 0.4) : g.c.a('blue', 0.18); c.lineWidth = 1; c.beginPath(); c.moveTo(v.X(C[0]), v.Y(C[1])); c.lineTo(v.X(C[0] + 5 * cos(a)), v.Y(C[1] + 5 * sin(a))); c.stroke(); }
    for (const i of e.pv) { const P = ns.v[i].x; c.fillStyle = g.c.acc; c.fillRect(v.X(P[0]) - 2.5, v.Y(P[1]) - 2.5, 5, 5); }
    e.cams.forEach((t, i) => { const C = ns.v[e.cv[i]].x; for (const [q, col] of [[t, g.c.a('ink', 0.5)], [{ x: C[0], y: C[1], th: C[2] }, i < 2 ? g.c.ink : g.c.acc]]) { const a = q.th, L2 = 0.35; c.strokeStyle = col; c.lineWidth = 1.8; c.beginPath(); c.moveTo(v.X(q.x), v.Y(q.y)); c.lineTo(v.X(q.x + L2 * cos(a - PI / 4) * 1.4), v.Y(q.y + L2 * sin(a - PI / 4) * 1.4)); c.lineTo(v.X(q.x + L2 * cos(a + PI / 4) * 1.4), v.Y(q.y + L2 * sin(a + PI / 4) * 1.4)); c.closePath(); c.stroke(); } });
    H.text(g, e.phase === 0 ? 'Perturbed initial guess' : e.phase === 1 ? `Levenberg–Marquardt iteration ${e.it}` : 'Converged', m.x + 12, m.y + 22, { col: g.c.mut });
    const rr = H.rows(s, 2), bx = H.box(g, rr[0], 'Image rows: observed (blue) vs reprojected (orange)'), nc = e.cams.length, rh = bx.h / nc;
    for (let ci = 0; ci < nc; ci++) { const y = bx.y + rh * (ci + 0.5); c.strokeStyle = g.c.line; c.beginPath(); c.moveTo(bx.x, y); c.lineTo(bx.x + bx.w, y); c.stroke(); for (const o of e.obs) { if (o.ci !== ci) continue; const C = ns.v[e.cv[ci]].x, P = ns.v[e.pv[o.pi]].x, [X, Y] = H.itf({ x: C[0], y: C[1], th: C[2] }, P[0], P[1]), uh = p.f * Y / max(X, 0.05) + p.W / 2, ox = bx.x + bx.w * o.u / p.W, px2 = bx.x + bx.w * H.clamp(uh, -10, p.W + 10) / p.W; c.strokeStyle = g.c.a('red', 0.6); c.beginPath(); c.moveTo(ox, y); c.lineTo(px2, y); c.stroke(); c.fillStyle = o.out ? g.c.red : g.c.blue; c.fillRect(ox - 1, y - 6, 2, 12); c.fillStyle = g.c.acc; c.beginPath(); c.arc(px2, y, 2.5, 0, TAU); c.fill(); } }
    H.plot(g, rr[1], [{ d: e.rms.d, c: 'acc' }], { title: 'Inlier RMS reprojection error (px)', lo: 0 });
  },
  stats(e) { return [['Cameras', e.cams.length], ['Points', e.pts.length], ['Observations', e.obs.length + (e.p.out ? ` (${e.obs.filter(o => o.out).length} outliers)` : '')], ['Iteration', e.it], ['Inlier RMS reprojection', (e.rms.d.at(-1) || 0).toFixed(2) + ' px'], ['Mean point error', ((e.perr || 0) * 100).toFixed(1) + ' cm']]; },
  leg: [['ink', 'True points and cameras (first two fixed)'], ['acc', 'Estimated points and cameras'], ['blue', 'Observation rays', 's'], ['red', 'Reprojection residuals']],
});

/* =============== factor graph with switchable factor types =============== */
H.eng('factorgraph', {
  P: { odo: true, lmk: true, gps: false, prior: true, so: 0.08, sg: 0.5, sl: 0.1, np: 16 },
  init(e) {
    const p = e.p, r = e.r; e.T = []; let q = { x: -3, y: 1.5, th: -0.2 }; for (let i = 0; i < p.np; i++) { e.T.push(q); q = H.motion(q, 0.55, 0.32 * sin(i * 0.4) - 0.12, 1); }
    e.LM = [[-1.5, -0.8], [0.8, -1.4], [2.6, 0.6], [0.2, 2.2], [-2.2, 2.8], [3, -2]].map(a => ({ x: a[0], y: a[1] }));
    e.meas = { odo: [], lm: [], gps: [] }; for (let i = 1; i < p.np; i++) { const z = H.rel(e.T[i - 1], e.T[i]); e.meas.odo.push({ x: z.x + r.n(p.so), y: z.y + r.n(p.so), th: z.th + r.n(p.so * 0.5) }); }
    e.T.forEach((t, i) => { e.LM.forEach((l, j) => { const d = hypot(l.x - t.x, l.y - t.y); if (d < 3.2) e.meas.lm.push({ i, j, r: d + r.n(p.sl), b: H.wrap(atan2(l.y - t.y, l.x - t.x) - t.th + r.n(p.sl * 0.3)) }); }); if (i % 3 === 0) e.meas.gps.push({ i, x: t.x + r.n(p.sg), y: t.y + r.n(p.sg) }); });
    e.k = 1; e.cnt = 0; this.solve(e);
  },
  solve(e) {
    const p = e.p, n = e.k, ns = new H.NLS(); e.ns = ns; let q = { x: -3, y: 1.5, th: -0.2 }; e.xv = []; const est = [q];
    for (let i = 0; i < n; i++) { if (i) { q = H.oplus(q, e.meas.odo[i - 1]); } e.xv.push(ns.add([q.x, q.y, q.th], false, [2])); }
    const usedL = new Set(e.meas.lm.filter(z => z.i < n).map(z => z.j)); e.lv = {}; for (const j of usedL) { const z = e.meas.lm.find(z2 => z2.j === j && z2.i < n), x = ns.v[e.xv[z.i]].x; e.lv[j] = ns.add([x[0] + z.r * cos(x[2] + z.b), x[1] + z.r * sin(x[2] + z.b)]); }
    e.F = [];
    const T0 = e.T[0]; if (p.prior) { ns.fac([e.xv[0]], H.R.prior([T0.x, T0.y, T0.th]), [1 / 0.05, 1 / 0.05, 1 / 0.02]); e.F.push({ t: 'prior', v: [0] }); }
    for (let i = 0; i < n; i++) ns.fac([e.xv[i]], xs => [xs[0][0] - est[0].x, xs[0][1] - est[0].y, H.wrap(xs[0][2] - est[0].th)], 1e-3);
    for (const j in e.lv) ns.fac([e.lv[j]], xs => [xs[0][0], xs[0][1]], 1e-3);
    if (p.odo) for (let i = 1; i < n; i++) { ns.fac([e.xv[i - 1], e.xv[i]], H.R.between(e.meas.odo[i - 1]), [1 / p.so, 1 / p.so, 2 / p.so]); e.F.push({ t: 'odo', v: [i - 1, i] }); }
    if (p.lmk) for (const z of e.meas.lm) if (z.i < n) { ns.fac([e.xv[z.i], e.lv[z.j]], H.R.rb(z), [1 / p.sl, 1 / (p.sl * 0.3)]); e.F.push({ t: 'lm', v: [z.i], l: z.j }); }
    if (p.gps) for (const z of e.meas.gps) if (z.i < n) { ns.fac([e.xv[z.i]], H.R.pos([z.x, z.y]), 1 / p.sg); e.F.push({ t: 'gps', v: [z.i] }); }
    ns.solve(20); e.cov = ns.cov([...e.xv, ...Object.values(e.lv)]); e.chi = ns.cost();
  },
  step(e) { e.cnt++; if (e.cnt % 26 === 0) { if (e.k < e.p.np) { e.k++; this.solve(e); } else if (e.cnt > 26 * (e.p.np + 6)) { e.r = H.rng(e.seed + e.t); this.init(e); } } },
  set(e) { this.solve(e); },
  draw(e, g) {
    const v = H.view({ x: 0, y: 0, w: g.W, h: g.H }, -4.4, -3, 4.6, 4.2), c = g.ctx, ns = e.ns, X = i => ns.v[e.xv[i]].x, Lp = j => ns.v[e.lv[j]].x;
    H.dPath(g, v, e.T, g.c.a('ink', 0.4), 1.2, [4, 4]); c.fillStyle = g.c.a('ink', 0.4); for (const l of e.LM) c.fillRect(v.X(l.x) - 3, v.Y(l.y) - 3, 6, 6);
    const fpos = f => { if (f.t === 'odo') { const a = X(f.v[0]), b = X(f.v[1]); return [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]; } if (f.t === 'lm') { const a = X(f.v[0]), b = Lp(f.l); return [a[0] * 0.55 + b[0] * 0.45, a[1] * 0.55 + b[1] * 0.45]; } const a = X(f.v[0]); return f.t === 'gps' ? [a[0] + 0.25, a[1] - 0.35] : [a[0] - 0.35, a[1] - 0.25]; };
    for (const f of e.F) { const [fx, fy] = fpos(f), col = { odo: g.c.ink, lm: g.c.blue, gps: g.c.teal, prior: g.c.red }[f.t]; c.strokeStyle = col; c.globalAlpha = 0.7; c.lineWidth = 1.2; c.beginPath(); for (const i of f.v) { const a = X(i); c.moveTo(v.X(fx), v.Y(fy)); c.lineTo(v.X(a[0]), v.Y(a[1])); } if (f.t === 'lm') { const b = Lp(f.l); c.moveTo(v.X(fx), v.Y(fy)); c.lineTo(v.X(b[0]), v.Y(b[1])); } c.stroke(); c.globalAlpha = 1; c.fillStyle = col; c.fillRect(v.X(fx) - 3.5, v.Y(fy) - 3.5, 7, 7); }
    const cap = P => { if (!P) return null; const k = min(1, 2.5 / (P[0][0] + P[1][1])); return [[P[0][0] * k, P[0][1] * k], [P[1][0] * k, P[1][1] * k]]; };
    e.xv.forEach((id, i) => { const x = X(i), P = cap(e.cov[id]); if (P) H.dEll(g, v, x[0], x[1], P[0][0], P[0][1], P[1][1], g.c.acc, 2, g.c.a('acc', 0.08), 1.4); c.fillStyle = g.c.panel; c.strokeStyle = g.c.acc; c.lineWidth = 2; c.beginPath(); c.arc(v.X(x[0]), v.Y(x[1]), 7, 0, TAU); c.fill(); c.stroke(); });
    for (const j in e.lv) { const x = Lp(j), P = cap(e.cov[e.lv[j]]); if (P) H.dEll(g, v, x[0], x[1], P[0][0], P[0][1], P[1][1], g.c.blue, 2, null, 1.2); c.fillStyle = g.c.panel; c.strokeStyle = g.c.blue; c.lineWidth = 2; c.beginPath(); c.arc(v.X(x[0]), v.Y(x[1]), 6, 0, TAU); c.fill(); c.stroke(); }
  },
  stats(e) { const sd = e.xv.map(id => e.cov[id] ? sqrt(e.cov[id][0][0] + e.cov[id][1][1]) : 0); return [['Pose variables', e.k], ['Landmark variables', Object.keys(e.lv).length], ['Factors', e.F.length], ['Mean pose σ', (H.mean(sd) * 100).toFixed(0) + ' cm'], ['χ²', H.fmt(e.chi)]]; },
  leg: [['acc', 'Pose variables (circles) with 2σ'], ['blue', 'Landmark variables and range–bearing factors'], ['ink', 'Odometry factors (squares)'], ['teal', 'GPS factors'], ['red', 'Prior factor']],
});

/* =============== LiDAR graph SLAM: Karto, Cartographer, SLAM Toolbox, RTAB-Map =============== */
const desc = pts => { const h = new Float64Array(10); for (const q of pts) { const d = hypot(q[0], q[1]); h[min(9, floor(d / 0.4))]++; } const s = h.reduce((a, b) => a + b, 0) || 1; return h.map(x => x / s); };
const dsim = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += min(a[i], b[i]); return s; };
H.desc = desc; H.dsim = dsim;
const MAXN = 1000;
H.eng('lidarslam', {
  sim: true, P: { cols: 7, rows: 6, braid: 0.4, an: 1.5, beams: 120, maxR: 3.5, res: 0.05, kd: 0.35, win: 0.2, lcr: 1.5, lcs: 0.55, sub: 10, wm: 30, stm: 6, life: 3, mode: 'karto' },
  init(e) {
    const p = e.p; e.g = new PG(); e.N = []; e.sub = []; e.dr = { ...e.sim.p }; e.odoLast = { ...e.sim.p }; e.lc = 0; e.lcTry = 0; e.ms = 0; e.err = H.err(); e.ref = null; e.resp = null; e.pruned = 0; e.ltm = 0; e.ret = 0; e.flash = 0;
    this.node(e, { ...e.sim.p }, true);
  },
  node(e, pose, first) {
    const p = e.p, sc = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, 0.015), pts = H.scanPts(sc, 2), id = first ? e.g.add(pose) : e.g.add(pose);
    const n = { id, pts, d: desc(pts), truth: { ...e.sim.p }, mem: 'stm', gone: false, sm: floor(id / p.sub), t: e.t }; e.N.push(n); return n;
  },
  step(e) {
    const p = e.p, u = e.sim.step(), k = 0.015 * p.an, o = e.sim.odo(u, [k, k * 0.2, k * 0.6, k * 1.4]);
    e.dr = H.motion(e.dr, o.v, o.w, o.dt); const dz = H.rel(e.odoLast, e.dr); if (e.flash) e.flash--;
    if (hypot(dz.x, dz.y) < p.kd && abs(dz.th) < 25 * D) return;
    const t0 = performance.now(), g = e.g, last = e.N[e.N.length - 1], pred = H.oplus(g.p[last.id], dz);
    // front end: match the new scan against recent scans (Karto, Toolbox, RTAB) or the current submap (Cartographer)
    const sc = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, 0.015), pts = H.scanPts(sc, 2);
    const refN = p.mode === 'carto' ? e.N.filter(n => n.sm === floor(e.N.length / p.sub) || n.sm === floor(e.N.length / p.sub) - 1).slice(-p.sub) : e.N.slice(-6), ref = [];
    for (const n of refN) { if (n.gone) continue; for (const q of H.xf(g.p[n.id], n.pts)) ref.push(q); }
    const G = H.lookup(ref, p.res, 0.6), mt = H.match(G, pts, pred, p.win, 6 * D, p.res); e.resp = mt;
    const pose = mt.s > 0.25 ? { x: mt.x, y: mt.y, th: mt.th } : pred, id = g.add(pose); e.odoLast = { ...e.dr };
    const n = { id, pts, d: desc(pts), truth: { ...e.sim.p }, mem: 'stm', gone: false, sm: floor(id / p.sub), t: e.t }; e.N.push(n);
    g.edge(last.id, id, H.rel(g.p[last.id], pose), [1 / 0.04, 1 / 0.04, 1 / (1.5 * D)]);
    // memory management (RTAB-Map)
    if (p.mode === 'rtab') { e.N.forEach((q, i) => { if (q.mem === 'stm' && i < e.N.length - p.stm) q.mem = 'wm'; }); const wm = e.N.filter(q => q.mem === 'wm').sort((a, b) => (a.acc ?? a.t) - (b.acc ?? b.t)); while (wm.length > p.wm) { const o2 = wm.shift(); o2.mem = 'ltm'; e.ltm++; } } // evict the least recently used node, so retrieved nodes stay in working memory
    // lifelong pruning (SLAM Toolbox): drop old scans in places that are already densely covered
    if (p.mode === 'toolbox') { const near = e.N.filter(q => !q.gone && q !== n && hypot(g.p[q.id].x - pose.x, g.p[q.id].y - pose.y) < 0.35); if (near.length > p.life) { near.sort((a, b) => a.t - b.t); near[0].gone = true; e.pruned++; } }
    // loop closure
    const cands = e.N.filter(q => q.id < id - 15 && !q.gone && (p.mode !== 'rtab' || q.mem === 'wm') && (p.mode === 'rtab' ? dsim(q.d, n.d) > 0.75 : hypot(g.p[q.id].x - pose.x, g.p[q.id].y - pose.y) < p.lcr));
    if (cands.length && id - (e.lastLc || -99) >= 4 && id % 2 === 0) {
      cands.sort((a, b) => hypot(g.p[a.id].x - pose.x, g.p[a.id].y - pose.y) - hypot(g.p[b.id].x - pose.x, g.p[b.id].y - pose.y));
      const c0 = cands[0], refPts = []; const group = p.mode === 'carto' ? e.N.filter(q => q.sm === c0.sm && !q.gone) : e.N.filter(q => abs(q.id - c0.id) <= 2 && !q.gone);
      for (const q of group) for (const pt of H.xf(g.p[q.id], q.pts)) refPts.push(pt);
      const G2 = H.lookup(refPts, p.res * 1.4, 1), m2 = H.match(G2, pts, pose, 0.6, 18 * D, p.res * 1.4); e.lcTry++;
      if (m2.s > p.lcs) {
        g.edge(c0.id, id, H.rel(g.p[c0.id], { x: m2.x, y: m2.y, th: m2.th }), [1 / 0.05, 1 / 0.05, 1 / (2 * D)], { lc: true, rob: 'cauchy', k: 1.5 }); e.lc++; e.flash = 30; e.lastLc = id;
        g.solve(4); e.flashTxt = null;
        if (p.mode === 'rtab') { c0.acc = e.t; for (const q of e.N) if (q.mem === 'ltm' && abs(q.id - c0.id) < 6) { q.mem = 'wm'; q.acc = e.t; e.ret++; } }
      }
    }
    e.err.push(hypot(pose.x - e.sim.p.x, pose.y - e.sim.p.y)); e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
    // keep a long run responsive: past MAXN scans the graph, matching and drawing get slow, so start a fresh map from here
    if (e.N.length >= MAXN) { const rs = (e.restarts || 0) + 1; this.init(e); e.restarts = rs; e.flash = 60; e.flashTxt = `The map reached ${MAXN} scans, so a new map was started`; }
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.28), w = e.w, v = e.v = H.view(m, -0.4, -0.4, w.w + 0.4, w.h + 0.4), c = g.ctx, G = e.g, p = e.p;
    H.dMaze(g, v, w, { a: 0.15 });
    const cols = ['acc', 'blue', 'teal', 'gold', 'plum', 'red'], dk = 2 * max(1, ceil(e.N.length / 250)); // on a long run draw fewer points per scan: overlapping scans fill the gaps
    for (const n of e.N) { if (n.gone) continue; const P = G.p[n.id], col = p.mode === 'carto' ? g.c.a(cols[n.sm % cols.length], 0.75) : p.mode === 'rtab' ? (n.mem === 'ltm' ? g.c.a('mut', 0.35) : n.mem === 'stm' ? g.c.a('acc', 0.85) : g.c.a('ink', 0.7)) : g.c.a('ink', 0.7); c.fillStyle = col; const cc = cos(P.th), ss = sin(P.th); for (let i = n.id % dk; i < n.pts.length; i += dk) { const q = n.pts[i]; c.fillRect(v.X(P.x + cc * q[0] - ss * q[1]) - 1, v.Y(P.y + ss * q[0] + cc * q[1]) - 1, 2, 2); } }
    for (const ed of G.e) if (ed.lc) { const a = G.p[ed.i], b = G.p[ed.j]; c.strokeStyle = g.c.a('teal', 0.4 + 0.6 * ed.wr); c.lineWidth = 1.6; c.beginPath(); c.moveTo(v.X(a.x), v.Y(a.y)); c.lineTo(v.X(b.x), v.Y(b.y)); c.stroke(); }
    H.dPath(g, v, G.p, g.c.acc, 1.5); c.fillStyle = g.c.acc; for (const n of e.N) { if (n.gone) continue; const q = G.p[n.id]; c.fillRect(v.X(q.x) - 1.8, v.Y(q.y) - 1.8, 3.6, 3.6); }
    if (p.mode === 'toolbox') { c.strokeStyle = g.c.a('red', 0.6); for (const n of e.N) if (n.gone) { const q = G.p[n.id]; c.beginPath(); c.moveTo(v.X(q.x) - 3, v.Y(q.y) - 3); c.lineTo(v.X(q.x) + 3, v.Y(q.y) + 3); c.stroke(); } }
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); if (e.flash) H.text(g, e.flashTxt || 'Loop closed: graph re-optimised', m.x + 12, m.y + 22, { col: g.c.teal, w: 600 });
    const rr = H.rows(s, 2);
    if (e.resp && e.resp.resp) { const nt = e.resp.nt * 2 + 1, R = e.resp.resp; let mx = 0; for (const x of R) mx = max(mx, x); H.heat(g, rr[0], nt, nt, (i, j) => (R[(nt - 1 - i) * nt + j] || 0) / (mx || 1), { title: 'Scan-match response' }); }
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Pose error at new nodes (m)', lo: 0 });
  },
  stats(e) { const p = e.p, o = [['Nodes', e.N.length], ['Loops accepted / tried', `${e.lc} / ${e.lcTry}`], ['Pose error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(0) + ' cm'], ['Match time', e.ms.toFixed(1) + ' ms']]; if (p.mode === 'carto') o.splice(1, 0, ['Submaps', floor(e.N.length / p.sub) + 1]); if (p.mode === 'toolbox') o.splice(1, 0, ['Pruned scans', e.pruned]); if (p.mode === 'rtab') o.splice(1, 0, ['In long-term memory', e.N.filter(n => n.mem === 'ltm').length]); return o; },
  leg: e => { const m = e && e.p.mode; return m === 'carto' ? [['acc', 'Submaps (one colour each)', 's'], ['teal', 'Loop-closure constraints'], ['ink', 'True robot']] : m === 'rtab' ? [['acc', 'Short-term memory', 's'], ['ink', 'Working memory', 's'], ['mut', 'Long-term memory (not searched)', 's'], ['teal', 'Loop closures']] : m === 'toolbox' ? [['ink', 'Scans in the map', 's'], ['red', 'Pruned redundant scans'], ['teal', 'Loop closures'], ['acc', 'Pose graph']] : [['ink', 'Scans placed at graph poses', 's'], ['acc', 'Pose graph'], ['teal', 'Loop closures']]; },
});

/* =============== loop closure and place recognition =============== */
H.eng('loop', {
  sim: true, P: { cols: 8, rows: 6, braid: 0.4, an: 1.8, kd: 0.4, thr: 0.85, gap: 16, gate: 2, verify: true, vthr: 0.5, kern: 'cauchy', desc: 'sc', rings: 6, sect: 24, voc: 64, tfidf: true, K: 8, app: 0.2, cons: 1 },
  init(e) { e.g = new PG(); e.K = []; e.dr = { ...e.sim.p }; e.last = { ...e.sim.p }; e.tp = 0; e.fp = 0; e.fn = 0; e.rej = 0; e.flash = 0; e.df = {}; e.streak = 0; e.vlC = null; e.hT = new Float64Array(26); e.hF = new Float64Array(26); this.key(e, true); },
  descr(e, sc) {
    const p = e.p;
    if (p.desc === 'sc') { const R = p.rings, S = p.sect, M = new Float64Array(R * S); for (let i = 0; i < sc.z.length; i++) { const z = sc.z[i]; if (!(z < sc.maxR)) continue; const r = min(R - 1, floor(z / sc.maxR * R)), s = floor(((sc.a[i] + PI) / TAU) * S) % S; M[r * S + s] = max(M[r * S + s], z); } return { M, R, S }; }
    const pose = e.sim.p, f = e.w.feats.filter(q => hypot(q.x - pose.x, q.y - pose.y) < 3 && (q.nx * (pose.x - q.x) + q.ny * (pose.y - q.y)) > 0 && e.w.sees(pose.x, pose.y, q.x, q.y, 0.04));
    if (p.desc === 'bow') { const v = new Float64Array(p.voc); for (const q of f) { v[(q.id * 2654435761 >>> 0) % p.voc] += 1; if (e.r() < p.app) v[e.r.int(p.voc)] += 1; } return { v, words: f.length }; }
    // NetVLAD-style: 8-D local descriptors softly assigned to K centres, residuals summed
    if (!e.vlC) { const r = H.rng(99); e.vlC = []; for (let k = 0; k < p.K; k++) e.vlC.push(Array.from({ length: 8 }, () => r.n())); }
    const V = new Float64Array(p.K * 8); for (const q of f) { const r = H.rng(q.id + 7), x = Array.from({ length: 8 }, () => r.n() + e.r.n(p.app * 2)); const ds = e.vlC.map(c => c.reduce((s, cv, i) => s + (x[i] - cv) ** 2, 0)), mn = min(...ds), ws = ds.map(d => exp(-(d - mn) / 2)), sw = ws.reduce((a, b) => a + b, 0); e.vlC.forEach((c, k) => { for (let i = 0; i < 8; i++) V[k * 8 + i] += ws[k] / sw * (x[i] - c[i]); }); }
    for (let k = 0; k < p.K; k++) { let s = 0; for (let i = 0; i < 8; i++) s += V[k * 8 + i] ** 2; s = sqrt(s) || 1; for (let i = 0; i < 8; i++) V[k * 8 + i] /= s; } let s = 0; for (const x of V) s += x * x; s = sqrt(s) || 1; return { V: V.map(x => x / s) };
  },
  sim2(e, a, b) {
    const p = e.p;
    if (p.desc === 'sc') { const { R, S } = a; let best = 0, bs = 0; for (let sh = 0; sh < S; sh++) { let tot = 0, n = 0; for (let j = 0; j < S; j++) { let dot = 0, na = 0, nb = 0; for (let i = 0; i < R; i++) { const x = a.M[i * S + j], y = b.M[i * S + (j + sh) % S]; dot += x * y; na += x * x; nb += y * y; } if (na > 0 && nb > 0) { tot += dot / sqrt(na * nb); n++; } } const sv = n ? tot / S : 0; if (sv > best) { best = sv; bs = sh; } } return { s: best, sh: bs * TAU / S }; }
    if (p.desc === 'bow') { const N = e.K.length + 1, w = x => { const o = new Float64Array(x.length); let s = 0; for (let i = 0; i < x.length; i++) { const idf = p.tfidf ? log(N / (1 + (e.df[i] || 0))) : 1; o[i] = x[i] * max(idf, 0.05); s += abs(o[i]); } return o.map(q => q / (s || 1)); }; const A = w(a.v), B = w(b.v); let d = 0; for (let i = 0; i < A.length; i++) d += abs(A[i] - B[i]); return { s: 1 - d / 2, sh: 0 }; }
    let d = 0; for (let i = 0; i < a.V.length; i++) d += a.V[i] * b.V[i]; return { s: d, sh: 0 };
  },
  key(e, first) {
    const p = e.p, sc = e.sim.scan(e.sim.p, 120, TAU, 3.5, 0.015), ds = this.descr(e, sc), pts = H.scanPts(sc, 2), g = e.g;
    if (p.desc === 'bow') ds.v.forEach((x, i) => { if (x > 0) e.df[i] = (e.df[i] || 0) + 1; });
    const pose = first ? { ...e.sim.p } : H.oplus(g.p[g.p.length - 1], H.rel(e.last, e.dr)), id = first ? g.add(pose) : g.add(pose);
    if (!first) g.edge(id - 1, id, H.rel(e.last, e.dr), [1 / 0.04, 1 / 0.04, 1 / (1.5 * D)]); e.last = { ...e.dr };
    const k = { id, ds, pts, truth: { ...e.sim.p }, row: [] }; e.K.push(k);
    for (const q of e.K) k.row.push(q === k ? 1 : this.sim2(e, k.ds, q.ds).s);
    // detection
    let best = null; for (const q of e.K) { if (q.id > id - p.gap) continue; if (p.gate > 0 && hypot(g.p[q.id].x - pose.x, g.p[q.id].y - pose.y) > p.gate) continue; const s2 = k.row[q.id]; if (s2 > p.thr && (!best || s2 > best.s)) best = { q, s: s2 }; }
    for (const q of e.K) if (q.id <= id - p.gap) { const b = min(25, floor(max(0, k.row[q.id]) * 25)); (hypot(q.truth.x - k.truth.x, q.truth.y - k.truth.y) < 0.5 ? e.hT : e.hF)[b]++; }
    const truthNear = e.K.some(q => q.id < id - p.gap && hypot(q.truth.x - k.truth.x, q.truth.y - k.truth.y) < 0.5);
    e.streak = best ? e.streak + 1 : 0;
    if (best && e.streak >= p.cons) {
      const q = best.q, G2 = H.lookup(q.pts, 0.06, 0.6), sh = p.desc === 'sc' ? this.sim2(e, k.ds, q.ds).sh : 0;
      const prior = H.rel(g.p[q.id], pose), inits = p.gate > 0 ? [prior] : (p.desc === 'sc' ? [{ x: 0, y: 0, th: sh }] : [0, PI / 2, PI, -PI / 2].map(a0 => ({ x: 0, y: 0, th: a0 })));
      let m = { s: 0 }; for (const i0 of inits) { const mm = H.match(G2, pts, i0, 0.7, 25 * D, 0.06); if (mm.s > m.s) m = mm; }
      const agree = p.gate <= 0 || (abs(H.wrap(m.th - prior.th)) < 35 * D && hypot(m.x - prior.x, m.y - prior.y) < p.gate);
      if (!p.verify || (m.s > p.vthr && agree)) { const z = { x: m.x || 0, y: m.y || 0, th: m.th || 0 }, tz = H.rel(q.truth, k.truth); const isT = hypot(z.x - tz.x, z.y - tz.y) < 0.25 && abs(H.wrap(z.th - tz.th)) < 6 * D; g.edge(q.id, id, z, [1 / 0.05, 1 / 0.05, 1 / (2 * D)], { lc: true, out: !isT, rob: p.kern, k: 1.5 }); if (isT) e.tp++; else e.fp++; g.solve(6); e.flash = 25; k.det = { j: q.id, ok: isT }; }
      else e.rej++;
    } else if (truthNear) e.fn++;
  },
  step(e) { const p = e.p, u = e.sim.step(), k = 0.015 * p.an, o = e.sim.odo(u, [k, k * 0.2, k * 0.6, k * 1.4]); e.dr = H.motion(e.dr, o.v, o.w, o.dt); if (e.flash) e.flash--; const dz = H.rel(e.last, e.dr); if (hypot(dz.x, dz.y) > p.kd) { if (e.K.length >= 200) this.init(e); else this.key(e); } },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.36), w = e.w, v = e.v = H.view(m, -0.5, -0.5, w.w + 0.5, w.h + 0.5), c = g.ctx, G = e.g;
    H.dMaze(g, v, w, { a: 0.2 }); H.dPath(g, v, e.K.map(k => k.truth), g.c.a('ink', 0.5), 1.2);
    for (const ed of G.e) if (ed.lc) { const a = G.p[ed.i], b = G.p[ed.j]; c.strokeStyle = ed.out ? g.c.a('red', 0.3 + 0.7 * ed.wr) : g.c.a('teal', 0.4 + 0.6 * ed.wr); c.lineWidth = 1.8; c.setLineDash(ed.out ? [4, 3] : []); c.beginPath(); c.moveTo(v.X(a.x), v.Y(a.y)); c.lineTo(v.X(b.x), v.Y(b.y)); c.stroke(); } c.setLineDash([]);
    H.dPath(g, v, G.p, g.c.acc, 1.8);
    if (e.p.desc === 'sc' && !e.p.pr && e.K.length) { // the polar bins of the latest descriptor, drawn around the place they describe
      const K = e.K.at(-1), { M, R, S } = K.ds, q = K.truth, mr = 3.5; for (let i = 0; i < R; i++) for (let j = 0; j < S; j++) { const x = M[i * S + j]; if (!x) continue; const a0 = q.th - PI + j * TAU / S, a1 = a0 + TAU / S; c.fillStyle = g.c.a('blue', 0.12 + 0.38 * x / mr); c.beginPath(); c.arc(v.X(q.x), v.Y(q.y), mr * v.s * (i + 1) / R, -a0, -a1, true); c.arc(v.X(q.x), v.Y(q.y), mr * v.s * i / R, -a1, -a0, false); c.fill(); }
      c.strokeStyle = g.c.a('blue', 0.18); c.lineWidth = 1; for (let i = 1; i <= R; i++) { c.beginPath(); c.arc(v.X(q.x), v.Y(q.y), mr * v.s * i / R, 0, TAU); c.stroke(); } }
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); if (e.flash) H.text(g, 'Loop detected, graph re-optimised', m.x + 12, m.y + 22, { col: g.c.teal, w: 600 });
    const rr = H.rows(s, 2), n = e.K.length, hb = H.heat(g, rr[0], n, n, (i, j) => j <= i ? H.clamp((e.K[i].row[j] - 0.55) / 0.4, 0, 1) : null, { title: 'Similarity: now (rows) × past' });
    for (const k of e.K) if (k.det) { c.strokeStyle = k.det.ok ? g.c.teal : g.c.red; c.lineWidth = 2; c.strokeRect(hb.ox + k.det.j * hb.cs - 2, hb.oy + k.id * hb.cs - 2, hb.cs + 4, hb.cs + 4); }
    const last = e.K[n - 1]; if (e.p.pr) { // the loop closure page: how well does the descriptor separate revisits from look-alikes, and where does the threshold cut?
      const b = H.box(g, rr[1], 'Similarity: same place / other places'), sT = e.hT.reduce((a, x) => a + x, 0) || 1, sF = e.hF.reduce((a, x) => a + x, 0) || 1, mx = max(...e.hT.map(x => x / sT), ...e.hF.map(x => x / sF), 1e-9), lo = 0.3, X = q => b.x + b.w * (q - lo) / (1 - lo), y0 = b.y + b.h - 14, hh = b.h - 18;
      for (const [d, sm, col] of [[e.hF, sF, 'red'], [e.hT, sT, 'teal']]) { c.fillStyle = g.c.a(col, 0.45); for (let i = 0; i < 25; i++) { const x0 = max(b.x, X(i / 25)), x1 = X((i + 1) / 25); if (x1 <= b.x || !d[i]) continue; const h2 = hh * d[i] / sm / mx; c.fillRect(x0, y0 - h2, x1 - x0 - 1, h2); } }
      H.mLine(g, X(e.p.thr), b.y, X(e.p.thr), y0, g.c.ink, 1.5, [4, 3]); H.text(g, '0.3', b.x, b.y + b.h, { sz: 11.5, col: g.c.mut }); H.text(g, '1', b.x + b.w, b.y + b.h, { sz: 11.5, col: g.c.mut, al: 'right' });
    } else if (e.p.desc === 'sc' && last) { const { M, R, S } = last.ds; let mx = 0; for (const x of M) mx = max(mx, x); H.heat(g, rr[1], R, S, (i, j) => M[i * S + j] / (mx || 1), { title: 'Current Scan Context', col: 'blue' }); }
    else if (last) { const vv = e.p.desc === 'bow' ? last.ds.v : last.ds.V, b = H.box(g, rr[1], e.p.desc === 'bow' ? 'Current word histogram' : 'Current VLAD vector'), nn = vv.length, mx = max(...vv.map(abs), 1e-9), bw = b.w / nn; for (let i = 0; i < nn; i++) { const hh = b.h / 2 * vv[i] / mx; c.fillStyle = g.c.blue; c.fillRect(b.x + i * bw, b.y + b.h / 2 - max(0, hh), max(1, bw - 1), abs(hh)); } }
  },
  stats(e) { const P = e.tp + e.fp; return [['Keyframes', e.K.length], ['True loops found', e.tp], ['False loops accepted', e.fp], ['Rejected by check', e.rej], ['Precision', P ? (100 * e.tp / P).toFixed(0) + '%' : '–'], ['Recall', e.tp + e.fn ? (100 * e.tp / (e.tp + e.fn)).toFixed(0) + '%' : '–']]; },
  leg: e => [['ink', 'True path'], ['acc', 'Optimised pose graph'], ['teal', 'Correct loop closures'], ['red', 'Wrong loop closures', 'd']].concat(e && e.p.desc === 'sc' && !e.p.pr ? [['blue', 'Polar bins of the latest descriptor (darker: farther)', 's']] : e && e.p.pr ? [['mut', 'Dashed line in the lower chart: detection threshold', 'd']] : []),
});
})();
