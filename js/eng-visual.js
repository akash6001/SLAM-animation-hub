/* eng-visual.js: visual and visual-inertial engines. A 1D pinhole camera, mounted 15 cm ahead of the robot's rotation centre, sees point features on the maze walls. */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot } = Math, TAU = 2 * PI, D = PI / 180, wrap = H.wrap;
const LEV = 0.15, NPX = 320;
H.camOf = p => ({ x: p.x + LEV * cos(p.th), y: p.y + LEV * sin(p.th), th: p.th });
const solve3 = (A, b) => { const a = A, d = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]); if (abs(d) < 1e-14) return [0, 0, 0]; const L = H.L; return L.mv(L.inv(A), b); };
// visible wall features: true pixel and camera-frame coordinates
H.vobs = (w, c, f, n, maxR) => {
  const out = [];
  for (const F of w.feats) {
    const dx = F.x - c.x, dy = F.y - c.y, d = hypot(dx, dy); if (d > maxR || d < 0.15) continue;
    if (-(F.nx * dx + F.ny * dy) < 0.08 * d) continue; // the wall face must face the camera
    const cc = cos(c.th), s = sin(c.th), xc = cc * dx + s * dy, yc = -s * dx + cc * dy; if (xc < 0.12) continue;
    const u = f * yc / xc + n / 2; if (u < 3 || u > n - 3 || !w.sees(c.x, c.y, F.x, F.y, 0.04)) continue;
    out.push({ fid: F.id, u, xc, yc, X: [F.x, F.y] });
  }
  return out;
};
// pixel of landmark l from camera pose x = [x, y, th]; stereo adds the right camera (baseline b along the image axis)
const pix = (x, l, f, n, b) => { const c = cos(x[2]), s = sin(x[2]), dx = l[0] - x[0], dy = l[1] - x[1], xc = max(0.05, c * dx + s * dy), yc = -s * dx + c * dy; return b ? [f * yc / xc + n / 2, f * (yc - b) / xc + n / 2] : [f * yc / xc + n / 2]; };
// motion-only Gauss–Newton with Huber weights (tracking)
const poseOnly = (x0, M, f, n, b, k, its = 8) => {
  let x = x0.slice(), cnt = 0, inl = 0;
  for (let it = 0; it < its; it++) {
    const A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], g = [0, 0, 0], c = cos(x[2]), s = sin(x[2]); cnt = 0; inl = 0;
    for (const m of M) {
      const dx = m.l[0] - x[0], dy = m.l[1] - x[1], xc = c * dx + s * dy, yc = -s * dx + c * dy; if (xc < 0.1) continue; const i2 = 1 / (xc * xc); cnt++;
      const rows = [[f * yc / xc + n / 2 - m.z, f * (s * xc + c * yc) * i2, f * (-c * xc + s * yc) * i2, -f * (xc * xc + yc * yc) * i2]];
      if (b && m.zr !== undefined) { const y2 = yc - b; rows.push([f * y2 / xc + n / 2 - m.zr, f * (s * xc + c * y2) * i2, f * (-c * xc + s * y2) * i2, -f * (xc * xc + yc * y2) * i2]); }
      if (abs(rows[0][0]) < k) inl++;
      for (const [r, j0, j1, j2] of rows) { const w = abs(r) <= k ? 1 : k / abs(r), J = [j0, j1, j2]; for (let u = 0; u < 3; u++) { g[u] += w * J[u] * r; for (let v = 0; v < 3; v++) A[u][v] += w * J[u] * J[v]; } }
    }
    if (cnt < 3) return { x: x0.slice(), n: cnt, inl: 0, ok: false };
    for (let u = 0; u < 3; u++) A[u][u] += 1e-6 * (1 + A[u][u]);
    const d = solve3(A, g.map(v => -v)); x = [x[0] + d[0], x[1] + d[1], x[2] + d[2]]; if (hypot(d[0], d[1]) < 1e-5 && abs(d[2]) < 1e-6) break;
  }
  return { x, n: cnt, inl, ok: true };
};
// two-view triangulation of bearing rays (camera poses a, b; pixels ua, ub)
const tri2 = (a, ua, b, ub, f, n) => {
  const ra = a[2] + atan2(ua - n / 2, f), rb = b[2] + atan2(ub - n / 2, f), da = [cos(ra), sin(ra)], db = [cos(rb), sin(rb)], den = da[0] * db[1] - da[1] * db[0];
  if (abs(den) < 1e-6) return null; const t = ((b[0] - a[0]) * db[1] - (b[1] - a[1]) * db[0]) / den, s2 = ((b[0] - a[0]) * da[1] - (b[1] - a[1]) * da[0]) / den;
  if (t < 0.1 || s2 < 0.1 || t > 8) return null; return { X: [a[0] + t * da[0], a[1] + t * da[1]], par: abs(wrap(ra - rb)) };
};
const kabsch = (P, Q, sim) => { // least-squares rigid (or similarity) transform mapping P onto Q
  const n = P.length; let px = 0, py = 0, qx = 0, qy = 0; for (let i = 0; i < n; i++) { px += P[i][0]; py += P[i][1]; qx += Q[i][0]; qy += Q[i][1]; } px /= n; py /= n; qx /= n; qy /= n;
  let sxx = 0, sxy = 0, sp = 0; for (let i = 0; i < n; i++) { const a = P[i][0] - px, b = P[i][1] - py, c = Q[i][0] - qx, d = Q[i][1] - qy; sxx += a * c + b * d; sxy += a * d - b * c; sp += a * a + b * b; }
  const th = atan2(sxy, sxx), s = sim ? hypot(sxx, sxy) / max(sp, 1e-9) : 1, c = cos(th), sn = sin(th);
  return { th, s, tx: qx - s * (c * px - sn * py), ty: qy - s * (sn * px + c * py), ap: q => [s * (c * q[0] - sn * q[1]) + qx - s * (c * px - sn * py), s * (sn * q[0] + c * q[1]) + qy - s * (sn * px + c * py)] };
};
const jacobiEig = (A0, n) => { // symmetric eigen-decomposition (cyclic Jacobi); returns {w, V} with A = V diag(w) Vᵀ
  const A = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => A0[i * n + j])), V = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => i === j ? 1 : 0));
  for (let sw = 0; sw < 60; sw++) { let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j]; if (off < 1e-22) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) { if (abs(A[p][q]) < 1e-300) continue; const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (abs(th) + sqrt(th * th + 1)), c = 1 / sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) { const akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; } for (let k = 0; k < n; k++) { const apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < n; k++) { const vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; } } }
  return { w: A.map((r, i) => r[i]), V };
};
H.kabsch = kabsch; H.__poseOnly = poseOnly;

/* Sparse bundle adjustment: pose-like variables plus 2D landmarks eliminated by the Schur complement (the landmark blocks are 2×2) */
class BA {
  constructor() { this.c = []; this.p = []; this.vf = []; this.df = []; this.lam = 1e-3; }
  cam(x, fx = false, ang = [2]) { this.c.push({ x: Float64Array.from(x), fx, ang }); return this.c.length - 1; }
  pt(x) { this.p.push({ x: Float64Array.from(x) }); return this.p.length - 1; }
  vis(ci, pi, z, cam, w, k) { this.vf.push({ ci, pi, z, cam, w, k }); }
  dense(cis, res) { this.df.push({ cis, res }); }
  vres(F) { const x = this.c[F.ci].x, l = this.p[F.pi].x, { f, n, b } = F.cam, c = cos(x[2]), s = sin(x[2]), dx = l[0] - x[0], dy = l[1] - x[1], xc = max(0.05, c * dx + s * dy), yc = -s * dx + c * dy, i2 = 1 / (xc * xc), w = F.w;
    const out = [[(f * yc / xc + n / 2 - F.z[0]) * w, [f * (s * xc + c * yc) * i2 * w, f * (-c * xc + s * yc) * i2 * w, -f * (xc * xc + yc * yc) * i2 * w], [f * (-s * xc - c * yc) * i2 * w, f * (c * xc - s * yc) * i2 * w]]];
    if (b) { const y2 = yc - b; out.push([(f * y2 / xc + n / 2 - F.z[1]) * w, [f * (s * xc + c * y2) * i2 * w, f * (-c * xc + s * y2) * i2 * w, -f * (xc * xc + yc * y2) * i2 * w], [f * (-s * xc - c * y2) * i2 * w, f * (c * xc - s * y2) * i2 * w]]); }
    return out; }
  cost() { let C = 0; for (const F of this.vf) { let e2 = 0; for (const [r] of this.vres(F)) e2 += r * r; const e = sqrt(e2); C += e <= F.k ? e2 : 2 * F.k * e - F.k * F.k; } for (const F of this.df) for (const r of F.res(F.cis.map(i => this.c[i].x))) C += r * r; return C; }
  index() { let o = 0; for (const v of this.c) { v.o = v.fx ? -1 : o; if (!v.fx) o += v.x.length; } return (this.N = o); }
  lin() { // reduced (camera) system after eliminating landmarks: S dx = -g
    const N = this.index(), Hc = new Float64Array(N * N), bc = new Float64Array(N), P = this.p.map(() => ({ H: [0, 0, 0], b: [0, 0], bl: new Map() }));
    for (const F of this.vf) { const R = this.vres(F); let e2 = 0; for (const [r] of R) e2 += r * r; const e = sqrt(e2), wr = e <= F.k ? 1 : F.k / e; F.e2 = e2; const v = this.c[F.ci], Q = P[F.pi];
      for (const [r, Jc, Jp] of R) { Q.H[0] += wr * Jp[0] * Jp[0]; Q.H[1] += wr * Jp[0] * Jp[1]; Q.H[2] += wr * Jp[1] * Jp[1]; Q.b[0] += wr * Jp[0] * r; Q.b[1] += wr * Jp[1] * r;
        if (v.o < 0) continue; let B = Q.bl.get(F.ci); if (!B) { B = [0, 0, 0, 0, 0, 0]; Q.bl.set(F.ci, B); }
        for (let a = 0; a < 3; a++) { bc[v.o + a] += wr * Jc[a] * r; B[a * 2] += wr * Jc[a] * Jp[0]; B[a * 2 + 1] += wr * Jc[a] * Jp[1]; for (let c2 = 0; c2 < 3; c2++) Hc[(v.o + a) * N + v.o + c2] += wr * Jc[a] * Jc[c2]; } } }
    for (const F of this.df) { const xs = F.cis.map(i => this.c[i].x), r0 = F.res(xs), J = [];
      for (const ci of F.cis) { const v = this.c[ci]; if (v.o < 0) { J.push(null); continue; } const Jv = []; for (let k = 0; k < v.x.length; k++) { const o = v.x[k], h = 1e-6 * max(1, abs(o)); v.x[k] = o + h; const rp = F.res(xs); v.x[k] = o - h; const rm = F.res(xs); v.x[k] = o; Jv.push(rp.map((q, i) => (q - rm[i]) / (2 * h))); } J.push(Jv); }
      F.cis.forEach((ca, ia) => { const Ja = J[ia]; if (!Ja) return; const oa = this.c[ca].o; Ja.forEach((col, k) => { let sb = 0; for (let q = 0; q < r0.length; q++) sb += col[q] * r0[q]; bc[oa + k] += sb;
        F.cis.forEach((cb, ib) => { const Jb = J[ib]; if (!Jb) return; const ob = this.c[cb].o; Jb.forEach((col2, l) => { let sh = 0; for (let q = 0; q < r0.length; q++) sh += col[q] * col2[q]; Hc[(oa + k) * N + ob + l] += sh; }); }); }); }); }
    return { N, Hc, bc, P };
  }
  schur(L, lam) { // returns S and g with landmarks eliminated (damped by lam)
    const { N, Hc, bc, P } = L, S = Float64Array.from(Hc), g = Float64Array.from(bc); for (let i = 0; i < N; i++) S[i * N + i] = S[i * N + i] * (1 + lam) + 1e-9;
    for (const Q of P) { const a = Q.H[0] * (1 + lam) + 1e-9, b = Q.H[1], d = Q.H[2] * (1 + lam) + 1e-9, det = a * d - b * b; Q.inv = [d / det, -b / det, a / det];
      const bl = [...Q.bl].map(([ci, B]) => [this.c[ci].o, B, [B[0] * Q.inv[0] + B[1] * Q.inv[1], B[0] * Q.inv[1] + B[1] * Q.inv[2], B[2] * Q.inv[0] + B[3] * Q.inv[1], B[2] * Q.inv[1] + B[3] * Q.inv[2], B[4] * Q.inv[0] + B[5] * Q.inv[1], B[4] * Q.inv[1] + B[5] * Q.inv[2]]]);
      for (const [oa, , W] of bl) { for (let k = 0; k < 3; k++) g[oa + k] -= W[k * 2] * Q.b[0] + W[k * 2 + 1] * Q.b[1]; for (const [ob, B2] of bl) for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) S[(oa + k) * N + ob + l] -= W[k * 2] * B2[l * 2] + W[k * 2 + 1] * B2[l * 2 + 1]; } }
    return { S, g };
  }
  step() {
    const L = this.lin(), C0 = this.cost(), { N, P } = L; if (!N && !this.p.length) return { ok: true, dx: 0 };
    for (let tr = 0; tr < 5; tr++) {
      const { S, g } = this.schur(L, this.lam), dc = N ? H.chol(S, Array.from(g, v => -v), N) : [];
      const bk = this.c.map(v => Float64Array.from(v.x)), bp = this.p.map(v => Float64Array.from(v.x)); let nd = 0;
      for (const v of this.c) if (v.o >= 0) { for (let k = 0; k < v.x.length; k++) { v.x[k] += dc[v.o + k]; nd += dc[v.o + k] ** 2; } }
      this.p.forEach((pt, i) => { const Q = P[i]; let r0 = -Q.b[0], r1 = -Q.b[1]; for (const [ci, B] of Q.bl) { const o = this.c[ci].o; for (let a = 0; a < 3; a++) { r0 -= B[a * 2] * dc[o + a]; r1 -= B[a * 2 + 1] * dc[o + a]; } } const d0 = Q.inv[0] * r0 + Q.inv[1] * r1, d1 = Q.inv[1] * r0 + Q.inv[2] * r1; pt.x[0] += d0; pt.x[1] += d1; nd += d0 * d0 + d1 * d1; });
      const C1 = this.cost(); if (C1 <= C0) { this.lam = max(this.lam / 3, 1e-7); return { ok: true, dx: nd, C: C1 }; }
      this.c.forEach((v, i) => v.x.set(bk[i])); this.p.forEach((v, i) => v.x.set(bp[i])); this.lam = min(this.lam * 8, 1e6);
    }
    return { ok: false, dx: 0 };
  }
}
H.BA = BA;

/* ======================= feature-based visual (and visual-inertial) SLAM ======================= */
const MODES = {
  orb: { fe: 'desc', lc: true, vio: false, map: 'local' }, ptam: { fe: 'desc', lc: false, vio: false, map: 'global' }, vo: { fe: 'desc', lc: false, vio: false, map: 'vo' },
  vins: { fe: 'klt', lc: true, vio: true, map: 'local' }, okvis: { fe: 'desc', lc: false, vio: true, map: 'local' }, basalt: { fe: 'klt', lc: false, vio: true, map: 'local', nfr: true },
  kimera: { fe: 'klt', lc: true, vio: true, map: 'local', mesh: true, pcm: true },
};
const GONE = Object.freeze({ id: -1, fid: -1, X: Object.freeze([0, 0]), kf0: -1, dead: true, far: false, bad: false }); // placeholder for a pruned VO landmark
H.eng('vslam', {
  sim: true,
  P: { cols: 7, rows: 6, braid: 0.4, feat: 24, fov: 100, maxR: 4, px: 0.7, out: 0.02, cam: 'stereo', base: 0.12, far: 99, win: 7, kfn: 6, kfd: 0.35, kfa: 20, gate: 20, par: 2, lc: true, lcn: 7, lcw: 0.3, imu: true, marg: true, gn: 0.5, an: 0.05, bg: 2, speed: 0.5, wmax: 1, ba: true, baEvery: 3, ref: 'kf', mode: 'orb' },
  init(e) {
    const p = e.p, M = MODES[p.mode] || MODES.orb; e.M = M; e.vio = M.vio && p.imu !== false; e.f = (NPX / 2) / Math.tan(p.fov * D / 2); e.n = NPX; e.sim.wmax = p.wmax;
    e.b = p.cam === 'stereo' ? p.base : 0; e.kfs = []; e.lms = []; e.byFid = new Map(); e.hist = new Map(); e.pend = new Map(); e.prior = null; e.err = H.err(); e.ms = 0; e.baN = 0; e.lc = 0; e.lcE = []; e.lcLog = []; e.lcFlash = 0; e.lost = 0; e.tracked = 0; e.lastObs = new Set(); e.scale = H.series(); e.bgS = H.series(); e.trk = H.series(); e.baT = H.series(); e.marg = 0; e.nfr = []; e.nfrS = H.series(); e.flow = []; e.cand = []; e.clq = new Set();
    const c = H.camOf(e.sim.p); e.tc = [{ ...c }, { ...c }]; e.x = [c.x, c.y, c.th]; e.vel = [0, 0]; e.bias = [0, 0, 0]; e.trueBias = [p.bg * D * (e.r() < 0.5 ? -1 : 1), 0.03 * (e.r() - 0.5), 0.03 * (e.r() - 0.5)]; e.imuBuf = []; e.pathT = [];
    e.cv = [0, 0, 0]; e.since = 0; e.lastZ = []; e.img = null; e.inited = p.cam === 'stereo' || e.vio;
    this.frame(e, this.meas(e, c), true);
  },
  reset(e, c) {
    const p = e.p; e.resets = (e.resets || 0) + 1; e.reOff = H.rel(c, { x: e.x[0], y: e.x[1], th: e.x[2] }); e.kfs = []; e.lms = []; e.hist = new Map(); e.pend = new Map(); e.prior = null; e.margUpTo = 0; e.nfr = []; e.cand = []; e.clq = new Set(); e.lcE = []; e.lastLcKf = -99; e.lost = 0; e.since = 0; e.lastObs = new Set();
    e.inited = p.cam === 'stereo' || e.vio; e.imuBuf = []; e.cv = [0, 0, 0];
  },
  meas(e, c) { // simulated detections: pixel noise, occasional mismatches
    const p = e.p, r = e.r, n = e.n; return H.vobs(e.w, c, e.f, n, p.maxR).map(o => { const z = { fid: o.fid, u: o.u + r.n(p.px), X: o.X, bad: false }; if (e.b) z.ur = e.f * (o.yc - e.b) / o.xc + n / 2 + r.n(p.px); if (e.M.fe === 'desc' && r() < p.out) { z.u = 3 + r() * (n - 6); if (e.b) z.ur = z.u - 2 - r() * 30; z.bad = true; } return z; }).filter(z => !e.b || z.u - z.ur > 0.3);
  },
  step(e) {
    const p = e.p, t0 = performance.now(); e.sim.step(); const c = H.camOf(e.sim.p), dt = e.sim.dt;
    // true IMU sample for the previous frame (discrete kinematics, so integration reproduces the camera path exactly without noise)
    const [c0, c1] = e.tc, u0 = [(c1.x - c0.x) / dt, (c1.y - c0.y) / dt], u1 = [(c.x - c1.x) / dt, (c.y - c1.y) / dt], aw = [(u1[0] - u0[0]) / dt, (u1[1] - u0[1]) / dt], ct = cos(c1.th), st = sin(c1.th);
    const smp = { w: wrap(c.th - c1.th) / dt + e.trueBias[0] + e.r.n(p.gn * D), a: [ct * aw[0] + st * aw[1] + e.trueBias[1] + e.r.n(p.an), -st * aw[0] + ct * aw[1] + e.trueBias[2] + e.r.n(p.an)] };
    e.tc = [c1, { ...c }];
    // prediction: IMU propagation or constant velocity
    if (e.vio) { const th = e.x[2], cc = cos(th), s = sin(th), ax = smp.a[0] - e.bias[1], ay = smp.a[1] - e.bias[2]; e.vel = [e.vel[0] + (cc * ax - s * ay) * dt, e.vel[1] + (s * ax + cc * ay) * dt]; e.x = [e.x[0] + e.vel[0] * dt, e.x[1] + e.vel[1] * dt, e.x[2] + (smp.w - e.bias[0]) * dt]; e.imuBuf.push(smp); }
    else e.x = [e.x[0] + e.cv[0], e.x[1] + e.cv[1], e.x[2] + e.cv[2]];
    if (!e.inited) { const q = H.oplus(c, e.reOff || { x: 0, y: 0, th: 0 }); e.x = [q.x, q.y, q.th]; } // two-view initialisation stand-in (sets the monocular scale)
    if (e.lost > 15) this.reset(e, c); // tracking lost for 1.5 s: start a new map from the current estimate
    const prev = e.x.slice(), was = e.inited; this.frame(e, this.meas(e, c), false);
    // monocular plausibility check: a step no robot could drive means the scale or the pose has broken, so count the frame as lost instead of running away
    if (was && !e.b && !e.vio && !e.jump) { const vm = 1.6 * p.speed * dt + 0.02, wm = 1.6 * p.wmax * dt + 0.05, q = e.x0; if (q && (hypot(e.x[0] - q[0], e.x[1] - q[1]) > vm || abs(wrap(e.x[2] - q[2])) > wm)) { e.x = q.slice(); e.cv = [0, 0, 0]; if (e.kfs.length) e.kfs.at(-1).x = q.slice(); e.lost = max(e.lost + 1, 6); prev[0] = q[0]; prev[1] = q[1]; prev[2] = q[2]; } }
    e.x0 = e.x.slice();
    if (!e.vio && !e.jump) e.cv = [e.x[0] - prev[0] + e.cv[0], e.x[1] - prev[1] + e.cv[1], e.x[2] - prev[2] + e.cv[2]]; e.jump = false; // a loop-closure correction is not motion
    e.ms = 0.85 * e.ms + 0.15 * (performance.now() - t0);
    e.err.push(hypot(e.x[0] - c.x, e.x[1] - c.y), abs(wrap(e.x[2] - c.th)) / D); e.pathT.push([e.x[0], e.x[1]]); if (e.pathT.length > 1500) e.pathT.shift(); if (e.lcFlash) e.lcFlash--;
  },
  local(e) { // landmarks used for tracking
    const p = e.p, M = e.M;
    if (M.map === 'global') return e.lms.filter(l => !l.dead);
    if (M.map === 'vo') { const kf = e.kfs.at(-1); return kf ? [...kf.obs.keys()].map(i => e.lms[i]).filter(l => l && !l.dead) : []; }
    const S = new Set(), K = e.kfs.slice(-2 * p.win); for (const k of K) for (const i of k.obs.keys()) S.add(i); return [...S].map(i => e.lms[i]).filter(l => !l.dead);
  },
  frame(e, Z, first) {
    const p = e.p, f = e.f, n = e.n, b = e.b, M = e.M; e.img = Z;
    // data association: same descriptor (feature id) and close to the predicted pixel; KLT only continues tracks from the last frame
    // tracking: motion-model search window first, then a wider window, then descriptor-only matching against the map (ORB-SLAM's fallbacks)
    const gates = first || !e.inited ? [p.gate] : M.fe === 'desc' ? [p.gate, 3 * p.gate, Infinity] : [p.gate, 3 * p.gate];
    let match = [], got = false;
    for (const gate of gates) {
      const loc = gate === Infinity ? e.lms.filter(l => !l.dead) : this.local(e), byF = new Map(); for (const l of loc) if (!byF.has(l.fid) || l.id > byF.get(l.fid).id) byF.set(l.fid, l);
      match = []; for (const z of Z) { z.lm = null; const l = byF.get(z.fid); if (!l || (M.fe === 'klt' && !e.lastObs.has(l.id))) continue; const u = pix(e.x, l.X, f, n, 0)[0]; if (abs(u - z.u) < gate) match.push({ l: l.X, z: z.u, zr: l.far ? undefined : z.ur, lm: l, zz: z }); }
      if (first || !e.inited) { got = true; break; }
      const r = poseOnly(e.x, match, f, n, b, 3 * p.px + 1); if (r.ok && r.inl >= max(5, 0.4 * match.length)) { e.x = r.x; e.lost = 0; got = true; if (gate === Infinity) e.reloc = (e.reloc || 0) + 1; break; }
    }
    if (!got) e.lost++;
    for (const m of match) { const u = pix(e.x, m.l, f, n, 0)[0]; if (abs(u - m.z) < 4 * p.px + 2) m.zz.lm = m.lm; }
    e.tracked = Z.filter(z => z.lm).length; e.trk.push(e.tracked);
    // keyframe decision
    const last = e.kfs.at(-1); e.since++;
    const need = first || !last || e.since >= (M.map === 'vo' && p.ref === 'frame' ? 1 : p.kfn) || hypot(e.x[0] - last.x[0], e.x[1] - last.x[1]) > p.kfd || abs(wrap(e.x[2] - last.x[2])) > p.kfa * D || e.tracked < max(8, 0.6 * last.ntr);
    if (need) this.keyframe(e, Z, first);
    if (M.nfr) { const pu = e.pu || new Map(); e.flow = Z.filter(z => z.lm && pu.has(z.fid)).map(z => [pu.get(z.fid), z.u]); e.pu = new Map(Z.map(z => [z.fid, z.u])); }
    e.lastObs = new Set(Z.filter(z => z.lm).map(z => z.lm.id)); // tracks that continue into the next frame (KLT)
  },
  keyframe(e, Z, first) {
    const p = e.p, f = e.f, n = e.n, b = e.b, M = e.M, t0 = performance.now();
    const kf = { i: e.kfs.length, x: e.x.slice(), v: e.vel.slice(), obs: new Map(), ntr: e.tracked, imu: null, t: e.sim.t, tru: { ...H.camOf(e.sim.p) } };
    if (e.vio && e.kfs.length) { e.kfs.at(-1).imu = e.imuBuf; } e.imuBuf = [];
    if (M.pcm) { const q = e.kfs.at(-1), P = a => ({ x: a[0], y: a[1], th: a[2] }); kf.od = q ? H.oplus(q.od, H.rel(P(q.x), P(kf.x))) : P(kf.x); }
    e.kfs.push(kf); e.since = 0;
    if (M.map === 'vo' && b) for (const z of Z) { if (z.lm) z.lm.dead = true; z.lm = null; } // stereo VO: fresh 3D points from every keyframe's stereo pair
    // VO keeps no map: every 50 keyframes, drop observations of keyframes behind the window and replace landmarks
    // no recent keyframe sees with one shared placeholder, so memory stays flat on long runs (landmark ids stay array indices)
    if (M.map === 'vo' && kf.i % 50 === 0 && kf.i > 0) { const cut = e.kfs.length - p.win - 2, live = new Set(); for (let i = max(0, cut); i < e.kfs.length; i++) for (const id of e.kfs[i].obs.keys()) live.add(id);
      for (let i = 0; i < cut; i++) if (e.kfs[i].obs.size) e.kfs[i].obs = new Map(); for (let i = 0; i < e.lms.length; i++) { const l = e.lms[i]; if (l !== GONE && !live.has(l.id)) e.lms[i] = GONE; } }
    for (const z of Z) if (z.lm) kf.obs.set(z.lm.id, z);
    // new landmarks: stereo from disparity, monocular by delayed two-view triangulation once the parallax is large enough
    for (const z of Z) {
      if (z.lm) continue;
      if (b) { const d = z.u - z.ur; if (d < 0.5) continue; const xc = f * b / d, yc = (z.u - n / 2) * xc / f; if (xc > p.maxR + 0.5) continue; const c = cos(kf.x[2]), s = sin(kf.x[2]), l = this.newLm(e, z, [kf.x[0] + c * xc - s * yc, kf.x[1] + s * xc + c * yc], [[kf, z]]); l.far = xc > p.far; }
      else { const P = e.pend.get(z.fid) || []; let best = null; for (const [k0, z0] of P) { const t = tri2(k0.x, z0.u, kf.x, z.u, f, n); if (t && t.par > p.par * D && (!best || t.par > best.par)) best = { ...t, k0, z0 }; }
        if (best) { this.newLm(e, z, best.X, [[best.k0, best.z0], [kf, z]]); e.pend.delete(z.fid); } else { P.push([kf, z]); if (P.length > 6) P.shift(); e.pend.set(z.fid, P); } }
    }
    if (!e.inited && e.lms.length >= 10) e.inited = true;
    if (!e.inited && e.kfs.length > 1) { /* still initialising: keep the true pose until enough points are triangulated */ }
    // place recognition and loop closure
    if (M.pcm && p.lc && kf.i > 30 && e.r() < 0.25 * p.lcw) { // a look-alike place proposes a wrong loop: plausible relative pose, wrong old keyframe
      for (let k = 0; k < 20; k++) { const a = e.r.int(kf.i - 25), A = e.kfs[a].tru; if (hypot(A.x - kf.tru.x, A.y - kf.tru.y) < 1) continue; this.pcm(e, a, kf.i, { x: e.r.n(0.2), y: e.r.n(0.2), th: e.r.n(0.3) }, false); break; } }
    if (M.lc && p.lc && e.kfs.length > 30) this.loop(e, kf);
    // local (or global) bundle adjustment
    if (p.ba && M.map !== 'vo' && (M.map !== 'global' || kf.i % p.baEvery === 0)) this.ba(e);
    else if (M.map === 'vo' && p.win > 1) this.ba(e);
    e.x = kf.x.slice(); if (e.vio) e.vel = kf.v.slice();
    // Kimera-style per-keyframe mesh: neighbouring landmarks in the image are joined when their depths are continuous (a 1D Delaunay triangulation)
    if (M.mesh) { const ob = [...kf.obs.values()].filter(z => z.lm && !z.lm.dead).sort((a, b2) => a.u - b2.u); e.mesh = e.mesh || new Map();
      for (let i = 1; i < ob.length; i++) { const A = ob[i - 1].lm, B = ob[i].lm, ra = hypot(A.X[0] - kf.x[0], A.X[1] - kf.x[1]), rb = hypot(B.X[0] - kf.x[0], B.X[1] - kf.x[1]); if (abs(ra - rb) < 0.12 * max(ra, rb) && hypot(A.X[0] - B.X[0], A.X[1] - B.X[1]) < 0.7) e.mesh.set(min(A.id, B.id) + ',' + max(A.id, B.id), [A, B]); }
      if (e.mesh.size > 4000) { const it = e.mesh.keys(); for (let k = 0; k < 500; k++) e.mesh.delete(it.next().value); } }
    e.baT.push(performance.now() - t0); if (e.vio) e.bgS.push(e.bias[0] / D);
    if (!b && e.kfs.length > 3) { const K = e.kfs.slice(-12); let de = 0, dt = 0; for (let i = 1; i < K.length; i++) { de += hypot(K[i].x[0] - K[i - 1].x[0], K[i].x[1] - K[i - 1].x[1]); dt += hypot(K[i].tru.x - K[i - 1].tru.x, K[i].tru.y - K[i - 1].tru.y); } if (dt > 0.05) e.scale.push(de / dt); }
  },
  newLm(e, z, X, obs) { const l = { id: e.lms.length, fid: z.fid, X: X.slice(), kf0: obs[0][0].i, dead: false, bad: z.bad }; e.lms.push(l); z.lm = l; for (const [k, zz] of obs) k.obs.set(l.id, zz); const h = e.hist.get(z.fid) || []; h.push(l.id); e.hist.set(z.fid, h); return l; },
  ba(e) {
    const p = e.p, M = e.M, S = new BA(), K = e.kfs, W = M.map === 'global' ? min(K.length, 40) : min(K.length, p.win), win = K.slice(-W), vio = e.vio, cam = { f: e.f, n: e.n, b: e.b };
    if (vio) { e.margUpTo = e.margUpTo || 0; while (e.margUpTo < K.length - W) { this.marginalise(e, K[e.margUpTo]); e.margUpTo++; } }
    const lset = new Set(); for (const k of win) for (const id of k.obs.keys()) if (!e.lms[id].dead) lset.add(id);
    const fixedK = []; if (M.map === 'local') { /* older keyframes that see the window's landmarks are held fixed: they tie the window to the existing map */ const cnt = new Map(), old = K.slice(max(0, K.length - W - 40), K.length - W); for (const k of old) for (const id of k.obs.keys()) if (lset.has(id)) cnt.set(k.i, (cnt.get(k.i) || 0) + 1); fixedK.push(...[...cnt.keys()].sort((a, c) => c - a).slice(0, 6)); }
    const vk = new Map(), vl = new Map();
    for (const k of win) vk.set(k.i, S.cam(vio ? [...k.x, ...k.v] : k.x));
    for (const i of fixedK) vk.set(i, S.cam(K[i].x, true));
    const vb = vio ? S.cam(e.bias, false, []) : -1;
    if (vio) { if (!p.marg || !e.prior || e.prior.k !== win[0].i) S.c[vk.get(win[0].i)].fx = true; }
    else if (!fixedK.length) { S.c[vk.get(win[0].i)].fx = true; if (!e.b && win.length > 1) S.c[vk.get(win[1].i)].fx = true; }
    const nob = new Map(); for (const ki of vk.keys()) for (const id of K[ki].obs.keys()) nob.set(id, (nob.get(id) || 0) + 1);
    for (const id of lset) if (e.b || nob.get(id) >= 2) vl.set(id, S.pt(e.lms[id].X)); // a monocular point seen once has no depth constraint: leave it out
    const camM = { f: e.f, n: e.n, b: 0 }; for (const [ki, vi] of vk) for (const [id, z] of K[ki].obs) { const li = vl.get(id); if (li === undefined) continue; const st = e.b && !e.lms[id].far; S.vis(vi, li, st ? [z.u, z.ur] : [z.u], st ? cam : camM, 1 / p.px, 2); }
    if (vio) {
      for (let a = 0; a + 1 < win.length; a++) if (win[a].imu) S.dense([vk.get(win[a].i), vk.get(win[a + 1].i), vb], this.imuRes(win[a].imu, e.sim.dt, p));
      S.dense([vb], xs => [xs[0][0] / (5 * D), xs[0][1] / 0.3, xs[0][2] / 0.3]);
      if (p.marg && e.prior && e.prior.k === win[0].i) { const P = e.prior; S.dense([vk.get(P.k), vb], xs => this.priorRes(P, xs)); }
    }
    const t0 = performance.now(); for (let it = 0; it < (M.map === 'global' ? 4 : 6); it++) { const r = S.step(); if (r.ok && r.dx < 1e-9) break; if (performance.now() - t0 > 60) break; }
    e.baN = S.N + 2 * S.p.length;
    for (const [ki, vi] of vk) { if (S.c[vi].fx) continue; const x = S.c[vi].x; K[ki].x = [x[0], x[1], x[2]]; if (vio) K[ki].v = [x[3], x[4]]; }
    for (const [id, li] of vl) e.lms[id].X = [S.p[li].x[0], S.p[li].x[1]];
    if (vio) e.bias = [...S.c[vb].x];
    for (const F of S.vf) if (F.e2 > 60) { const l = e.lms[[...vl].find(([, li]) => li === F.pi)[0]]; for (const k of win) k.obs.delete(l.id); }
  },
  imuRes(S, dt, p) { // preintegrated IMU factor; its 5×5 covariance (heading, velocity, position) is propagated sample by sample, so correlations are kept
    const sg = p.gn * D, sa = p.an, C = Array.from({ length: 5 }, () => new Float64Array(5)); let ph = 0;
    for (const q of S) { const c = cos(ph), s = sin(ph), J = [-s * q.a[0] - c * q.a[1], c * q.a[0] - s * q.a[1]], F = [[1, 0, 0, 0, 0], [J[0] * dt, 1, 0, 0, 0], [J[1] * dt, 0, 1, 0, 0], [J[0] * dt * dt, dt, 0, 1, 0], [J[1] * dt * dt, 0, dt, 0, 1]];
      const N = Array.from({ length: 5 }, (_, i) => Array.from({ length: 5 }, (_, j) => { let t = 0; for (let k = 0; k < 5; k++) for (let l = 0; l < 5; l++) t += F[i][k] * C[k][l] * F[j][l]; return t; }));
      const Gr = [[c * dt, -s * dt], [s * dt, c * dt]], Ga = [[0, 0], Gr[0], Gr[1], [Gr[0][0] * dt, Gr[0][1] * dt], [Gr[1][0] * dt, Gr[1][1] * dt]];
      for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) { C[i][j] = N[i][j] + sa * sa * (Ga[i][0] * Ga[j][0] + Ga[i][1] * Ga[j][1]) + (i === 0 && j === 0 ? sg * sg * dt * dt : 0); }
      ph += q.w * dt; }
    for (let i = 0; i < 5; i++) C[i][i] += 1e-12;
    const Lc = Array.from({ length: 5 }, () => new Float64Array(5)); for (let i = 0; i < 5; i++) for (let j = 0; j <= i; j++) { let t = C[i][j]; for (let k = 0; k < j; k++) t -= Lc[i][k] * Lc[j][k]; Lc[i][j] = i === j ? sqrt(max(t, 1e-14)) : t / Lc[j][j]; }
    const n = S.length, T = n * dt;
    return xs => { const [a, b, bi] = xs; let v0 = 0, v1 = 0, p0 = 0, p1 = 0, h = 0;
      for (const q of S) { const c = cos(h), s = sin(h), ax = q.a[0] - bi[1], ay = q.a[1] - bi[2]; v0 += (c * ax - s * ay) * dt; v1 += (s * ax + c * ay) * dt; p0 += v0 * dt; p1 += v1 * dt; h += (q.w - bi[0]) * dt; }
      const ci = cos(a[2]), si = sin(a[2]), vx = b[3] - a[3], vy = b[4] - a[4], px = b[0] - a[0] - T * a[3], py = b[1] - a[1] - T * a[4];
      const r = [wrap(b[2] - a[2] - h), ci * vx + si * vy - v0, -si * vx + ci * vy - v1, ci * px + si * py - p0, -si * px + ci * py - p1], w = new Float64Array(5);
      for (let i = 0; i < 5; i++) { let t = r[i]; for (let k = 0; k < i; k++) t -= Lc[i][k] * w[k]; w[i] = t / Lc[i][i]; } return w; };
  },
  priorRes(P, xs) { const x = [...xs[0], ...xs[1]], d = x.map((v, i) => i === 2 ? wrap(v - P.x0[i]) : v - P.x0[i]), m = d.length, r = new Float64Array(m); for (let i = 0; i < m; i++) { let s = P.rb[i]; for (let j = 0; j < m; j++) s += P.R[i * m + j] * d[j]; r[i] = s; } return r; },
  marginalise(e, k0) { // Schur complement of the oldest keyframe and its landmark observations into a Gaussian prior on the next keyframe and the IMU biases
    const p = e.p, K = e.kfs, k1 = K[k0.i + 1]; e.marg++;
    if (!p.marg || !k1 || !k0.imu) { e.prior = null; return; }
    const S = new BA(), cam = { f: e.f, n: e.n, b: e.b }, a0 = S.cam([...k0.x, ...k0.v]), a1 = S.cam([...k1.x, ...k1.v]), ab = S.cam(e.bias, false, []);
    if (k0.i === 0) S.dense([a0], xs => { const x = xs[0]; return [(x[0] - k0.x[0]) / 0.01, (x[1] - k0.x[1]) / 0.01, wrap(x[2] - k0.x[2]) / 0.002, (x[3] - k0.v[0]) / 0.02, (x[4] - k0.v[1]) / 0.02]; });
    for (const [id, z] of k0.obs) { const l = e.lms[id]; if (l.dead) continue; const st = e.b && !l.far; S.vis(a0, S.pt(l.X), st ? [z.u, z.ur] : [z.u], st ? cam : { f: e.f, n: e.n, b: 0 }, 1 / p.px, 2); }
    S.dense([a0, a1, ab], this.imuRes(k0.imu, e.sim.dt, p));
    if (e.prior && e.prior.k === k0.i) { const P = e.prior; S.dense([a0, ab], xs => this.priorRes(P, xs)); }
    const L = S.lin(), { S: Sm, g } = S.schur(L, 0), N = L.N; // landmarks out; now the old keyframe (first 5 dims)
    if (e.M.nfr) { // non-linear factor recovery: the relative pose of the two keyframes, with the covariance implied by the IMU, the prior and the landmarks both keyframes see
      const V = new BA(), v0 = V.cam([...k0.x, ...k0.v]), v1 = V.cam([...k1.x, ...k1.v]), vb = V.cam(e.bias, false, []);
      for (const [id, z] of k0.obs) { const l = e.lms[id], z1 = k1.obs.get(id); if (l.dead || !z1) continue; const li = V.pt(l.X), st = e.b && !l.far, cm = st ? cam : { f: e.f, n: e.n, b: 0 }; V.vis(v0, li, st ? [z.u, z.ur] : [z.u], cm, 1 / p.px, 2); V.vis(v1, li, st ? [z1.u, z1.ur] : [z1.u], cm, 1 / p.px, 2); }
      V.dense([v0, v1, vb], this.imuRes(k0.imu, e.sim.dt, p)); if (e.prior && e.prior.k === k0.i) { const P = e.prior; V.dense([v0, vb], xs => this.priorRes(P, xs)); }
      const Sv = V.schur(V.lin(), 0).S, A = Array.from({ length: N }, (_, i) => Array.from({ length: N }, (_, j) => Sv[i * N + j] + (i === j ? 1e-6 : 0))), Sg = H.L.inv(A), x0 = S.c[a0].x, x1 = S.c[a1].x, z = H.rel({ x: x0[0], y: x0[1], th: x0[2] }, { x: x1[0], y: x1[1], th: x1[2] }), c = cos(x0[2]), s = sin(x0[2]);
      const J = [new Array(N).fill(0), new Array(N).fill(0), new Array(N).fill(0)]; J[0][0] = -c; J[0][1] = -s; J[0][2] = z.y; J[1][0] = s; J[1][1] = -c; J[1][2] = -z.x; J[2][2] = -1; J[0][5] = c; J[0][6] = s; J[1][5] = -s; J[1][6] = c; J[2][7] = 1;
      const Cz = H.L.mul(H.L.mul(J, Sg), H.L.T(J)); e.nfr.push({ a: k0.i, b: k1.i, s: sqrt(max(0, (Cz[0][0] + Cz[1][1]) / 2)) }); if (e.nfr.length > 300) e.nfr.shift(); e.nfrS.push(1000 * e.nfr.at(-1).s); }
    const m = 5, r = N - m, Amm = [], Hs = new Float64Array(r * r), bs = new Float64Array(r);
    for (let i = 0; i < m; i++) { Amm.push([]); for (let j = 0; j < m; j++) Amm[i].push(Sm[i * N + j] + (i === j ? 1e-9 : 0)); }
    const Ai = H.L.inv(Amm);
    for (let i = 0; i < r; i++) { bs[i] = g[m + i]; for (let j = 0; j < r; j++) Hs[i * r + j] = Sm[(m + i) * N + m + j]; }
    for (let i = 0; i < r; i++) for (let a = 0; a < m; a++) { let t = 0; for (let c = 0; c < m; c++) t += Sm[(m + i) * N + c] * Ai[c][a]; if (!t) continue; bs[i] -= t * g[a]; for (let j = 0; j < r; j++) Hs[i * r + j] -= t * Sm[a * N + m + j]; }
    for (let i = 0; i < r; i++) Hs[i * r + i] += 1e-9;
    // square-root form from the eigen-decomposition, dropping directions with no information (as VINS-Mono does)
    for (let i = 0; i < r; i++) for (let j = 0; j < i; j++) { const v = 0.5 * (Hs[i * r + j] + Hs[j * r + i]); Hs[i * r + j] = Hs[j * r + i] = v; }
    const { w, V } = jacobiEig(Hs, r), wmax = max(...w), R = new Float64Array(r * r), rb = new Float64Array(r);
    for (let k = 0; k < r; k++) { if (w[k] <= 1e-9 * wmax) continue; const sq = sqrt(w[k]); let bk = 0; for (let j = 0; j < r; j++) { R[k * r + j] = sq * V[j][k]; bk += V[j][k] * bs[j]; } rb[k] = bk / sq; }
    e.prior = { k: k1.i, x0: [...S.c[a1].x, ...S.c[ab].x], R, rb };
  },
  loop(e, kf) { // ORB-SLAM / VINS style: recognise an old place from shared features, align, correct the trajectory with a pose graph, fuse landmarks
    const p = e.p, K = e.kfs, mono = !e.b, pairs = [], ko = new Map();
    for (const [id] of kf.obs) { const l = e.lms[id]; if (l.dead) continue; for (const j of e.hist.get(l.fid) || []) { const o = e.lms[j]; if (o.dead || j === id || o.kf0 > kf.i - 25) continue; pairs.push([id, j]); ko.set(o.kf0, (ko.get(o.kf0) || 0) + 1); break; } }
    if (pairs.length < p.lcn || kf.i - (e.lastLcKf ?? -99) < 8) return; e.lcTry = (e.lcTry || 0) + 1;
    const Q = pairs.map(([, j]) => e.lms[j].X), P = () => pairs.map(([i]) => e.lms[i].X); let cur = P(), keep = pairs.map((_, i) => i), T = kabsch(cur, Q, mono);
    for (let it = 0; it < 3; it++) { const res = keep.map(i => { const q = T.ap(cur[i]); return hypot(q[0] - Q[i][0], q[1] - Q[i][1]); }), md = [...res].sort((a, c) => a - c)[floor(res.length / 2)]; keep = keep.filter((_, j) => res[j] < max(0.08, 2.5 * md)); if (keep.length < p.lcn) return; T = kabsch(keep.map(i => cur[i]), keep.map(i => Q[i]), mono); }
    const rms = sqrt(H.mean(keep.map(i => { const q = T.ap(cur[i]); return (q[0] - Q[i][0]) ** 2 + (q[1] - Q[i][1]) ** 2; }))); if (rms > 0.1) return;
    // geometric verification by reprojection: re-estimate the current keyframe's pose against the old landmarks from its own measurements
    const x0 = kf.x, ap = { x: T.tx + cos(T.th) * T.s * 0 + cos(T.th) * x0[0] * T.s - sin(T.th) * x0[1] * T.s, y: T.ty + sin(T.th) * x0[0] * T.s + cos(T.th) * x0[1] * T.s, th: x0[2] + T.th };
    const MM = keep.map(i => { const [id, j] = pairs[i], z = kf.obs.get(id); return z ? { l: e.lms[j].X, z: z.u, zr: e.b && !e.lms[j].far ? z.ur : undefined } : null; }).filter(Boolean);
    const rv = poseOnly([ap.x, ap.y, ap.th], MM, e.f, e.n, e.b, 3 * p.px + 1); if (!rv.ok || rv.inl < max(p.lcn, 0.7 * MM.length) || hypot(rv.x[0] - x0[0], rv.x[1] - x0[1]) > 0.6 || abs(wrap(rv.x[2] - x0[2])) > 15 * D) { e.lcRej = (e.lcRej || 0) + 1; return; }
    const corrPose = { x: rv.x[0], y: rv.x[1], th: rv.x[2] };
    const kOld = [...ko].sort((a, c) => c[1] - a[1])[0][0], old = K.map(k => k.x.slice());
    if (e.M.pcm) { const o = K[kOld].x; if (!this.pcm(e, kOld, kf.i, H.rel({ x: o[0], y: o[1], th: o[2] }, corrPose), true)) { e.lastLcKf = kf.i - 5; return; } }
    if (mono && abs(T.s - 1) > 0.01) { // monocular scale drift: spread the scale correction along the loop (a stand-in for ORB-SLAM's Sim(3) graph)
      const lr = this.lmRel(e), rels = []; for (let i = kOld + 1; i < K.length; i++) rels.push(H.rel({ x: K[i - 1].x[0], y: K[i - 1].x[1], th: K[i - 1].x[2] }, { x: K[i].x[0], y: K[i].x[1], th: K[i].x[2] }));
      let P0 = { x: K[kOld].x[0], y: K[kOld].x[1], th: K[kOld].x[2] }; const sc = i => i > kOld ? 1 + (T.s - 1) * (i - kOld) / (K.length - 1 - kOld) : 1;
      rels.forEach((r, j) => { const s2 = sc(kOld + 1 + j); P0 = H.oplus(P0, { x: r.x * s2, y: r.y * s2, th: r.th }); K[kOld + 1 + j].x = [P0.x, P0.y, P0.th]; });
      this.lmApply(e, lr, sc); cur = P(); T = kabsch(keep.map(i => cur[i]), keep.map(i => Q[i]), false); }
    const errOf = k => hypot(k.x[0] - k.tru.x, k.x[1] - k.tru.y), dbg = { kOld, cur: kf.i, before: errOf(kf), oldErr: errOf(K[kOld]), corrErr: hypot(corrPose.x - kf.tru.x, corrPose.y - kf.tru.y), n: keep.length, rms, s: T.s };
    const g = new H.PG(); for (const k of K) g.add({ x: k.x[0], y: k.x[1], th: k.x[2] }); g.fix = new Set([0]);
    for (let i = 1; i < K.length; i++) g.edge(i - 1, i, H.rel(g.p[i - 1], g.p[i]), [30, 30, 80]);
    // essential graph: earlier loop closures and strong covisibility links keep already-consistent parts rigid
    for (const [a, c] of e.lcE || []) g.edge(a, c, H.rel(g.p[a], g.p[c]), [60, 60, 150]);
    const owner = new Map(); for (const k of K) for (const id of k.obs.keys()) { const o = owner.get(id); if (o === undefined) owner.set(id, [k.i]); else if (o.length < 6) o.push(k.i); }
    const cov = new Map(); for (const ks of owner.values()) for (let a = 0; a < ks.length; a++) for (let c = a + 1; c < ks.length; c++) if (ks[c] - ks[a] > 1) { const key = ks[a] * 100000 + ks[c]; cov.set(key, (cov.get(key) || 0) + 1); }
    for (const [key, cnt] of cov) if (cnt >= 12) { const a = floor(key / 100000), c = key % 100000; g.edge(a, c, H.rel(g.p[a], g.p[c]), [30, 30, 80]); }
    const cp = g.p[kf.i], corr = mono ? { x: T.tx + cos(T.th) * cp.x - sin(T.th) * cp.y, y: T.ty + sin(T.th) * cp.x + cos(T.th) * cp.y, th: cp.th + T.th } : corrPose;
    g.edge(kOld, kf.i, H.rel(g.p[kOld], corr), [60, 60, 150], { lc: true });
    const lr = this.lmRel(e); g.solve(8); (e.lcE || (e.lcE = [])).push([kOld, kf.i]);
    K.forEach((k, i) => { const dth = wrap(g.p[i].th - k.x[2]); k.x = [g.p[i].x, g.p[i].y, g.p[i].th]; if (e.vio) { const c = cos(dth), s2 = sin(dth); k.v = [c * k.v[0] - s2 * k.v[1], s2 * k.v[0] + c * k.v[1]]; } });
    this.lmApply(e, lr, () => 1); dbg.after = errOf(kf); dbg.meanAfter = H.mean(K.map(errOf)); (e.lcLog || (e.lcLog = [])).push(dbg);
    for (const [i, j] of pairs) { const l = e.lms[i], o = e.lms[j]; if (l.dead || o.dead) continue; for (const k of K) if (k.obs.has(i)) { const z = k.obs.get(i); k.obs.delete(i); if (!k.obs.has(j)) k.obs.set(j, z); } l.dead = true; }
    if (e.prior) { const k = K[e.prior.k], P = e.prior, d = wrap(k.x[2] - P.x0[2]), c = cos(d), s2 = sin(d); P.x0 = [k.x[0], k.x[1], k.x[2], c * P.x0[3] - s2 * P.x0[4], s2 * P.x0[3] + c * P.x0[4], ...P.x0.slice(5)]; } // re-anchor the VIO prior in the corrected frame
    e.lastLcKf = kf.i; e.jump = true; e.lc++; e.lcFlash = 60; e.lcPair = [kOld, kf.i]; void old;
  },
  // pairwise consistency maximisation (PCM): two loops agree if going round them through the odometry comes back to the start.
  // Only the largest set of mutually consistent loops is trusted, and only once at least two agree.
  pcm(e, a, b, z, ok) {
    const K = e.kfs, inv = q => H.rel(q, { x: 0, y: 0, th: 0 }), C = e.cand; C.push({ a, b, z, ok, adj: new Set() }); if (C.length > 40) { C.shift(); for (const q of C) q.adj = new Set([...q.adj].map(i => i - 1).filter(i => i >= 0)); }
    const n = C.length - 1, I = C[n];
    for (let i = 0; i < n; i++) { const J = C[i], r = H.oplus(H.oplus(H.oplus(I.z, H.rel(K[b].od, K[J.b].od)), inv(J.z)), H.rel(K[J.a].od, K[a].od)), len = abs(b - J.b) + abs(a - J.a); if (hypot(r.x, r.y) < 0.15 + 0.004 * len && abs(wrap(r.th)) < (4 + 0.05 * len) * D) { I.adj.add(i); J.adj.add(n); } }
    let best = [], cnt = 0; const grow = (R, P) => { if (++cnt > 4000) return; if (R.length > best.length) best = R; if (R.length + P.length <= best.length) return; for (let i = 0; i < P.length; i++) grow([...R, P[i]], P.slice(i + 1).filter(j => C[P[i]].adj.has(j))); };
    grow([], C.map((_, i) => i).sort((x, y) => C[y].adj.size - C[x].adj.size)); e.clq = new Set(best.length > 1 ? best.map(i => C[i]) : []); return e.clq.has(I);
  },
  lmRel(e) { return e.lms.map(l => { if (l.dead) return null; const k = e.kfs[l.kf0]; return { k: l.kf0, q: H.itf({ x: k.x[0], y: k.x[1], th: k.x[2] }, l.X[0], l.X[1]) }; }); },
  lmApply(e, R, sc) { R.forEach((r, i) => { if (!r) return; const k = e.kfs[r.k], s = sc(r.k); e.lms[i].X = H.tf({ x: k.x[0], y: k.x[1], th: k.x[2] }, r.q[0] * s, r.q[1] * s); }); },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, p = e.p, ih = min(46, m.h * 0.12), mm = { x: m.x, y: m.y, w: m.w, h: m.h - ih - 10 }, v = e.v = H.view(mm, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx;
    H.dMaze(g, v, w, { a: 0.18 }); H.dPts(g, v, w.feats.map(F => [F.x, F.y]), g.c.a('ink', 0.12), 1.2);
    const loc = new Set(this.local(e).map(l => l.id));
    H.dPts(g, v, e.lms.filter(l => !l.dead && !loc.has(l.id)).map(l => l.X), g.c.a('ink', 0.45), 1.6);
    H.dPts(g, v, e.lms.filter(l => !l.dead && loc.has(l.id)).map(l => l.X), g.c.acc, 2.2);
    if (e.mesh) { c.save(); c.strokeStyle = g.c.a('teal', 0.8); c.lineWidth = 2.2; c.beginPath(); for (const [A, B] of e.mesh.values()) { if (A.dead || B.dead) continue; c.moveTo(v.X(A.X[0]), v.Y(A.X[1])); c.lineTo(v.X(B.X[0]), v.Y(B.X[1])); } c.stroke(); c.restore(); }
    H.dPath(g, v, e.sim.traj.slice(-800).map(q => H.camOf(q)), g.c.a('ink', 0.3), 1.2);
    H.dPath(g, v, e.pathT.map(q => ({ x: q[0], y: q[1] })), g.c.a('acc', 0.5), 1.3);
    const K = e.kfs.slice(-300); for (const k of K) { c.fillStyle = k.i >= e.kfs.length - p.win ? g.c.blue : g.c.a('blue', 0.35); c.fillRect(v.X(k.x[0]) - 2, v.Y(k.x[1]) - 2, 4, 4); }
    if (e.M.nfr) for (const F of e.nfr) { const A = e.kfs[F.a], B = e.kfs[F.b]; if (!A || !B) continue; const x0 = v.X(A.x[0]), y0 = v.Y(A.x[1]), x1 = v.X(B.x[0]), y1 = v.Y(B.x[1]); H.mLine(g, x0, y0, x1, y1, g.c.a('plum', 0.7), 1.4); c.fillStyle = g.c.plum; c.fillRect((x0 + x1) / 2 - 3, (y0 + y1) / 2 - 3, 6, 6); }
    if (e.M.pcm) for (const q of e.cand) { const A = e.kfs[q.a], B = e.kfs[q.b], ok = e.clq.has(q); if (A && B) H.mLine(g, v.X(A.x[0]), v.Y(A.x[1]), v.X(B.x[0]), v.Y(B.x[1]), ok ? g.c.a('plum', 0.9) : g.c.a('red', 0.4), ok ? 2.2 : 1.2, ok ? null : [4, 4]); }
    if (e.lcFlash && e.lcPair) { const [a, b2] = e.lcPair, A = e.kfs[a], B = e.kfs[b2]; if (A && B) { c.save(); c.strokeStyle = g.c.a('plum', min(1, e.lcFlash / 30)); c.lineWidth = 3; c.setLineDash([5, 4]); c.beginPath(); c.moveTo(v.X(A.x[0]), v.Y(A.x[1])); c.lineTo(v.X(B.x[0]), v.Y(B.x[1])); c.stroke(); c.restore(); } }
    const est = { x: e.x[0], y: e.x[1], th: e.x[2] }; H.fov(g, v, est, p.fov * D, 1.2, 'acc');
    c.save(); c.strokeStyle = g.c.a('blue', 0.35); c.lineWidth = 1; for (const z of e.img || []) if (z.lm) { c.beginPath(); c.moveTo(v.X(est.x), v.Y(est.y)); c.lineTo(v.X(z.lm.X[0]), v.Y(z.lm.X[1])); c.stroke(); } c.restore();
    H.dRobot(g, v, H.camOf(e.sim.p), g.c.ink, 0.1); H.dRobot(g, v, est, g.c.acc, 0.09, { fill: 'transparent' });
    // the camera image with detections: tracked (orange), new (blue), mismatches (red)
    const ir = { x: m.x + 10, y: m.y + m.h - ih - 4, w: m.w - 20, h: ih * 0.55 }, cam = H.cam(w, H.camOf(e.sim.p), { n: 160, fov: p.fov * D, maxR: 12 }); H.strip(g, ir, cam.I);
    for (const z of e.img || []) { const x = ir.x + ir.w * z.u / e.n; c.fillStyle = z.bad ? g.c.red : z.lm ? g.c.acc : g.c.blue; c.fillRect(x - 1.5, ir.y + ir.h + 2, 3, ih * 0.3); }
    if (e.M.nfr) e.flow.forEach(([a, b2], i) => { const x0 = ir.x + ir.w * a / e.n, x1 = ir.x + ir.w * b2 / e.n, y = ir.y + ir.h * (0.2 + 0.2 * (i % 4)); H.mLine(g, x0, y, x1, y, g.c.acc, 2); });
    H.text(g, e.M.nfr ? 'Camera image, optical flow of each patch (orange) and detections' : 'Camera image and detections', ir.x, ir.y - 4, { sz: 12, col: g.c.mut });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Position error (cm)', lo: 0 });
    if (e.M.nfr) H.plot(g, rr[1], [{ d: e.nfrS.d, c: 'plum' }], { title: 'Recovered factor σ (mm)', lo: 0 });
    else if (e.M.pcm) { const C = e.cand, n = max(C.length, 6); const hb = H.heat(g, rr[1], n, n, (i, j) => i >= C.length || j >= C.length ? null : i === j ? 1 : C[i].adj.has(j) ? 0.75 : 0.06, { title: 'Loop pairs that agree', col: 'plum' }); c.lineWidth = 1.6; for (let i = 0; i < C.length; i++) { c.strokeStyle = e.clq.has(C[i]) ? g.c.plum : g.c.red; c.strokeRect(hb.ox + i * hb.cs + 1, hb.oy + i * hb.cs + 1, max(1, hb.cs - 2), max(1, hb.cs - 2)); } }
    else if (e.vio) H.plot(g, rr[1], [{ d: e.bgS.d, c: 'acc', l: 'estimate' }, { d: e.bgS.d.map(() => e.trueBias[0] / D), c: 'mut', l: 'true', dash: [4, 3] }], { title: 'Gyro bias (°/s)', lab: true });
    else if (!e.b) H.plot(g, rr[1], [{ d: e.scale.d, c: 'blue' }, { d: e.scale.d.map(() => 1), c: 'mut', dash: [4, 3] }], { title: 'Scale (estimated / true distance)' });
    else if (e.M.map === 'global') H.plot(g, rr[1], [{ d: e.baT.d, c: 'blue' }], { title: 'Keyframe processing time (ms)', lo: 0 });
    else H.plot(g, rr[1], [{ d: e.trk.d, c: 'blue' }], { title: 'Tracked features', lo: 0 });
  },
  stats(e) {
    const o = [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Heading error', (e.err.th.d.at(-1) || 0).toFixed(2) + '°'], ['Keyframes / landmarks', `${e.kfs.length} / ${e.lms.filter(l => !l.dead).length}`], ['Tracked features', e.tracked + (e.lost > 2 ? ' (lost)' : '') + (e.resets ? ` · ${e.resets} reset${e.resets > 1 ? 's' : ''}` : '')]];
    if (e.M.pcm && e.p.lc) o.push(['Loops kept / rejected', `${e.clq.size} / ${e.cand.length - e.clq.size}`]); else if (e.M.lc && e.p.lc) o.push(['Loop closures', e.lc]); else if (!e.b && !e.vio) o.push(['Scale', H.fmt(e.scale.d.at(-1) || 1)]); else o.push(['Keyframe time', (e.baT.d.at(-1) || 0).toFixed(1) + ' ms']);
    return o;
  },
  leg: e => [['ink', 'True camera path'], ['acc', 'Estimate and local map'], ['blue', 'Keyframes (window solid)', 's'], ['mut', 'Older landmarks', 's'], ...(e && e.M && e.M.mesh ? [['teal', 'Mesh'], ['plum', 'Loops kept by PCM'], ['red', 'Loops rejected by PCM', 'd']] : []), ...(e && e.M && e.M.nfr ? [['plum', 'Relative-pose factors recovered from marginalised keyframes', 's']] : [])],
  click(e, x, y) { e.sim.goal(x, y); },
});
})();

/* ======================= filter-based visual-inertial odometry: MSCKF, OpenVINS-style MSCKF with FEJ, ROVIO-style robocentric photometric EKF ======================= */
(() => {
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, PI, hypot, tan } = Math, D = PI / 180, wrap = H.wrap, L = H.L;
const imuSample = (e, c) => { // same discrete IMU model as the visual-inertial optimiser
  const p = e.p, dt = e.sim.dt, [c0, c1] = e.tc, u0 = [(c1.x - c0.x) / dt, (c1.y - c0.y) / dt], u1 = [(c.x - c1.x) / dt, (c.y - c1.y) / dt], aw = [(u1[0] - u0[0]) / dt, (u1[1] - u0[1]) / dt], ct = cos(c1.th), st = sin(c1.th);
  e.tc = [c1, { ...c }]; return { w: wrap(c.th - c1.th) / dt + e.trueBias[0] + e.r.n(p.gn * D), a: [ct * aw[0] + st * aw[1] + e.trueBias[1] + e.r.n(p.an), -st * aw[0] + ct * aw[1] + e.trueBias[2] + e.r.n(p.an)] };
};
const householder = (A, rows, cols, k) => { // zero column k below row k in place (A is an array of row arrays)
  let nrm = 0; for (let i = k; i < rows; i++) nrm += A[i][k] * A[i][k]; nrm = sqrt(nrm); if (nrm < 1e-12) return; const a = A[k][k] >= 0 ? -nrm : nrm, v = []; for (let i = k; i < rows; i++) v.push(A[i][k]); v[0] -= a; const vv = v.reduce((s, x) => s + x * x, 0); if (vv < 1e-24) return;
  for (let j = 0; j < cols; j++) { let s = 0; for (let i = k; i < rows; i++) s += v[i - k] * A[i][j]; s = 2 * s / vv; for (let i = k; i < rows; i++) A[i][j] -= s * v[i - k]; }
};
const CHI95 = [0, 3.84, 5.99, 7.81, 9.49, 11.07, 12.59, 14.07, 15.51, 16.92, 18.31, 19.68, 21.03, 22.36, 23.68, 25.0, 26.3, 27.59, 28.87, 30.14, 31.41];
H.eng('msckf', {
  sim: true,
  P: { cols: 7, rows: 6, braid: 0.4, feat: 24, fov: 100, maxR: 4, px: 0.7, cam: 'mono', base: 0.12, N: 10, minTr: 3, gate: true, fej: false, gn: 0.5, an: 0.05, bg: 2, speed: 0.5, wmax: 1, nf: 12, its: 2, patch: 4, mode: 'msckf' },
  init(e) {
    const p = e.p; e.f = 160 / Math.tan(p.fov * D / 2); e.n = 320; e.sim.wmax = p.wmax; e.b = p.cam === 'stereo' ? p.base : 0;
    const c = H.camOf(e.sim.p); e.tc = [{ ...c }, { ...c }]; e.trueBias = [p.bg * D * (e.r() < 0.5 ? -1 : 1), 0.03 * (e.r() - 0.5), 0.03 * (e.r() - 0.5)];
    e.X = [c.x, c.y, c.th, 0, 0, 0, 0, 0]; e.P = L.z(8).map(r => Array.from(r)); e.P[0][0] = e.P[1][1] = 1e-6; e.P[2][2] = 1e-6; e.P[3][3] = e.P[4][4] = 1e-4; e.P[5][5] = (3 * D) ** 2; e.P[6][6] = e.P[7][7] = 0.02 ** 2;
    e.cl = []; e.tr = new Map(); e.fr = 0; e.err = H.err(); e.bgS = H.series(); e.ms = 0; e.upd = 0; e.rej = 0; e.used = 0; e.nobs = 0; e.F = []; e.img = null; e.pts = [];
    e.pathT = []; e.ell = null;
  },
  propagate(e, s) { // EKF propagation of the IMU state, with cross-covariances to clones or features
    const p = e.p, dt = e.sim.dt, X = e.X, th = p.fej && e.lastTh !== undefined ? e.lastTh : X[2], c = cos(th), sn = sin(th), ax = s.a[0] - X[6], ay = s.a[1] - X[7];
    const Jt = [(-sn * ax - c * ay) * dt, (c * ax - sn * ay) * dt], F = L.eye(8, 1);
    F[0][2] = Jt[0] * dt; F[1][2] = Jt[1] * dt; F[0][3] = dt; F[1][4] = dt; F[3][2] = Jt[0]; F[4][2] = Jt[1]; F[2][5] = -dt; F[3][6] = -c * dt; F[3][7] = sn * dt; F[4][6] = -sn * dt; F[4][7] = -c * dt; F[0][6] = -c * dt * dt; F[0][7] = sn * dt * dt; F[1][6] = -sn * dt * dt; F[1][7] = -c * dt * dt;
    const nv = X[3] + (cos(X[2]) * ax - sin(X[2]) * ay) * dt, nvy = X[4] + (sin(X[2]) * ax + cos(X[2]) * ay) * dt; e.lastTh = X[2] + (s.w - X[5]) * dt;
    X[0] += nv * dt; X[1] += nvy * dt; X[3] = nv; X[4] = nvy; X[2] += (s.w - X[5]) * dt;
    const n = e.P.length, Pn = e.P, sa = p.an, sg = p.gn * D, Q = L.z(8); Q[2][2] = (sg * dt) ** 2; Q[3][3] = Q[4][4] = (sa * dt) ** 2; Q[0][0] = Q[1][1] = (sa * dt * dt) ** 2; Q[5][5] = (0.01 * D) ** 2 * dt; Q[6][6] = Q[7][7] = 1e-6 * dt;
    // P_II = F P_II Fᵀ + Q ; P_IC = F P_IC
    const PI_ = Pn.slice(0, 8).map(r => r.slice(0, 8)), FP = L.mul(F, PI_), FPF = L.mul(FP, L.T(F));
    for (let i = 0; i < 8; i++) for (let j = 0; j < 8; j++) Pn[i][j] = FPF[i][j] + Q[i][j];
    for (let j = 8; j < n; j++) { const col = []; for (let i = 0; i < 8; i++) { let t = 0; for (let k = 0; k < 8; k++) t += F[i][k] * Pn[k][j]; col.push(t); } for (let i = 0; i < 8; i++) { Pn[i][j] = col[i]; Pn[j][i] = col[i]; } }
  },
  meas(e, c) { const p = e.p, r = e.r, n = e.n; return H.vobs(e.w, c, e.f, n, p.maxR).map(o => { const z = { fid: o.fid, u: o.u + r.n(p.px), X: o.X }; if (e.b) z.ur = e.f * (o.yc - e.b) / o.xc + n / 2 + r.n(p.px); return z; }); },
  step(e) {
    const p = e.p, t0 = performance.now(); e.sim.step(); const c = H.camOf(e.sim.p), s = imuSample(e, c); e.fr++;
    this.propagate(e, s);
    if (p.mode === 'rovio') this.rovio(e, c, s); else this.msckf(e, c);
    e.ms = 0.85 * e.ms + 0.15 * (performance.now() - t0); e.bgS.push(e.X[5] / D);
    e.err.push(hypot(e.X[0] - c.x, e.X[1] - c.y), abs(wrap(e.X[2] - c.th)) / D); e.pathT.push({ x: e.X[0], y: e.X[1] }); if (e.pathT.length > 1500) e.pathT.shift();
  },
  augment(e) { // stochastic cloning: append the current camera pose to the state
    const n = e.P.length, P = e.P; for (const r of P) r.push(0, 0, 0); for (let k = 0; k < 3; k++) P.push(new Array(n + 3).fill(0));
    for (let k = 0; k < 3; k++) { for (let j = 0; j < n; j++) { P[n + k][j] = P[k][j]; P[j][n + k] = P[j][k]; } } for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) P[n + a][n + b] = P[a][b];
    e.X.push(e.X[0], e.X[1], e.X[2]); e.cl.push({ fr: e.fr, fe: [e.X[0], e.X[1], e.X[2]] });
  },
  dropClone(e, k) { const o = 8 + 3 * k; e.X.splice(o, 3); e.P.splice(o, 3); for (const r of e.P) r.splice(o, 3); const fr = e.cl[k].fr; e.cl.splice(k, 1); for (const [fid, t] of e.tr) { const u = t.filter(q => q.fr !== fr); if (u.length) e.tr.set(fid, u); else e.tr.delete(fid); } },
  msckf(e, c) {
    const p = e.p, f = e.f, n = e.n, b = e.b; this.augment(e);
    const Z = this.meas(e, c); e.img = Z; const seen = new Set();
    for (const z of Z) { seen.add(z.fid); const t = e.tr.get(z.fid) || []; t.push({ fr: e.fr, u: z.u, ur: z.ur }); e.tr.set(z.fid, t); }
    // features whose track ended, or that span the whole window, are used now (and then forgotten)
    const ready = []; for (const [fid, t] of e.tr) { if (!seen.has(fid) || t.length >= p.N) { if (t.length >= p.minTr) ready.push([fid, t]); if (!seen.has(fid)) e.tr.delete(fid); else e.tr.set(fid, [t.at(-1)]); } }
    const rows = [], res = []; e.used = 0; e.pts = [];
    for (const [fid, t] of ready) {
      const cl = t.map(q => [e.cl.findIndex(C => C.fr === q.fr), q]).filter(([k]) => k >= 0); if (cl.length < p.minTr) continue;
      const pose = k => [e.X[8 + 3 * k], e.X[9 + 3 * k], e.X[10 + 3 * k]], lin = k => p.fej ? e.cl[k].fe : pose(k);
      // triangulate from the clone poses (Gauss–Newton on the 2D point, started from the first two rays)
      const a = pose(cl[0][0]), bb = pose(cl.at(-1)[0]), ra = a[2] + atan2(cl[0][1].u - n / 2, f), rb = bb[2] + atan2(cl.at(-1)[1].u - n / 2, f), den = cos(ra) * sin(rb) - sin(ra) * cos(rb);
      let X; if (abs(den) > 1e-3) { const tt = ((bb[0] - a[0]) * sin(rb) - (bb[1] - a[1]) * cos(rb)) / den; X = [a[0] + tt * cos(ra), a[1] + tt * sin(ra)]; } else X = [a[0] + 2 * cos(ra), a[1] + 2 * sin(ra)];
      if (b && cl[0][1].ur !== undefined) { const d = cl[0][1].u - cl[0][1].ur; if (d > 0.5) { const xc = f * b / d, yc = (cl[0][1].u - n / 2) * xc / f; X = [a[0] + cos(a[2]) * xc - sin(a[2]) * yc, a[1] + sin(a[2]) * xc + cos(a[2]) * yc]; } }
      let ok = true; for (let it = 0; it < 6 && ok; it++) { const A = [[0, 0], [0, 0]], g = [0, 0]; for (const [k, q] of cl) { const x = pose(k), cc = cos(x[2]), s2 = sin(x[2]), dx = X[0] - x[0], dy = X[1] - x[1], xc = cc * dx + s2 * dy, yc = -s2 * dx + cc * dy; if (xc < 0.1) { ok = false; break; } const i2 = 1 / (xc * xc), J = [f * (-s2 * xc - cc * yc) * i2, f * (cc * xc - s2 * yc) * i2], r = f * yc / xc + n / 2 - q.u; A[0][0] += J[0] * J[0]; A[0][1] += J[0] * J[1]; A[1][1] += J[1] * J[1]; g[0] += J[0] * r; g[1] += J[1] * r; } if (!ok) break; A[1][0] = A[0][1]; const det = A[0][0] * A[1][1] - A[0][1] ** 2; if (det < 1e-9) { ok = false; break; } X = [X[0] - (A[1][1] * g[0] - A[0][1] * g[1]) / det, X[1] - (-A[0][1] * g[0] + A[0][0] * g[1]) / det]; }
      if (!ok) continue;
      // residuals and Jacobians (clone pose and feature), then project onto the left null space of H_f
      const NX = e.X.length, M = [];
      for (const [k, q] of cl) { const x = lin(k), xe = pose(k), cc = cos(x[2]), s2 = sin(x[2]), dx = X[0] - x[0], dy = X[1] - x[1], xc = cc * dx + s2 * dy, yc = -s2 * dx + cc * dy, i2 = 1 / (xc * xc);
        const ce = cos(xe[2]), se = sin(xe[2]), dxe = X[0] - xe[0], dye = X[1] - xe[1], xce = ce * dxe + se * dye, yce = -se * dxe + ce * dye; if (xce < 0.1) { ok = false; break; }
        const row = new Array(2 + NX + 1).fill(0); row[0] = f * (-s2 * xc - cc * yc) * i2; row[1] = f * (cc * xc - s2 * yc) * i2; const o = 2 + 8 + 3 * k; row[o] = f * (s2 * xc + cc * yc) * i2; row[o + 1] = f * (-cc * xc + s2 * yc) * i2; row[o + 2] = -f * (xc * xc + yc * yc) * i2; row[2 + NX] = q.u - (f * yce / xce + n / 2); M.push(row); }
      if (!ok || M.length < 3) continue;
      householder(M, M.length, 2 + NX + 1, 0); householder(M, M.length, 2 + NX + 1, 1);
      const Ho = M.slice(2).map(r => r.slice(2, 2 + NX)), ro = M.slice(2).map(r => r[2 + NX]), m = ro.length, s2 = p.px * p.px;
      { const HP = L.mul(Ho, e.P), S = L.mul(HP, L.T(Ho)); for (let i = 0; i < m; i++) S[i][i] += s2; const Si = L.inv(S); let g2 = 0; for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) g2 += ro[i] * Si[i][j] * ro[j]; (e.nis || (e.nis = [])).push(g2 / m); if (e.nis.length > 3000) e.nis.shift(); let rr2 = 0; for (const v2 of ro) rr2 += v2 * v2; (e.rrs || (e.rrs = [])).push(sqrt(rr2 / m)); if (e.rrs.length > 3000) e.rrs.shift(); if (p.gate && g2 > (CHI95[min(m, 20)] || 3 * m)) { e.rej++; continue; } }
      for (let i = 0; i < m; i++) { rows.push(Ho[i]); res.push(ro[i]); } e.used++; e.pts.push(X);
    }
    if (rows.length) this.update(e, rows, res, p.px * p.px);
    while (e.cl.length > p.N) this.dropClone(e, 0);
    e.nobs = rows.length;
  },
  update(e, Hm, r, s2) { // information-form EKF update (cheap when there are many more rows than states)
    const n = e.X.length, P = e.P, Pi = L.inv(P), A = Pi.map(rw => rw.slice()), bvec = new Array(n).fill(0);
    for (let k = 0; k < Hm.length; k++) { const h = Hm[k]; for (let i = 0; i < n; i++) { if (!h[i]) continue; bvec[i] += h[i] * r[k] / s2; for (let j = 0; j < n; j++) if (h[j]) A[i][j] += h[i] * h[j] / s2; } }
    const Pn = L.inv(A), dx = L.mv(Pn, bvec); for (let i = 0; i < n; i++) e.X[i] += dx[i]; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) P[i][j] = 0.5 * (Pn[i][j] + Pn[j][i]); e.upd++;
  },
  rovio(e, c, s) { // features live in the state as bearing and inverse distance relative to the current camera; patches are aligned photometrically
    const p = e.p, f = e.f, n = e.n, dt = e.sim.dt; e.img = null;
    // 1. move the robocentric features with the estimated camera motion (Jacobians numerically)
    const nF = e.F.length; if (nF) { const X = e.X, th0 = X[2] - (s.w - X[5]) * dt, dth = (s.w - X[5]) * dt, dp = [X[3] * dt, X[4] * dt], c0 = cos(th0), s0 = sin(th0), dpc = [c0 * dp[0] + s0 * dp[1], -s0 * dp[0] + c0 * dp[1]];
      const mv = (mu, rho, d0, d1, dth2) => { const P0 = [cos(mu) / rho - d0, sin(mu) / rho - d1], c2 = cos(-dth2), s3 = sin(-dth2), Q = [c2 * P0[0] - s3 * P0[1], s3 * P0[0] + c2 * P0[1]]; return [atan2(Q[1], Q[0]), 1 / max(0.05, hypot(Q[0], Q[1]))]; };
      const Nn = e.X.length, Fm = L.eye(Nn, 1);
      for (let k = 0; k < nF; k++) { const o = 8 + 2 * k, mu = X[o], rho = X[o + 1], base = mv(mu, rho, dpc[0], dpc[1], dth); const h = 1e-6;
        const d = (fn, i) => { const q = fn(); Fm[o][i] = (q[0] - base[0]) / h; Fm[o + 1][i] = (q[1] - base[1]) / h; };
        d(() => mv(mu + h, rho, dpc[0], dpc[1], dth), o); d(() => mv(mu, rho + h, dpc[0], dpc[1], dth), o + 1);
        Fm[o][o + 1] = Fm[o][o + 1]; const Fo = [(mv(mu, rho, dpc[0] + h, dpc[1], dth)[0] - base[0]) / h, (mv(mu, rho, dpc[0], dpc[1] + h, dth)[0] - base[0]) / h, (mv(mu, rho, dpc[0], dpc[1], dth + h)[0] - base[0]) / h], Fr = [(mv(mu, rho, dpc[0] + h, dpc[1], dth)[1] - base[1]) / h, (mv(mu, rho, dpc[0], dpc[1] + h, dth)[1] - base[1]) / h, (mv(mu, rho, dpc[0], dpc[1], dth + h)[1] - base[1]) / h];
        // camera-frame displacement depends on velocity (x[3], x[4]) and the heading rate depends on the gyro bias (x[5])
        Fm[o][2] = Fo[0] * dpc[1] - Fo[1] * dpc[0]; Fm[o + 1][2] = Fr[0] * dpc[1] - Fr[1] * dpc[0]; e.gw = e.gw || []; e.gw[k] = [Fo[2], Fr[2]]; // heading rotates the displacement; gyro noise moves every bearing coherently
        const dvx = [c0 * dt, -s0 * dt], dvy = [s0 * dt, c0 * dt]; Fm[o][3] = Fo[0] * dvx[0] + Fo[1] * dvx[1]; Fm[o][4] = Fo[0] * dvy[0] + Fo[1] * dvy[1]; Fm[o][5] = -Fo[2] * dt; Fm[o + 1][3] = Fr[0] * dvx[0] + Fr[1] * dvx[1]; Fm[o + 1][4] = Fr[0] * dvy[0] + Fr[1] * dvy[1]; Fm[o + 1][5] = -Fr[2] * dt;
        X[o] = base[0]; X[o + 1] = base[1]; }
      const FP = L.mul(Fm, e.P), P2 = L.mul(FP, L.T(Fm)).map(r => Array.from(r)), q2 = (p.gn * D * dt) ** 2;
      for (let k = 0; k < nF; k++) { const o = 8 + 2 * k, a = e.gw[k]; P2[o][o] += 1e-7; P2[o + 1][o + 1] += 1e-7; for (let i = 0; i < 2; i++) { P2[2][o + i] += q2 * a[i]; P2[o + i][2] += q2 * a[i]; for (let k2 = 0; k2 < nF; k2++) { const o2 = 8 + 2 * k2, a2 = e.gw[k2]; for (let j = 0; j < 2; j++) P2[o + i][o2 + j] += q2 * a[i] * a2[j]; } } }
      e.P = P2; }
    // 2. render the camera image and align each feature's stored patch near its predicted pixel (iterated update)
    const cam = H.cam(e.w, c, { n, fov: p.fov * D, maxR: 12 }), I = Array.from(cam.I, v => v + e.r.n(p.px * 0.004)); e.imgI = I; const at = u => { const i = floor(u - 0.5), t = u - 0.5 - i; const a = I[max(0, min(n - 1, i))], b2 = I[max(0, min(n - 1, i + 1))]; return a + (b2 - a) * t; };
    const W = p.patch, SC = [0.8, 0.89, 1, 1.12, 1.25], cost = (k, u, sc) => { let ssd = 0; for (let j = -W; j <= W; j++) ssd += (at(u + j * sc) - e.F[k].patch[j + W]) ** 2; return ssd; },
      align = (k, u0, rng) => { let best = null; for (const sc of SC) for (let du = -rng; du <= rng; du += 0.5) { const u = u0 + du; if (u < W * 1.3 + 2 || u > n - W * 1.3 - 2) continue; const c2 = cost(k, u, sc); if (!best || c2 < best.ssd) best = { u, ssd: c2, sc }; } /* search offset and 1D scale (the patch warp) */
        if (best) { const a = cost(k, best.u - 0.5, best.sc), b2 = cost(k, best.u + 0.5, best.sc), den = a - 2 * best.ssd + b2; if (den > 1e-12) best.u += 0.25 * (a - b2) / den; } return best; };
    // iterated EKF update: every iteration starts again from the prior (X0, P0) and only the linearisation point moves, so the image counts once
    const X0 = e.X.slice(), P0 = e.P.map(r => r.slice());
    for (let it = 0; it < p.its; it++) {
      const rows = [], res = [], Nn = e.X.length; e.used = 0;
      for (let k = 0; k < e.F.length; k++) { const o = 8 + 2 * k, mu = e.X[o]; if (abs(mu) > p.fov * D / 2 - 0.02) continue; const up = f * tan(mu) + n / 2, J = f / cos(mu) ** 2, su = J * sqrt(max(0, P0[o][o])), R = (p.px + (p.ra ?? 1)) ** 2, m = p.oracle ? (() => { const q = H.proj(c, e.F[k].WX[0], e.F[k].WX[1], n, f); return q === null ? null : { u: q, ssd: 0 }; })() : align(k, up, min(10, max(2, ceil(3 * su + 1)))); if (!m || !(m.ssd <= 0.02 * (2 * W + 1)) || (m.u - up) ** 2 > (p.gk ?? 9) * (su * su + R)) { if (!it) e.F[k].miss++; continue; } /* photometric and innovation (Mahalanobis) outlier tests */ if (p.dbg && it === 0) { const q = H.proj(c, e.F[k].WX[0], e.F[k].WX[1], n, f); if (q !== null) (e.alerr || (e.alerr = [])).push([m.u - q, e.fr - e.F[k].born, up - q]); } const h = new Array(Nn).fill(0); h[o] = J; rows.push(h); res.push(m.u - up + J * (mu - X0[o])); e.F[k].miss = 0; e.used++; }
      if (!rows.length) break; const Xi = e.X; e.X = X0.slice(); e.P = P0.map(r => r.slice()); this.update(e, rows, res, (p.px + (p.ra ?? 1)) ** 2);
      if (e.X.every((x, i) => abs(x - Xi[i]) < 1e-5)) break;
    }
    // 3. drop lost features, add new ones on strong texture where the image has none
    for (let k = e.F.length - 1; k >= 0; k--) { const o = 8 + 2 * k, mu = e.X[o], rho = e.X[o + 1]; if (e.F[k].miss > 3 || abs(mu) > p.fov * D / 2 || rho < 0.1 || rho > 8) { e.X.splice(o, 2); e.P.splice(o, 2); for (const r of e.P) r.splice(o, 2); e.F.splice(k, 1); } }
    if (e.F.length < p.nf) { const taken = e.F.map((F0, k) => f * tan(e.X[8 + 2 * k]) + n / 2); const cand = []; for (let u = W + 3; u < n - W - 3; u++) { const g = abs(I[u + 1] - I[u - 1]), Dz = cam.D; let jump = false; for (let j = -W - 2; j <= W + 2; j++) if (abs(Dz[u + j + 1] - Dz[u + j]) > 0.15 * Dz[u]) jump = true; if (g > 0.08 && !jump && taken.every(t => abs(t - u) > 12)) cand.push([g, u]); } cand.sort((a, b2) => b2[0] - a[0]);
      for (const [, u] of cand) { if (e.F.length >= p.nf) break; if (e.F.some((F0, k) => abs(f * tan(e.X[8 + 2 * k]) + n / 2 - u) < 12)) continue; const patch = []; for (let j = -W; j <= W; j++) patch.push(at(u + j)); const mu = atan2(u - n / 2, f), Nn = e.X.length; e.X.push(mu, 0.6); for (const r of e.P) r.push(0, 0); e.P.push(new Array(Nn + 2).fill(0), new Array(Nn + 2).fill(0)); e.P[Nn][Nn] = (1 / f) ** 2; e.P[Nn + 1][Nn + 1] = 0.5 ** 2; const bb = atan2(u - n / 2, f), dd = cam.D[floor(u)] / cos(bb), WX = [c.x + dd * cos(c.th + bb), c.y + dd * sin(c.th + bb)]; e.F.push({ patch, miss: 0, born: e.fr, WX }); } }
    e.nobs = e.used;
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, p = e.p, ih = min(46, m.h * 0.12), mm = { x: m.x, y: m.y, w: m.w, h: m.h - ih - 10 }, v = e.v = H.view(mm, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx;
    H.dMaze(g, v, w, { a: 0.18 }); H.dPts(g, v, w.feats.map(F => [F.x, F.y]), g.c.a('ink', 0.12), 1.2);
    H.dPath(g, v, e.sim.traj.slice(-800).map(q => H.camOf(q)), g.c.a('ink', 0.3), 1.2); H.dPath(g, v, e.pathT, g.c.acc, 1.6);
    const est = { x: e.X[0], y: e.X[1], th: e.X[2] }; H.fov(g, v, est, p.fov * D, 1.2, 'acc');
    if (p.mode === 'rovio') { for (let k = 0; k < e.F.length; k++) { const mu = e.X[8 + 2 * k], rho = e.X[8 + 2 * k + 1], sr = sqrt(max(1e-9, e.P[9 + 2 * k][9 + 2 * k])), d = 1 / rho, d0 = 1 / (rho + 2 * sr), d1 = rho - 2 * sr > 0.05 ? 1 / (rho - 2 * sr) : 6, a = est.th + mu;
        c.strokeStyle = g.c.a('blue', 0.5); c.lineWidth = 3; c.beginPath(); c.moveTo(v.X(est.x + d0 * cos(a)), v.Y(est.y + d0 * sin(a))); c.lineTo(v.X(est.x + min(d1, 6) * cos(a)), v.Y(est.y + min(d1, 6) * sin(a))); c.stroke(); H.dPts(g, v, [[est.x + d * cos(a), est.y + d * sin(a)]], g.c.acc, 2.4); } }
    else { for (const q of e.cl) { c.fillStyle = g.c.a('blue', 0.6); const k = e.cl.indexOf(q), x = e.X[8 + 3 * k], y = e.X[9 + 3 * k]; c.fillRect(v.X(x) - 2, v.Y(y) - 2, 4, 4); } H.dPts(g, v, e.pts, g.c.acc, 2.6); }
    H.dEll(g, v, est.x, est.y, e.P[0][0], e.P[0][1], e.P[1][1], g.c.acc, 3);
    H.dRobot(g, v, H.camOf(e.sim.p), g.c.ink, 0.1); H.dRobot(g, v, est, g.c.acc, 0.09, { fill: 'transparent' });
    const ir = { x: m.x + 10, y: m.y + m.h - ih - 4, w: m.w - 20, h: ih * 0.55 }, cam = H.cam(w, H.camOf(e.sim.p), { n: 160, fov: p.fov * D, maxR: 12 }); H.strip(g, ir, cam.I);
    if (p.mode === 'rovio') for (let k = 0; k < e.F.length; k++) { const u = e.f * tan(e.X[8 + 2 * k]) + e.n / 2, x = ir.x + ir.w * u / e.n; c.fillStyle = e.F[k].miss ? g.c.red : g.c.acc; c.fillRect(x - 1.5, ir.y + ir.h + 2, 3, ih * 0.3); }
    else for (const z of e.img || []) { const x = ir.x + ir.w * z.u / e.n, t = e.tr.get(z.fid); c.fillStyle = t && t.length > 1 ? g.c.acc : g.c.blue; c.fillRect(x - 1.5, ir.y + ir.h + 2, 3, ih * 0.3); }
    H.text(g, p.mode === 'rovio' ? 'Camera image and tracked patches' : 'Camera image and feature tracks', ir.x, ir.y - 4, { sz: 12, col: g.c.mut });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Position error (cm)', lo: 0 });
    H.plot(g, rr[1], [{ d: e.bgS.d, c: 'acc', l: 'estimate' }, { d: e.bgS.d.map(() => e.trueBias[0] / D), c: 'mut', l: 'true', dash: [4, 3] }], { title: 'Gyro bias (°/s)', lab: true });
  },
  stats(e) { const p = e.p, o = [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Heading error', (e.err.th.d.at(-1) || 0).toFixed(2) + '°'], ['State size', e.X.length], ['Update time', e.ms.toFixed(1) + ' ms']];
    o.splice(2, 0, p.mode === 'rovio' ? ['Features in state', e.F.length] : ['Features used / rejected', `${e.used} / ${e.rej}`]); return o; },
  leg: e => [['ink', 'True camera path'], ['acc', 'Estimate'], ['blue', e && e.p.mode === 'rovio' ? 'Feature depth (±2σ)' : 'Cloned poses', 's']],
  click(e, x, y) { e.sim.goal(x, y); },
});
})();
