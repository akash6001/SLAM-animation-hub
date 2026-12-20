/* core.js: shared maths, maze world, robot simulator, solvers and drawing helpers */
(() => {
'use strict';
const H = window.H = { E: {}, MINI: {}, M: [], CAT: [] };
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot } = Math;
const TAU = H.TAU = PI * 2;

/* ---------- basic maths ---------- */
H.wrap = a => { a = (a + PI) % TAU; return a < 0 ? a + PI : a - PI; };
H.clamp = (x, a, b) => x < a ? a : x > b ? b : x;
H.lerp = (a, b, t) => a + (b - a) * t;
H.mean = a => { let s = 0; for (const x of a) s += x; return a.length ? s / a.length : 0; };
H.rms = a => { let s = 0; for (const x of a) s += x * x; return a.length ? sqrt(s / a.length) : 0; };
H.rng = seed => {
  let s = (seed >>> 0) || 1;
  const r = () => { s = (s + 0x6D2B79F5) >>> 0; let t = s; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  let sp = null;
  r.n = (sd = 1) => {
    if (sp !== null) { const v = sp; sp = null; return v * sd; }
    let u, v, q; do { u = 2 * r() - 1; v = 2 * r() - 1; q = u * u + v * v; } while (q >= 1 || q === 0);
    const m = sqrt(-2 * log(q) / q); sp = v * m; return u * m * sd;
  };
  r.int = n => floor(r() * n);
  r.pick = a => a[floor(r() * a.length)];
  r.u = (a, b) => a + (b - a) * r();
  return r;
};
H.gpdf = (x, m, s) => exp(-0.5 * ((x - m) / s) ** 2) / (s * 2.5066282746);
H.motion = (p, v, w, dt) => { const h = p.th + w * dt / 2; return { x: p.x + v * dt * cos(h), y: p.y + v * dt * sin(h), th: H.wrap(p.th + w * dt) }; };
// SE(2) helpers: a ⊕ b and a ⊖ b (relative pose of b seen from a)
H.oplus = (a, b) => ({ x: a.x + cos(a.th) * b.x - sin(a.th) * b.y, y: a.y + sin(a.th) * b.x + cos(a.th) * b.y, th: H.wrap(a.th + b.th) });
H.rel = (a, b) => { const dx = b.x - a.x, dy = b.y - a.y, c = cos(a.th), s = sin(a.th); return { x: c * dx + s * dy, y: -s * dx + c * dy, th: H.wrap(b.th - a.th) }; };
H.tf = (p, x, y) => [p.x + cos(p.th) * x - sin(p.th) * y, p.y + sin(p.th) * x + cos(p.th) * y];
H.itf = (p, x, y) => { const dx = x - p.x, dy = y - p.y, c = cos(p.th), s = sin(p.th); return [c * dx + s * dy, -s * dx + c * dy]; };
H.ell2 = (a, b, c) => { const t = (a + c) / 2, d = sqrt(((a - c) / 2) ** 2 + b * b); return [sqrt(max(t + d, 0)), sqrt(max(t - d, 0)), 0.5 * atan2(2 * b, a - c)]; };

/* ---------- small dense linear algebra (arrays of Float64Array rows) ---------- */
const L = H.L = {
  z(n, m = n) { const A = new Array(n); for (let i = 0; i < n; i++) A[i] = new Float64Array(m); return A; },
  eye(n, s = 1) { const A = L.z(n); for (let i = 0; i < n; i++) A[i][i] = s; return A; },
  cp(A) { return A.map(r => Float64Array.from(r)); },
  T(A) { const n = A.length, m = A[0].length, B = L.z(m, n); for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) B[j][i] = A[i][j]; return B; },
  mul(A, B) {
    const n = A.length, k = B.length, m = B[0].length, C = L.z(n, m);
    for (let i = 0; i < n; i++) { const Ai = A[i], Ci = C[i]; for (let l = 0; l < k; l++) { const a = Ai[l]; if (a === 0) continue; const Bl = B[l]; for (let j = 0; j < m; j++) Ci[j] += a * Bl[j]; } }
    return C;
  },
  mv(A, x) { return A.map(r => { let s = 0; for (let j = 0; j < r.length; j++) s += r[j] * x[j]; return s; }); },
  add(A, B) { return A.map((r, i) => r.map((a, j) => a + B[i][j])); },
  sub(A, B) { return A.map((r, i) => r.map((a, j) => a - B[i][j])); },
  sc(A, s) { return A.map(r => r.map(a => a * s)); },
  sym(A) { const n = A.length; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { const v = (A[i][j] + A[j][i]) / 2; A[i][j] = A[j][i] = v; } return A; },
  inv(A0) {
    const n = A0.length, A = L.cp(A0), I = L.eye(n);
    for (let c = 0; c < n; c++) {
      let p = c; for (let r = c + 1; r < n; r++) if (abs(A[r][c]) > abs(A[p][c])) p = r;
      if (p !== c) { [A[p], A[c]] = [A[c], A[p]]; [I[p], I[c]] = [I[c], I[p]]; }
      let d = A[c][c]; if (abs(d) < 1e-14) d = 1e-14;
      const Ac = A[c], Ic = I[c];
      for (let j = 0; j < n; j++) { Ac[j] /= d; Ic[j] /= d; }
      for (let r = 0; r < n; r++) { if (r === c) continue; const f = A[r][c]; if (f === 0) continue; const Ar = A[r], Ir = I[r]; for (let j = 0; j < n; j++) { Ar[j] -= f * Ac[j]; Ir[j] -= f * Ic[j]; } }
    }
    return I;
  },
  det2(A) { return A[0][0] * A[1][1] - A[0][1] * A[1][0]; },
};
// dense SPD solve on a flat array (overwrites A); returns x with A x = b
H.chol = (A, b, n) => {
  for (let j = 0; j < n; j++) {
    const rj = j * n; let s = A[rj + j];
    for (let k = 0; k < j; k++) s -= A[rj + k] * A[rj + k];
    const d = sqrt(s > 1e-12 ? s : 1e-12); A[rj + j] = d;
    for (let i = j + 1; i < n; i++) { const ri = i * n; let t = A[ri + j]; for (let k = 0; k < j; k++) t -= A[ri + k] * A[rj + k]; A[ri + j] = t / d; }
  }
  const y = new Float64Array(n);
  for (let i = 0; i < n; i++) { const ri = i * n; let t = b[i]; for (let k = 0; k < i; k++) t -= A[ri + k] * y[k]; y[i] = t / A[ri + i]; }
  const x = new Float64Array(n);
  for (let i = n - 1; i >= 0; i--) { let t = y[i]; for (let k = i + 1; k < n; k++) t -= A[k * n + i] * x[k]; x[i] = t / A[i * n + i]; }
  return x;
};

/* ---------- generic nonlinear least squares (Gauss-Newton / Levenberg-Marquardt) ---------- */
class NLS {
  constructor() { this.v = []; this.f = []; this.lam = 1e-3; this.n = 0; }
  add(x, fixed = false, ang = []) { this.v.push({ x: Float64Array.from(x), fx: fixed, ang, o: -1 }); return this.v.length - 1; }
  fac(vars, res, w = 1, rob = null, tag = 0) { const f = { vars, res, w, rob, tag, wr: 1, e2: 0 }; this.f.push(f); return f; }
  index() { let o = 0; for (const v of this.v) { if (v.fx) { v.o = -1; continue; } v.o = o; o += v.x.length; } this.n = o; }
  wres(f, xs) { const r = f.res(xs); const w = f.w; if (typeof w === 'number') { if (w !== 1) for (let i = 0; i < r.length; i++) r[i] *= w; } else for (let i = 0; i < r.length; i++) r[i] *= w[i]; return r; }
  rc(f, e2) { const R = f.rob; if (!R || R.t === 'none') return [e2, 1]; const k = R.k, e = sqrt(e2); if (R.t === 'huber') return e <= k ? [e2, 1] : [2 * k * e - k * k, k / e]; if (R.t === 'cauchy') return [k * k * log(1 + e2 / (k * k)), 1 / (1 + e2 / (k * k))]; if (R.t === 'gm') { const d = k * k + e2; return [k * k * e2 / d, (k * k / d) ** 2]; } return [e2, 1]; }
  cost() { let c = 0; for (const f of this.f) { const r = this.wres(f, f.vars.map(i => this.v[i].x)); let e2 = 0; for (const x of r) e2 += x * x; c += this.rc(f, e2)[0]; } return c; }
  lin() {
    const n = this.n, A = new Float64Array(n * n), b = new Float64Array(n); let chi = 0;
    for (const f of this.f) {
      const xs = f.vars.map(i => this.v[i].x), r0 = this.wres(f, xs);
      let e2 = 0; for (const x of r0) e2 += x * x;
      const [c, wr] = this.rc(f, e2); chi += c; f.wr = wr; f.e2 = e2;
      const Js = f.vars.map(i => {
        const v = this.v[i]; if (v.fx) return null; const J = [];
        for (let k = 0; k < v.x.length; k++) { const o = v.x[k], h = 1e-6 * max(1, abs(o)); v.x[k] = o + h; const rp = this.wres(f, xs); v.x[k] = o - h; const rm = this.wres(f, xs); v.x[k] = o; const d = new Float64Array(rp.length); for (let q = 0; q < rp.length; q++) d[q] = (rp[q] - rm[q]) / (2 * h); J.push(d); }
        return J;
      });
      for (let a = 0; a < f.vars.length; a++) {
        const Ja = Js[a]; if (!Ja) continue; const oa = this.v[f.vars[a]].o;
        for (let k = 0; k < Ja.length; k++) { let s = 0; for (let q = 0; q < r0.length; q++) s += Ja[k][q] * r0[q]; b[oa + k] += wr * s; }
        for (let c2 = 0; c2 < f.vars.length; c2++) {
          const Jc = Js[c2]; if (!Jc) continue; const oc = this.v[f.vars[c2]].o;
          for (let k = 0; k < Ja.length; k++) for (let l = 0; l < Jc.length; l++) { let s = 0; for (let q = 0; q < r0.length; q++) s += Ja[k][q] * Jc[l][q]; A[(oa + k) * n + oc + l] += wr * s; }
        }
      }
    }
    return { A, b, chi };
  }
  step(lm = true) {
    this.index(); const n = this.n; if (!n) return { chi: this.cost(), ok: true, dx: 0 };
    const { A, b, chi } = this.lin();
    const bk = this.v.map(v => Float64Array.from(v.x));
    for (let i = 0; i < n; i++) A[i * n + i] = A[i * n + i] * (1 + (lm ? this.lam : 0)) + 1e-9;
    const dx = H.chol(A, b.map(x => -x), n);
    let nd = 0;
    for (const v of this.v) { if (v.fx) continue; for (let k = 0; k < v.x.length; k++) { v.x[k] += dx[v.o + k]; nd += dx[v.o + k] ** 2; } for (const k of v.ang) v.x[k] = H.wrap(v.x[k]); }
    const c2 = this.cost();
    if (lm) {
      if (c2 > chi) { this.v.forEach((v, i) => v.x.set(bk[i])); this.lam = min(this.lam * 5, 1e6); return { chi, ok: false, dx: 0 }; }
      this.lam = max(this.lam / 3, 1e-7);
    }
    return { chi: c2, ok: true, dx: sqrt(nd) };
  }
  solve(it = 10, lm = true) { let r; for (let i = 0; i < it; i++) { r = this.step(lm); if (r.ok && r.dx < 1e-7) break; } return r; }
  // marginal covariance blocks for listed variables (dense inverse)
  cov(ids) {
    this.index(); const n = this.n; const { A } = this.lin(); for (let i = 0; i < n; i++) A[i * n + i] += 1e-9;
    const out = {};
    // Cholesky once: reuse H.chol per column (n small)
    for (const id of ids) {
      const v = this.v[id]; if (v.fx) { out[id] = null; continue; } const d = v.x.length, B = L.z(d);
      for (let k = 0; k < d; k++) { const e = new Float64Array(n); e[v.o + k] = 1; const x = H.chol(Float64Array.from(A), e, n); for (let l = 0; l < d; l++) B[l][k] = x[v.o + l]; }
      out[id] = B;
    }
    return out;
  }
}
H.NLS = NLS;
// common residuals
H.R = {
  between: (z) => (xs) => { const a = xs[0], b = xs[1]; const c = cos(a[2]), s = sin(a[2]), dx = b[0] - a[0], dy = b[1] - a[1]; return [c * dx + s * dy - z.x, -s * dx + c * dy - z.y, H.wrap(b[2] - a[2] - z.th)]; },
  prior: (z) => (xs) => { const a = xs[0]; return [a[0] - z[0], a[1] - z[1], H.wrap(a[2] - z[2])]; },
  pos: (z) => (xs) => [xs[0][0] - z[0], xs[0][1] - z[1]],
  rb: (z) => (xs) => { const p = xs[0], l = xs[1], dx = l[0] - p[0], dy = l[1] - p[1]; return [hypot(dx, dy) - z.r, H.wrap(atan2(dy, dx) - p[2] - z.b)]; },
  bear: (z) => (xs) => { const p = xs[0], l = xs[1]; return [H.wrap(atan2(l[1] - p[1], l[0] - p[0]) - p[2] - z)]; },
};

/* ---------- maze world ---------- */
class World {
  constructor(seed, o = {}) {
    const r = H.rng(seed * 7919 + 13); this.seed = seed; this.o = o;
    const C = this.C = o.cols || 8, R = this.R = o.rows || 8, cs = this.cs = o.cell || 1;
    this.w = C * cs; this.h = R * cs;
    this.V = Array.from({ length: R }, () => new Uint8Array(C + 1).fill(1));
    this.Hw = Array.from({ length: R + 1 }, () => new Uint8Array(C).fill(1));
    const shape = o.shape || 'maze';
    if (shape === 'open' || shape === 'rooms') {
      for (let y = 0; y < R; y++) for (let x = 1; x < C; x++) this.V[y][x] = 0;
      for (let y = 1; y < R; y++) for (let x = 0; x < C; x++) this.Hw[y][x] = 0;
      if (shape === 'rooms') { // partition walls with doorways
        const mx = floor(C / 2), my = floor(R / 2);
        for (let y = 0; y < R; y++) this.V[y][mx] = 1; for (let x = 0; x < C; x++) this.Hw[my][x] = 1;
        this.V[r.int(my)][mx] = 0; this.V[my + r.int(R - my)][mx] = 0; this.Hw[my][r.int(mx)] = 0; this.Hw[my][mx + r.int(C - mx)] = 0;
        for (let k = 0; k < (o.blocks ?? 3); k++) { const x = 1 + r.int(C - 2), y = 1 + r.int(R - 2); if (x === mx || y === my) continue; this.V[y][x] = 1; }
      }
    } else if (shape === 'corridor') {
      for (let y = 0; y < R; y++) for (let x = 1; x < C; x++) this.V[y][x] = 0;
      for (let y = 1; y < R; y++) for (let x = 0; x < C; x++) this.Hw[y][x] = 0;
    } else {
      const vis = new Uint8Array(C * R), st = [[r.int(C), r.int(R)]]; vis[st[0][1] * C + st[0][0]] = 1;
      while (st.length) {
        const [x, y] = st[st.length - 1], nb = [];
        if (x > 0 && !vis[y * C + x - 1]) nb.push([x - 1, y, 'W']);
        if (x < C - 1 && !vis[y * C + x + 1]) nb.push([x + 1, y, 'E']);
        if (y > 0 && !vis[(y - 1) * C + x]) nb.push([x, y - 1, 'N']);
        if (y < R - 1 && !vis[(y + 1) * C + x]) nb.push([x, y + 1, 'S']);
        if (!nb.length) { st.pop(); continue; }
        const [nx, ny, d] = r.pick(nb); this.carve(x, y, d); vis[ny * C + nx] = 1; st.push([nx, ny]);
      }
      const braid = o.braid ?? 0.2;
      for (let y = 0; y < R; y++) for (let x = 0; x < C; x++) {
        const w = this.walls(x, y); if (w.length < 3 || r() >= braid) continue;
        const cand = w.filter(d => (d === 'W' && x > 0) || (d === 'E' && x < C - 1) || (d === 'N' && y > 0) || (d === 'S' && y < R - 1));
        if (cand.length) this.carve(x, y, r.pick(cand));
      }
      const op = o.open ?? 0;
      for (let k = 0; k < op * C * R; k++) { const x = r.int(C), y = r.int(R), d = r.pick(['E', 'S']); if ((d === 'E' && x < C - 1) || (d === 'S' && y < R - 1)) this.carve(x, y, d); }
    }
    this.build(r, o);
  }
  carve(x, y, d) { if (d === 'W') this.V[y][x] = 0; else if (d === 'E') this.V[y][x + 1] = 0; else if (d === 'N') this.Hw[y][x] = 0; else this.Hw[y + 1][x] = 0; }
  walls(x, y) { const w = []; if (this.Hw[y][x]) w.push('N'); if (this.Hw[y + 1][x]) w.push('S'); if (this.V[y][x]) w.push('W'); if (this.V[y][x + 1]) w.push('E'); return w; }
  nb(id) { const C = this.C, x = id % C, y = (id / C) | 0, o = []; if (!this.V[y][x]) o.push(id - 1); if (!this.V[y][x + 1]) o.push(id + 1); if (!this.Hw[y][x]) o.push(id - C); if (!this.Hw[y + 1][x]) o.push(id + C); return o; }
  ctr(id) { return { x: (id % this.C + 0.5) * this.cs, y: (((id / this.C) | 0) + 0.5) * this.cs }; }
  cell(x, y) { const c = H.clamp(floor(x / this.cs), 0, this.C - 1), r = H.clamp(floor(y / this.cs), 0, this.R - 1); return r * this.C + c; }
  bfs(a, b) {
    const N = this.C * this.R, prev = new Int32Array(N).fill(-1); prev[a] = a; const q = [a];
    for (let i = 0; i < q.length; i++) { const u = q[i]; if (u === b) break; for (const v of this.nb(u)) if (prev[v] < 0) { prev[v] = u; q.push(v); } }
    if (prev[b] < 0) return [a]; const p = [b]; while (p[0] !== a) p.unshift(prev[p[0]]); return p;
  }
  dfsRoute(start, r) {
    const N = this.C * this.R, vis = new Uint8Array(N), route = [start], st = [start]; vis[start] = 1;
    while (st.length) {
      const u = st[st.length - 1], nb = this.nb(u).filter(v => !vis[v]);
      if (!nb.length) { st.pop(); if (st.length) route.push(st[st.length - 1]); continue; }
      const v = r.pick(nb); vis[v] = 1; st.push(v); route.push(v);
    }
    return route;
  }
  build(r, o) {
    const C = this.C, R = this.R, cs = this.cs; const segs = [];
    for (let y = 0; y < R; y++) for (let x = 0; x <= C; x++) if (this.V[y][x]) segs.push({ x1: x * cs, y1: y * cs, x2: x * cs, y2: (y + 1) * cs, k: 0, i: y, j: x });
    for (let y = 0; y <= R; y++) for (let x = 0; x < C; x++) if (this.Hw[y][x]) segs.push({ x1: x * cs, y1: y * cs, x2: (x + 1) * cs, y2: y * cs, k: 1, i: y, j: x });
    this.segs = segs;
    // landmarks at wall junctions
    const lms = [], dens = o.lm ?? 0.35;
    for (let j = 0; j <= R; j++) for (let i = 0; i <= C; i++) {
      const n = (j > 0 && this.V[j - 1][i]) + (j < R && this.V[j][i]) + (i > 0 && this.Hw[j][i - 1]) + (i < C && this.Hw[j][i]);
      if (!n) continue; const inner = i > 0 && j > 0 && i < C && j < R;
      if (r() < dens * (inner ? 1.4 : 0.6)) lms.push({ x: i * cs, y: j * cs, id: lms.length });
    }
    this.lms = lms;
    // wall features (for cameras) and texture parameters
    this.tx = new Map(); const feats = [];
    for (const s of segs) for (let side = 0; side < 2; side++) {
      const key = this.key(s.k, s.i, s.j, side), rr = H.rng(key * 2654435761 + this.seed);
      const fd = o.feat ?? 3, nf = fd > 6 ? 1 + floor(fd * (0.5 + 0.5 * rr())) : 1 + rr.int(fd), fs = [];
      for (let q = 0; q < nf; q++) fs.push(0.12 + 0.76 * rr());
      const t = { a1: 0.12 + 0.1 * rr(), f1: 1 + rr.int(4), p1: rr() * TAU, a2: 0.06 + 0.06 * rr(), f2: 5 + rr.int(6), p2: rr() * TAU, base: 0.35 + 0.3 * rr(), st: [rr(), rr()], sa: [rr.n(0.15), rr.n(0.15)], fs, fa: fs.map(() => (rr() < 0.5 ? -1 : 1) * (0.25 + 0.15 * rr())) };
      this.tx.set(key, t);
      for (const f of fs) {
        const nx = s.k === 0 ? (side === 0 ? -1 : 1) : 0, ny = s.k === 1 ? (side === 0 ? -1 : 1) : 0;
        feats.push({ x: s.k === 0 ? s.x1 : s.x1 + f * cs, y: s.k === 0 ? s.y1 + f * cs : s.y1, nx, ny, id: feats.length, key });
      }
    }
    this.feats = feats; this._df = null;
  }
  key(k, i, j, side) { return ((k * 64 + i) * 64 + j) * 2 + side; }
  tex(key, s) { // texture intensity along a wall face, s in [0, cs)
    const t = this.tx.get(key); if (!t) return 0.5; const u = s / this.cs;
    let v = t.base + t.a1 * sin(TAU * t.f1 * u + t.p1) + t.a2 * sin(TAU * t.f2 * u + t.p2);
    if (u > t.st[0]) v += t.sa[0]; if (u > t.st[1]) v += t.sa[1];
    for (let q = 0; q < t.fs.length; q++) { const d = (u - t.fs[q]) / 0.035; v += t.fa[q] * exp(-d * d); }
    return H.clamp(v, 0.02, 0.98);
  }
  // DDA ray cast against cell-edge walls
  ray(x, y, a, maxR = 20) {
    const cs = this.cs, dx = cos(a), dy = sin(a);
    let c = floor(x / cs), r = floor(y / cs);
    if (c < 0 || r < 0 || c >= this.C || r >= this.R) return { d: 0, x, y };
    const sx = dx > 0 ? 1 : -1, sy = dy > 0 ? 1 : -1, tdx = abs(cs / dx), tdy = abs(cs / dy);
    let tx = dx > 0 ? ((c + 1) * cs - x) / dx : dx < 0 ? (c * cs - x) / dx : Infinity;
    let ty = dy > 0 ? ((r + 1) * cs - y) / dy : dy < 0 ? (r * cs - y) / dy : Infinity;
    for (let it = 0; it < 400; it++) {
      if (tx < ty) {
        if (tx > maxR) return { d: Infinity };
        const vc = sx > 0 ? c + 1 : c;
        if (this.V[r][vc]) { const hy = y + dy * tx; return { d: tx, x: x + dx * tx, y: hy, key: this.key(0, r, vc, sx > 0 ? 0 : 1), s: hy - r * cs }; }
        c += sx; tx += tdx;
      } else {
        if (ty > maxR) return { d: Infinity };
        const hr = sy > 0 ? r + 1 : r;
        if (this.Hw[hr][c]) { const hx = x + dx * ty; return { d: ty, x: hx, y: y + dy * ty, key: this.key(1, hr, c, sy > 0 ? 0 : 1), s: hx - c * cs }; }
        r += sy; ty += tdy;
      }
      if (c < 0 || r < 0 || c >= this.C || r >= this.R) return { d: Infinity };
    }
    return { d: Infinity };
  }
  rayD(x, y, a, maxR = 20) { return this.ray(x, y, a, maxR).d; }
  sees(x, y, px, py, tol = 0.06) { const d = hypot(px - x, py - y); if (d < 1e-6) return true; return this.rayD(x, y, atan2(py - y, px - x), d + 1) >= d - tol; }
  // distance field (to nearest wall), lazily computed
  df() {
    if (this._df) return this._df;
    const res = 0.05, nx = ceil(this.w / res) + 1, ny = ceil(this.h / res) + 1, d = new Float32Array(nx * ny), cs = this.cs, C = this.C, R = this.R;
    const segAt = []; for (let i = 0; i < C * R; i++) segAt.push([]);
    for (const s of this.segs) { const mx = (s.x1 + s.x2) / 2, my = (s.y1 + s.y2) / 2; for (let yy = -1; yy <= 1; yy++) for (let xx = -1; xx <= 1; xx++) { const cx = floor(mx / cs + xx * 0.5), cy = floor(my / cs + yy * 0.5); if (cx >= 0 && cy >= 0 && cx < C && cy < R) { const a = segAt[cy * C + cx]; if (a[a.length - 1] !== s) a.push(s); } } }
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const px = i * res, py = j * res, c0 = H.clamp(floor(px / cs), 0, C - 1), r0 = H.clamp(floor(py / cs), 0, R - 1); let b = 9;
      for (let yy = max(0, r0 - 1); yy <= min(R - 1, r0 + 1); yy++) for (let xx = max(0, c0 - 1); xx <= min(C - 1, c0 + 1); xx++) for (const s of segAt[yy * C + xx]) { const q = H.dseg(px, py, s.x1, s.y1, s.x2, s.y2); if (q < b) b = q; }
      d[j * nx + i] = b;
    }
    return (this._df = { d, nx, ny, res });
  }
  dist(x, y) {
    const D = this.df(), fx = x / D.res, fy = y / D.res; let i = floor(fx), j = floor(fy);
    if (i < 0 || j < 0 || i >= D.nx - 1 || j >= D.ny - 1) return 1;
    const u = fx - i, v = fy - j, k = j * D.nx + i;
    return (D.d[k] * (1 - u) + D.d[k + 1] * u) * (1 - v) + (D.d[k + D.nx] * (1 - u) + D.d[k + D.nx + 1] * u) * v;
  }
  inside(x, y) { return x > 0 && y > 0 && x < this.w && y < this.h; }
}
H.dseg = (px, py, x1, y1, x2, y2) => { const dx = x2 - x1, dy = y2 - y1, l = dx * dx + dy * dy; let t = l ? ((px - x1) * dx + (py - y1) * dy) / l : 0; t = t < 0 ? 0 : t > 1 ? 1 : t; return hypot(px - x1 - t * dx, py - y1 - t * dy); };
H.World = World;

/* ---------- robot simulator ---------- */
class Sim {
  constructor(world, seed, o = {}) {
    this.w = world; this.r = H.rng(seed * 31 + 7); this.dt = 0.1; this.vmax = o.speed || 0.6; this.wmax = 2.2;
    const start = o.start ?? world.cell(world.w / 2, world.h / 2);
    const c = world.ctr(start); this.route = world.dfsRoute(start, this.r); this.ri = 1;
    const n = world.ctr(this.route[1] ?? start);
    this.p = { x: c.x, y: c.y, th: atan2(n.y - c.y, n.x - c.x) };
    this.mode = 'auto'; this.keys = {}; this.t = 0; this.traj = [{ ...this.p }]; this.u = { v: 0, w: 0, dt: this.dt }; this.loops = 0;
  }
  goal(x, y) { if (!this.w.inside(x, y)) return; this.mode = 'goal'; this.route = this.w.bfs(this.w.cell(this.p.x, this.p.y), this.w.cell(x, y)); this.ri = 0; }
  ctrl() {
    const p = this.p;
    if (this.mode === 'ext') return this.uext || { v: 0, w: 0 };
    if (this.mode === 'keys') { const k = this.keys; return { v: ((k.u ? 1 : 0) - (k.d ? 0.6 : 0)) * this.vmax, w: ((k.r ? 1 : 0) - (k.l ? 1 : 0)) * 1.6 }; }
    if (this.mode === 'frontier') this.frontier();
    if (this.ri >= this.route.length) {
      if (this.mode === 'goal') return { v: 0, w: 0 };
      if (this.mode === 'frontier' && this.X && !this.X.finished) return { v: 0, w: 0.6 };
      const cur = this.w.cell(p.x, p.y); let g = cur; for (let k = 0; k < 8 && g === cur; k++) g = this.r.int(this.w.C * this.w.R);
      this.route = this.w.bfs(cur, g); this.ri = 1; this.loops++;
      if (this.route.length < 2) return { v: 0, w: 0.5 };
    }
    const q = this.route[this.ri], t = typeof q === 'number' ? this.w.ctr(q) : q, d = hypot(t.x - p.x, t.y - p.y);
    if (d < (typeof q === 'number' ? 0.1 : 0.15)) { this.ri++; return this.ctrl(); }
    let hx = t.x - p.x, hy = t.y - p.y;
    if (typeof q !== 'number') { const L = hypot(hx, hy) || 1, dw = this.w.dist(p.x, p.y); hx /= L; hy /= L; if (dw < 0.3) { const W = this.w, gx = W.dist(p.x + 0.02, p.y) - W.dist(p.x - 0.02, p.y), gy = W.dist(p.x, p.y + 0.02) - W.dist(p.x, p.y - 0.02), gl = hypot(gx, gy) || 1, f = 1.5 * (0.3 - dw) / 0.2; hx += f * gx / gl; hy += f * gy / gl; } }
    const e = H.wrap(atan2(hy, hx) - p.th);
    return { v: this.vmax * max(0, cos(e)) ** 4, w: H.clamp(3 * e, -this.wmax, this.wmax) };
  }
  // sandbox driving mode: frontier exploration from the true pose with noise-free scans (H.Explorer in eng-explore.js); wanders once nothing is left
  frontier() {
    if (this.ft === this.t) return; this.ft = this.t;
    const X = this.X || (this.X = new H.Explorer(this.w)); if (X.finished) return;
    if (this.t % 4 === 0 || !X.G.ver || this.ri >= this.route.length) { X.sense(this.p, H.Explorer.scan(this.w, this.p, 120, 2.5)); X.sp = { ...this.p }; }
    if (this.t >= (this.fp ?? 0) || this.ri >= this.route.length) { this.fp = this.t + 10; this.route = X.next(this.p, this.t) || []; this.ri = 0; }
  }
  step() {
    const u = this.ctrl(), np = H.motion(this.p, u.v, u.w, this.dt);
    let v = u.v; if (this.w.dist(np.x, np.y) < 0.12 && this.w.dist(np.x, np.y) < this.w.dist(this.p.x, this.p.y)) { v = 0; np.x = this.p.x; np.y = this.p.y; }
    this.p = np; this.t++; this.u = { v, w: u.w, dt: this.dt };
    if (this.t % 3 === 0) { this.traj.push({ ...np }); if (this.traj.length > 4000) this.traj.shift(); }
    return this.u;
  }
  odo(u, a) { const r = this.r; return { v: u.v + r.n(sqrt(a[0] * u.v * u.v + a[1] * u.w * u.w) + 1e-4), w: u.w + r.n(sqrt(a[2] * u.v * u.v + a[3] * u.w * u.w) + 1e-4), dt: u.dt }; }
  scan(p, n, fov, maxR, sd, outl = 0) {
    const a0 = fov >= TAU - 1e-6 ? -PI : -fov / 2, da = fov >= TAU - 1e-6 ? TAU / n : fov / (n - 1), z = new Float64Array(n), an = new Float64Array(n);
    for (let i = 0; i < n; i++) { an[i] = a0 + i * da; let d = this.w.rayD(p.x, p.y, p.th + an[i], maxR); if (d < Infinity) { d += this.r.n(sd); if (outl && this.r() < outl) d *= this.r(); } z[i] = d; }
    return { z, a: an, maxR };
  }
  lms(p, maxR, fov, sr, sb, lms = this.w.lms) {
    const o = [];
    for (const l of lms) {
      const dx = l.x - p.x, dy = l.y - p.y, d = hypot(dx, dy); if (d > maxR || d < 0.05) continue;
      const b = H.wrap(atan2(dy, dx) - p.th); if (abs(b) > fov / 2) continue;
      if (!this.w.sees(p.x, p.y, l.x, l.y)) continue;
      o.push({ id: l.id, r: d + this.r.n(sr), b: H.wrap(b + this.r.n(sb)) });
    }
    return o;
  }
}
H.Sim = Sim;

/* ---------- occupancy grid ---------- */
class Grid {
  constructor(w, h, res, x0 = 0, y0 = 0, init = 0) { this.res = res; this.nx = ceil(w / res); this.ny = ceil(h / res); this.x0 = x0; this.y0 = y0; this.d = new Float32Array(this.nx * this.ny).fill(init); this.ver = 0; }
  idx(x, y) { const i = floor((x - this.x0) / this.res), j = floor((y - this.y0) / this.res); return i < 0 || j < 0 || i >= this.nx || j >= this.ny ? -1 : j * this.nx + i; }
  at(x, y, def = 0) { const k = this.idx(x, y); return k < 0 ? def : this.d[k]; }
  clone() { const g = Object.create(Grid.prototype); Object.assign(g, this); g.d = Float32Array.from(this.d); g._cv = null; g._st = null; return g; }
  // walk cells from (ax,ay) to (bx,by); fn(k, isLast)
  trace(ax, ay, bx, by, fn) {
    const r = this.res, x0 = (ax - this.x0) / r, y0 = (ay - this.y0) / r, x1 = (bx - this.x0) / r, y1 = (by - this.y0) / r;
    let i = floor(x0), j = floor(y0); const ie = floor(x1), je = floor(y1), dx = x1 - x0, dy = y1 - y0;
    const sx = dx > 0 ? 1 : -1, sy = dy > 0 ? 1 : -1, tdx = dx ? abs(1 / dx) : Infinity, tdy = dy ? abs(1 / dy) : Infinity;
    let tx = dx > 0 ? (i + 1 - x0) * tdx : dx < 0 ? (x0 - i) * tdx : Infinity, ty = dy > 0 ? (j + 1 - y0) * tdy : dy < 0 ? (y0 - j) * tdy : Infinity;
    for (let n = 0; n < 4000; n++) {
      const last = i === ie && j === je;
      if (i >= 0 && j >= 0 && i < this.nx && j < this.ny) fn(j * this.nx + i, last);
      if (last) break;
      if (tx < ty) { i += sx; tx += tdx; } else { j += sy; ty += tdy; }
      if (tx > 1.0001 && ty > 1.0001 && !(i === ie && j === je)) { if (i >= 0 && j >= 0 && i < this.nx && j < this.ny) fn(j * this.nx + i, true); break; }
    }
  }
  // log-odds scan insertion, as OctoMap does it: each cell gets at most one update per scan, and a cell that any beam
  // ends in counts as a hit even if other beams pass through it. Without this, cells at wall ends (door jambs) get one
  // hit and many misses per scan and erode away.
  insert(p, scan, lf = -0.4, lo = 0.85, lo_min = -4, lo_max = 4, maxR) {
    const d = this.d, mr = maxR ?? scan.maxR, n = this.nx * this.ny;
    if (!this._st || this._st.length !== n) { this._st = new Int32Array(n); this._sn = 0; }
    const st = this._st, sh = ++this._sn * 2, sf = sh + 1, hits = []; // st[k] = sh: hit this scan, sf: already freed this scan
    const clamp = v => v < lo_min ? lo_min : v > lo_max ? lo_max : v;
    for (let i = 0; i < scan.z.length; i++) {
      const z = scan.z[i]; if (!(z < mr && z < Infinity)) continue; const a = p.th + scan.a[i], k = this.idx(p.x + z * cos(a), p.y + z * sin(a));
      if (k >= 0 && st[k] !== sh) { st[k] = sh; hits.push(k); }
    }
    for (let i = 0; i < scan.z.length; i++) {
      const z = scan.z[i], hit = z < mr && z < Infinity, rr = hit ? z : mr, a = p.th + scan.a[i];
      this.trace(p.x, p.y, p.x + rr * cos(a), p.y + rr * sin(a), (k, last) => { if ((last && hit) || st[k] === sh || st[k] === sf) return; st[k] = sf; d[k] = clamp(d[k] + lf); });
    }
    for (const k of hits) d[k] = clamp(d[k] + lo);
    if (this._sn > 1e9) { this._st.fill(0); this._sn = 0; }
    this.ver++;
  }
}
H.Grid = Grid;

/* ---------- theme palette ---------- */
const PAL = {
  alu: {
    light: { bg: '#e9eaec', panel: '#f9f9fa', ink: '#16171a', mut: '#6b7078', line: '#c6c9ce', faint: '#e2e4e7', acc: '#ff4f00', blue: '#1f5fd6', teal: '#00897b', red: '#d0021b', gold: '#b88a00', plum: '#8e3fb0' },
    dark: { bg: '#141517', panel: '#1b1d20', ink: '#e8e9eb', mut: '#9aa0a8', line: '#3a3d43', faint: '#25282c', acc: '#ff6a2a', blue: '#6aa0ff', teal: '#35c2ae', red: '#ff5a5f', gold: '#e2bb4d', plum: '#c58be0' },
  },
  paper: {
    light: { bg: '#f3f2ee', panel: '#ffffff', ink: '#111111', mut: '#666666', line: '#d5d2ca', faint: '#ecebe6', acc: '#f04a00', blue: '#1a56c4', teal: '#007a6e', red: '#c4001a', gold: '#a37b00', plum: '#8434a6' },
    dark: { bg: '#0a0a0b', panel: '#131315', ink: '#f2f2f2', mut: '#a3a3a3', line: '#333336', faint: '#1d1d20', acc: '#ff6b2e', blue: '#74a6ff', teal: '#3fcab5', red: '#ff6268', gold: '#e8c254', plum: '#cc93e6' },
  },
  mat: {
    light: { bg: '#dde5e0', panel: '#f2f6f3', ink: '#13201a', mut: '#58675e', line: '#b7c5bc', faint: '#d6dfd9', acc: '#f04e00', blue: '#1b58c2', teal: '#007767', red: '#c50f2c', gold: '#a07800', plum: '#86389f' },
    dark: { bg: '#0e1813', panel: '#14221b', ink: '#e3ece6', mut: '#95a89c', line: '#2c4035', faint: '#1b2c23', acc: '#ff7136', blue: '#79a9ff', teal: '#41cbb4', red: '#ff666b', gold: '#e5c35c', plum: '#cd96e6' },
  },
  blueprint: {
    dark: { bg: '#0f336e', panel: '#133d80', ink: '#f2f6ff', mut: '#aec3e8', line: '#3e68ab', faint: '#1a4790', acc: '#ff8a3d', blue: '#9cd4ff', teal: '#62e8d0', red: '#ff7b7b', gold: '#ffd45e', plum: '#e7adff' },
  },
};
H.SKINS = [['alu', 'Aluminium'], ['paper', 'Paper'], ['mat', 'Cutting mat'], ['blueprint', 'Blueprint']];
H.skin = () => { const s = document.documentElement.dataset.skin; return PAL[s] ? s : 'alu'; };
H.theme = () => { const t = document.documentElement.dataset.theme; if (t === 'dark' || t === 'light') return t; return matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light'; };
const hex = h => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)];
H.pal = () => { const sk = H.skin(), md = PAL[sk][H.theme()] ? H.theme() : 'dark', P = PAL[sk][md]; const c = {}; for (const k in P) c[k] = P[k]; c.dark = md === 'dark'; c.key = sk + md; c.rgb = {}; for (const k in P) c.rgb[k] = hex(P[k]); c.a = (k, a) => { const v = c.rgb[k]; return `rgba(${v[0]},${v[1]},${v[2]},${a})`; }; return c; };

/* ---------- drawing helpers ---------- */
H.view = (rect, x0, y0, x1, y1, pad = 10) => {
  const s = min((rect.w - 2 * pad) / max(x1 - x0, 1e-9), (rect.h - 2 * pad) / max(y1 - y0, 1e-9));
  const ox = rect.x + (rect.w - s * (x1 - x0)) / 2 - s * x0, oy = rect.y + (rect.h - s * (y1 - y0)) / 2 - s * y0;
  return { s, X: x => ox + s * x, Y: y => oy + s * y, inv: (px, py) => [(px - ox) / s, (py - oy) / s], rect };
};
H.lay = (g, f = 0.33) => {
  if (g.W >= 620) { const sw = Math.round(g.W * f); return { m: { x: 0, y: 0, w: g.W - sw, h: g.H }, s: { x: g.W - sw, y: 0, w: sw, h: g.H } }; }
  const sh = Math.round(g.H * 0.36); return { m: { x: 0, y: 0, w: g.W, h: g.H - sh }, s: { x: 0, y: g.H - sh, w: g.W, h: sh } };
};
H.rows = (r, n, gap = 8) => { const o = []; if (r.w > r.h * 1.6 && n > 1) { const w = (r.w - gap * (n - 1)) / n; for (let i = 0; i < n; i++) o.push({ x: r.x + i * (w + gap), y: r.y, w, h: r.h }); } else { const h = (r.h - gap * (n - 1)) / n; for (let i = 0; i < n; i++) o.push({ x: r.x, y: r.y + i * (h + gap), w: r.w, h }); } return o; };
H.inset = (r, p) => ({ x: r.x + p, y: r.y + p, w: r.w - 2 * p, h: r.h - 2 * p });
H.font = (g, sz = 13, w = 500) => { g.ctx.font = `${w} ${sz}px Geist, ui-sans-serif, system-ui, sans-serif`; };
H.text = (g, s, x, y, o = {}) => { const c = g.ctx; H.font(g, o.sz || 13, o.w || 500); c.fillStyle = o.col || g.c.ink; c.textAlign = o.al || 'left'; c.textBaseline = o.bl || 'alphabetic'; c.fillText(s, x, y); };
H.dMaze = (g, v, w, o = {}) => {
  const c = g.ctx; c.save(); c.strokeStyle = o.col || g.c.a('ink', o.a ?? 0.85); c.lineWidth = o.lw || max(1.4, v.s * 0.035); c.lineCap = 'round'; c.beginPath();
  for (const s of w.segs) { c.moveTo(v.X(s.x1), v.Y(s.y1)); c.lineTo(v.X(s.x2), v.Y(s.y2)); } c.stroke(); c.restore();
};
H.dRobot = (g, v, p, col, r = 0.15, o = {}) => {
  const c = g.ctx, X = v.X(p.x), Y = v.Y(p.y), R = max(4, r * v.s); c.save(); c.lineWidth = o.lw || 2; c.strokeStyle = col; c.fillStyle = o.fill || g.c.panel;
  c.beginPath(); c.arc(X, Y, R, 0, TAU); c.fill(); c.stroke(); c.beginPath(); c.moveTo(X, Y); c.lineTo(X + R * 1.5 * cos(p.th), Y + R * 1.5 * sin(p.th)); c.stroke(); c.restore();
};
H.dPath = (g, v, pts, col, lw = 1.5, dash = null, a = 1) => {
  if (!pts || pts.length < 2) return; const c = g.ctx; c.save(); c.globalAlpha = a; c.strokeStyle = col; c.lineWidth = lw; c.lineJoin = 'round'; if (dash) c.setLineDash(dash);
  c.beginPath(); c.moveTo(v.X(pts[0].x), v.Y(pts[0].y)); for (let i = 1; i < pts.length; i++) c.lineTo(v.X(pts[i].x), v.Y(pts[i].y)); c.stroke(); c.restore();
};
H.dEll = (g, v, x, y, a, b, cc, col, k = 2, fill = null, lw = 1.5) => {
  const [s1, s2, an] = H.ell2(a, b, cc); const c = g.ctx; c.save(); c.strokeStyle = col; c.lineWidth = lw; c.beginPath();
  c.ellipse(v.X(x), v.Y(y), max(1, k * s1 * v.s), max(1, k * s2 * v.s), an, 0, TAU); if (fill) { c.fillStyle = fill; c.fill(); } c.stroke(); c.restore();
};
H.dLms = (g, v, lms, col, sz = 5) => { const c = g.ctx; c.save(); c.fillStyle = col; for (const l of lms) c.fillRect(v.X(l.x) - sz / 2, v.Y(l.y) - sz / 2, sz, sz); c.restore(); };
H.dScan = (g, v, p, sc, col, rays = true, a = 0.25, ptR = 1.6) => {
  const c = g.ctx; c.save(); c.strokeStyle = g.c.a('blue', a); c.fillStyle = col; c.lineWidth = 1;
  if (rays) { c.beginPath(); for (let i = 0; i < sc.z.length; i++) { const z = min(sc.z[i], sc.maxR), an = p.th + sc.a[i]; c.moveTo(v.X(p.x), v.Y(p.y)); c.lineTo(v.X(p.x + z * cos(an)), v.Y(p.y + z * sin(an))); } c.stroke(); }
  for (let i = 0; i < sc.z.length; i++) { const z = sc.z[i]; if (!(z < sc.maxR)) continue; const an = p.th + sc.a[i]; c.fillRect(v.X(p.x + z * cos(an)) - ptR, v.Y(p.y + z * sin(an)) - ptR, 2 * ptR, 2 * ptR); }
  c.restore();
};
H.dPts = (g, v, pts, col, r = 1.6) => { const c = g.ctx; c.save(); c.fillStyle = col; for (const p of pts) c.fillRect(v.X(p[0]) - r, v.Y(p[1]) - r, 2 * r, 2 * r); c.restore(); };
// draw a grid of values through an offscreen canvas; fn(value, k) -> [r,g,b,a]
H.dGrid = (g, v, G, fn, a = 1) => {
  if (!G._cv || G._cv.width !== G.nx || G._cv.height !== G.ny) { G._cv = document.createElement('canvas'); G._cv.width = G.nx; G._cv.height = G.ny; G._cvv = -1; }
  if (G._cvv !== G.ver || G._cvt !== g.c.key) {
    const cx = G._cv.getContext('2d'), im = cx.createImageData(G.nx, G.ny), d = im.data;
    for (let k = 0; k < G.d.length; k++) { const q = fn(G.d[k], k); d[4 * k] = q[0]; d[4 * k + 1] = q[1]; d[4 * k + 2] = q[2]; d[4 * k + 3] = q[3]; }
    cx.putImageData(im, 0, 0); G._cvv = G.ver; G._cvt = g.c.key;
  }
  const c = g.ctx; c.save(); c.globalAlpha = a; c.imageSmoothingEnabled = false; c.drawImage(G._cv, v.X(G.x0), v.Y(G.y0), G.nx * G.res * v.s, G.ny * G.res * v.s); c.restore();
};
H.occFn = (g) => { const I = g.c.rgb.ink, P = g.c.rgb.panel, F = g.c.rgb.faint; return (l) => { if (abs(l) < 0.05) return [F[0], F[1], F[2], 255]; const p = 1 / (1 + exp(-l)); return [P[0] + (I[0] - P[0]) * p, P[1] + (I[1] - P[1]) * p, P[2] + (I[2] - P[2]) * p, 255]; }; };
// shorten a panel title with an ellipsis when the panel is too narrow for it (cached per title and width)
const fitCache = new Map();
H.fitText = (g, s, mw, sz = 12.5, w = 600) => {
  const key = s + '|' + (mw | 0) + '|' + sz; let o = fitCache.get(key); if (o !== undefined) return o;
  H.font(g, sz, w); const c = g.ctx; o = s;
  if (c.measureText(s).width > mw) { while (o.length > 1 && c.measureText(o + '…').width > mw) o = o.slice(0, -1); o = o.trimEnd() + '…'; }
  if (fitCache.size > 500) fitCache.clear(); fitCache.set(key, o); return o;
};
H.box = (g, r, title) => {
  const c = g.ctx; c.save(); c.fillStyle = g.c.panel; c.strokeStyle = g.c.line; c.lineWidth = 1; c.fillRect(r.x + 0.5, r.y + 0.5, r.w - 1, r.h - 1); c.strokeRect(r.x + 0.5, r.y + 0.5, r.w - 1, r.h - 1); c.restore();
  if (title) H.text(g, H.fitText(g, title, r.w - 18), r.x + 10, r.y + 18, { sz: 12.5, col: g.c.mut, w: 600 });
  return { x: r.x + 8, y: r.y + (title ? 26 : 8), w: r.w - 16, h: r.h - (title ? 34 : 16) };
};
// line plot. series: [{d:[...], c:'acc', w:2, dash, fill}] ; o: {title, lo, hi, n (window), lab}
H.plot = (g, r, series, o = {}) => {
  const b = H.box(g, r, o.title), c = g.ctx; if (b.w < 20 || b.h < 20) return;
  let lo = o.lo, hi = o.hi; const n = o.n || max(2, ...series.map(s => s.d.length));
  if (lo === undefined || hi === undefined) { let a = Infinity, z = -Infinity; for (const s of series) for (const x of s.d) if (isFinite(x)) { if (x < a) a = x; if (x > z) z = x; } if (lo === undefined) lo = a === Infinity ? 0 : a; if (hi === undefined) hi = z === -Infinity ? 1 : z; }
  if (hi - lo < 1e-9) hi = lo + 1;
  const X = i => b.x + 34 + (b.w - 38) * i / max(1, n - 1), Y = y => b.y + b.h - 4 - (b.h - 10) * (H.clamp(y, lo, hi) - lo) / (hi - lo);
  c.save(); c.strokeStyle = g.c.line; c.lineWidth = 1; c.beginPath(); c.moveTo(b.x + 34, b.y + 2); c.lineTo(b.x + 34, b.y + b.h - 4); c.lineTo(b.x + b.w, b.y + b.h - 4); c.stroke();
  H.text(g, H.fmt(hi), b.x + 30, b.y + 10, { sz: 12, col: g.c.mut, al: 'right' }); H.text(g, H.fmt(lo), b.x + 30, b.y + b.h - 4, { sz: 12, col: g.c.mut, al: 'right' });
  for (const s of series) {
    const d = s.d, off = n - d.length; if (d.length < 2) continue;
    if (s.band) { c.fillStyle = g.c.a(s.c, 0.14); c.beginPath(); for (let i = 0; i < d.length; i++) c.lineTo(X(i + off), Y(s.band[0][i])); for (let i = d.length - 1; i >= 0; i--) c.lineTo(X(i + off), Y(s.band[1][i])); c.fill(); }
    c.strokeStyle = g.c[s.c] || s.c; c.lineWidth = s.w || 1.8; c.setLineDash(s.dash || []); c.beginPath();
    let st = false; for (let i = 0; i < d.length; i++) { if (!isFinite(d[i])) { st = false; continue; } const px = X(i + off), py = Y(d[i]); if (!st) { c.moveTo(px, py); st = true; } else c.lineTo(px, py); } c.stroke();
  }
  c.restore();
  if (o.lab) { let x = b.x + 40; for (const s of series) if (s.l) { c.fillStyle = g.c[s.c] || s.c; c.fillRect(x, b.y + 4, 10, 3); H.text(g, s.l, x + 14, b.y + 10, { sz: 12, col: g.c.mut }); H.font(g, 12); x += 22 + c.measureText(s.l).width; } }
};
// heatmap; get(i,j)-> value 0..1 (or null)
H.heat = (g, r, n, m, get, o = {}) => {
  const b = H.box(g, r, o.title), c = g.ctx, cs = min(b.w / m, b.h / n), ox = b.x + (b.w - cs * m) / 2, oy = b.y + (b.h - cs * n) / 2, A = g.c.rgb[o.col || 'acc'], P = g.c.rgb.panel;
  for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) { const v = get(i, j); if (v === null || v === undefined) continue; const t = H.clamp(v, 0, 1); c.fillStyle = `rgb(${P[0] + (A[0] - P[0]) * t | 0},${P[1] + (A[1] - P[1]) * t | 0},${P[2] + (A[2] - P[2]) * t | 0})`; c.fillRect(ox + j * cs, oy + i * cs, ceil(cs), ceil(cs)); }
  return { ox, oy, cs };
};
H.fmt = x => { if (!isFinite(x)) return '–'; const a = abs(x); if (a >= 1000) return x.toFixed(0); if (a >= 10) return x.toFixed(1); if (a >= 1) return x.toFixed(2); if (a >= 0.01) return x.toFixed(3); if (a === 0) return '0'; return x.toExponential(1); };
H.arrow = (g, x1, y1, x2, y2, col, lw = 1.5, hd = 6) => { const c = g.ctx, a = atan2(y2 - y1, x2 - x1); c.save(); c.strokeStyle = col; c.fillStyle = col; c.lineWidth = lw; c.beginPath(); c.moveTo(x1, y1); c.lineTo(x2, y2); c.stroke(); c.beginPath(); c.moveTo(x2, y2); c.lineTo(x2 - hd * cos(a - 0.45), y2 - hd * sin(a - 0.45)); c.lineTo(x2 - hd * cos(a + 0.45), y2 - hd * sin(a + 0.45)); c.fill(); c.restore(); };
H.series = (n = 400) => { const s = { d: [], push(x) { this.d.push(x); if (this.d.length > n) this.d.shift(); } }; return s; };
// stats helper: rolling error recorder
H.err = (n = 400) => ({ e: H.series(n), th: H.series(n), all: [], push(e, t) { this.e.push(e); if (t !== undefined) this.th.push(t); this.all.push(e * e); if (this.all.length > 2000) this.all.shift(); }, rmse() { return sqrt(H.mean(this.all)); } });

/* ---------- 1D camera rendering (for visual methods) ---------- */
H.cam = (w, p, o = {}) => {
  const n = o.n || 160, fov = o.fov || PI / 2, f = (n / 2) / Math.tan(fov / 2), I = new Float32Array(n), D = new Float32Array(n), maxR = o.maxR || 12, gain = o.gain ?? 1, bias = o.bias ?? 0;
  for (let u = 0; u < n; u++) { const b = atan2(u + 0.5 - n / 2, f), h = w.ray(p.x, p.y, p.th + b, maxR); if (h.d < Infinity) { D[u] = h.d * cos(b); I[u] = H.clamp(gain * w.tex(h.key, h.s) + bias, 0, 1); } else { D[u] = 0; I[u] = 0.92; } }
  return { I, D, n, f, fov };
};
// project world point into a 1D camera: returns pixel u or null
H.proj = (p, x, y, n, f) => { const [cx, cy] = H.itf(p, x, y); if (cx < 0.05) return null; const u = f * cy / cx + n / 2; return u < 0 || u >= n ? null : u; };
H.strip = (g, r, I, o = {}) => { // draw 1D image as a strip
  const c = g.ctx, n = I.length, w = r.w / n; c.save();
  for (let u = 0; u < n; u++) { const v = H.clamp(I[u], 0, 1) * 255 | 0; c.fillStyle = `rgb(${v},${v},${v})`; c.fillRect(r.x + u * w, r.y, ceil(w), r.h); }
  c.strokeStyle = g.c.line; c.strokeRect(r.x + 0.5, r.y + 0.5, r.w - 1, r.h - 1); c.restore();
};
H.fov = (g, v, p, fov, len, col) => { const c = g.ctx; c.save(); c.fillStyle = g.c.a(col, 0.08); c.strokeStyle = g.c.a(col, 0.5); c.lineWidth = 1; c.beginPath(); c.moveTo(v.X(p.x), v.Y(p.y)); c.arc(v.X(p.x), v.Y(p.y), len * v.s, p.th - fov / 2, p.th + fov / 2); c.closePath(); c.fill(); c.stroke(); c.restore(); };

/* ---------- registration ---------- */
H.eng = (name, def) => { H.E[name] = def; };
H.mini = (name, title, cap, draw) => { H.MINI[name] = { title, cap, draw }; };
H.cat = (id, name, blurb) => { H.CAT.push({ id, name, blurb, ms: [] }); };
H.def = (cat, m) => { m.cat = cat; H.M.push(m); const c = H.CAT.find(x => x.id === cat); if (c) c.ms.push(m); };
})();
