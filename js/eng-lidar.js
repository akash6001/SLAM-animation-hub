/* eng-lidar.js: pairwise scan registration (ICP, NDT, CSM, GICP), Hector SLAM, and LiDAR odometry / LIO (FAST-LIO, KISS-ICP, LOAM, scan-to-scan) */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot } = Math;
const L = H.L, D = PI / 180, TAU = H.TAU;

/* ---------- small helpers ---------- */
const sym2 = (a, b, c) => [[a, b], [b, c]];
const inv2 = m => { const d = m[0][0] * m[1][1] - m[0][1] * m[1][0] || 1e-12; return [[m[1][1] / d, -m[0][1] / d], [-m[1][0] / d, m[0][0] / d]]; };
const eig2 = (a, b, c) => { const t = (a + c) / 2, d = sqrt(((a - c) / 2) ** 2 + b * b), l1 = t + d, l2 = t - d, an = 0.5 * atan2(2 * b, a - c); return { l1, l2, an }; }; // l1 >= l2, an = direction of l1
const covOf = pts => { let mx = 0, my = 0; for (const p of pts) { mx += p[0]; my += p[1]; } mx /= pts.length; my /= pts.length; let a = 0, b = 0, c = 0; for (const p of pts) { const dx = p[0] - mx, dy = p[1] - my; a += dx * dx; b += dx * dy; c += dy * dy; } const n = max(1, pts.length - 1); return { m: [mx, my], a: a / n, b: b / n, c: c / n }; };
const tfP = (T, p) => { const c = cos(T.th), s = sin(T.th); return [c * p[0] - s * p[1] + T.x, s * p[0] + c * p[1] + T.y]; };
const comp = (a, b) => H.oplus(a, b);
const solve3 = (A, b) => { const x = L.mv(L.inv(A), b); return x; };
// brute-force nearest neighbour with a coarse bucket grid
class KD {
  constructor(pts, cs = 0.25) { this.p = pts; this.cs = cs; this.m = new Map(); pts.forEach((q, i) => { const k = this.k(floor(q[0] / cs), floor(q[1] / cs)); let a = this.m.get(k); if (!a) this.m.set(k, a = []); a.push(i); }); }
  k(i, j) { return (i + 5000) * 10007 + (j + 5000); }
  nn(x, y, r) { const cs = this.cs, R = ceil(r / cs), ci = floor(x / cs), cj = floor(y / cs); let b = -1, bd = r * r; for (let i = ci - R; i <= ci + R; i++) for (let j = cj - R; j <= cj + R; j++) { const a = this.m.get(this.k(i, j)); if (!a) continue; for (const id of a) { const q = this.p[id], d = (q[0] - x) ** 2 + (q[1] - y) ** 2; if (d < bd) { bd = d; b = id; } } } return b < 0 ? null : { i: b, d: sqrt(bd) }; }
  knn(x, y, k, r) { const cs = this.cs, R = ceil(r / cs), ci = floor(x / cs), cj = floor(y / cs), o = []; for (let i = ci - R; i <= ci + R; i++) for (let j = cj - R; j <= cj + R; j++) { const a = this.m.get(this.k(i, j)); if (!a) continue; for (const id of a) { const q = this.p[id], d = (q[0] - x) ** 2 + (q[1] - y) ** 2; if (d < r * r) o.push([d, id]); } } o.sort((u, v) => u[0] - v[0]); return o.slice(0, k).map(z => z[1]); }
}
H.KD = KD;
// voxel map with a cap on points per voxel (KISS-ICP / FAST-LIO style local map)
class VMap {
  constructor(vs, cap) { this.vs = vs; this.cap = cap; this.m = new Map(); this.n = 0; this.ver = 0; }
  k(i, j) { return (i + 5000) * 10007 + (j + 5000); }
  add(x, y) { const k = this.k(floor(x / this.vs), floor(y / this.vs)); let a = this.m.get(k); if (!a) this.m.set(k, a = []); if (a.length < this.cap) { a.push([x, y]); this.n++; this.ver++; } }
  near(x, y, r, k = 5) { // k nearest within r, ascending: [[d2, point], ...]
    const vs = this.vs, R = ceil(r / vs), ci = floor(x / vs), cj = floor(y / vs), r2 = r * r, b = [];
    for (let i = ci - R; i <= ci + R; i++) for (let j = cj - R; j <= cj + R; j++) { const a = this.m.get(this.k(i, j)); if (!a) continue; for (const q of a) { const d = (q[0] - x) ** 2 + (q[1] - y) ** 2; if (d >= r2 || (b.length === k && d >= b[k - 1][0])) continue; let t = b.length < k ? b.length : k - 1; if (b.length < k) b.push(null); while (t > 0 && b[t - 1][0] > d) { b[t] = b[t - 1]; t--; } b[t] = [d, q]; } }
    return b;
  }
  nn(x, y, r) { const o = this.near(x, y, r, 1); return o.length ? { q: o[0][1], d: sqrt(o[0][0]) } : null; }
  pts() { if (this._v !== this.ver) { this._p = []; for (const a of this.m.values()) for (const q of a) this._p.push(q); this._v = this.ver; } return this._p; }
}
H.VMap = VMap;
const lineFit = nb => { const c = covOf(nb), e = eig2(c.a, c.b, c.c); return { m: c.m, n: [-sin(e.an), cos(e.an)], flat: e.l2 / max(e.l1, 1e-9) }; };
const voxDown = (pts, vs) => { if (!vs) return pts; const m = new Map(); for (const p of pts) { const k = floor(p[0] / vs) * 100003 + floor(p[1] / vs); if (!m.has(k)) m.set(k, p); } return [...m.values()]; };

/* =============== pairwise registration: ICP (point-to-point / point-to-line), NDT, CSM, GICP =============== */
H.eng('scanreg', {
  world: true, P: { cols: 7, rows: 6, braid: 0.45, beams: 180, maxR: 4, sd: 0.01, out: 0, dt: 0.3, dr: 15, dmax: 0.5, metric: 'p2p', cell: 0.5, floor: 0.05, k: 8, eps: 0.05, res: 0.03, win: 0.5, awin: 25, iters: 30, mode: 'icp' },
  scan(e, P) { const p = e.p, o = []; for (let i = 0; i < p.beams; i++) { const a = -PI + i * TAU / p.beams; let d = e.w.rayD(P.x, P.y, P.th + a, p.maxR); if (!(d < p.maxR)) continue; d += e.r.n(p.sd); if (p.out && e.r() < p.out) d *= 0.2 + 0.8 * e.r(); o.push([d * cos(a), d * sin(a)]); } return o; },
  init(e) {
    const p = e.p, w = e.w; let A, B, k = 0;
    do { const c = w.ctr(e.r.int(w.C * w.R)); A = { x: c.x + e.r.u(-0.2, 0.2), y: c.y + e.r.u(-0.2, 0.2), th: e.r.u(-PI, PI) }; const a = e.r.u(0, TAU); B = comp(A, { x: p.dt * cos(a), y: p.dt * sin(a), th: (e.r() < 0.5 ? -1 : 1) * p.dr * D }); k++; } while ((w.dist(B.x, B.y) < 0.15 || w.dist(A.x, A.y) < 0.15 || !w.sees(A.x, A.y, B.x, B.y)) && k < 200);
    e.log = e.log || []; e.A = A; e.B = B; e.truth = H.rel(A, B); e.ref = this.scan(e, A); e.src = this.scan(e, B); e.T = { x: 0, y: 0, th: 0 }; e.it = 0; e.cnt = 0; e.done = false; e.hold = 0; e.hist = [this.err(e)]; e.pairs = []; e.fit = 0; e.ms = 0;
    e.kd = new KD(e.ref, 0.25);
    if (p.mode === 'icp' || p.mode === 'gicp') e.nrm = e.ref.map(q => { const nb = e.kd.knn(q[0], q[1], p.k, 0.5).map(i => e.ref[i]); return nb.length >= 3 ? covOf(nb) : null; });
    if (p.mode === 'gicp') { const kd2 = new KD(e.src, 0.25); e.scov = e.src.map(q => { const nb = kd2.knn(q[0], q[1], p.k, 0.5).map(i => e.src[i]); return nb.length >= 3 ? this.reg(covOf(nb), p.eps) : [[0.01, 0], [0, 0.01]]; }); e.rcov = e.nrm.map(c => c ? this.reg(c, p.eps) : [[0.01, 0], [0, 0.01]]); }
    if (p.mode === 'ndt') this.ndtBuild(e);
    if (p.mode === 'csm') { e.G = H.lookup(e.ref, p.res, 0.8, 1.5); e.resp = null; e.cov = null; }
  },
  reg(c, eps) { const e = eig2(c.a, c.b, c.c), u = [cos(e.an), sin(e.an)], v = [-u[1], u[0]], s = 0.01; return [[s * (u[0] * u[0] + eps * v[0] * v[0]), s * (u[0] * u[1] + eps * v[0] * v[1])], [s * (u[0] * u[1] + eps * v[0] * v[1]), s * (u[1] * u[1] + eps * v[1] * v[1])]]; },
  ndtBuild(e) { // two resolutions: coarse cells first (wide basin), then fine cells (accuracy)
    e.ndt = [e.p.cell, e.p.cell * 2].map(cs => { const m = new Map(), cells = [], cmap = new Map(); for (const q of e.ref) { const k = floor(q[0] / cs) * 1000 + floor(q[1] / cs); let a = m.get(k); if (!a) m.set(k, a = []); a.push(q); }
      for (const [k, a] of m) { if (a.length < 3) continue; const c = covOf(a), ev = eig2(c.a, c.b, c.c), l1 = max(ev.l1, 1e-4), lmin = max(ev.l2, e.p.floor * l1), u = [cos(ev.an), sin(ev.an)], v = [-u[1], u[0]], S = [[l1 * u[0] * u[0] + lmin * v[0] * v[0], l1 * u[0] * u[1] + lmin * v[0] * v[1]], [l1 * u[0] * u[1] + lmin * v[0] * v[1], l1 * u[1] * u[1] + lmin * v[1] * v[1]]]; const cell = { m: c.m, S, Si: inv2(S), n: a.length }; cells.push(cell); cmap.set(k, cell); }
      return { cs, cells, cmap }; });
    e.lvl = 1; e.cells = e.ndt[1].cells; e.cmap = e.ndt[1].cmap;
  },
  err(e) { const d = H.rel(e.T, e.truth); return { t: hypot(d.x, d.y), r: abs(d.th) / D }; },
  iterate(e) {
    const p = e.p, T = e.T, c = cos(T.th), s = sin(T.th), S = e.src.map(q => [c * q[0] - s * q[1] + T.x, s * q[0] + c * q[1] + T.y]); let dT = null; e.pairs = [];
    if (p.mode === 'icp' || p.mode === 'gicp') {
      for (let i = 0; i < S.length; i++) { const nn = e.kd.nn(S[i][0], S[i][1], p.dmax); if (nn) e.pairs.push([i, nn.i, nn.d]); }
      e.fit = e.pairs.length / max(1, S.length); if (e.pairs.length < 3) return null;
      if (p.mode === 'icp' && p.metric === 'p2p') { // closed form (Kabsch / Umeyama in 2D)
        let ms = [0, 0], mr = [0, 0]; for (const [i, j] of e.pairs) { ms[0] += S[i][0]; ms[1] += S[i][1]; mr[0] += e.ref[j][0]; mr[1] += e.ref[j][1]; } const n = e.pairs.length; ms = ms.map(x => x / n); mr = mr.map(x => x / n);
        let sc = 0, ss = 0; for (const [i, j] of e.pairs) { const a = [S[i][0] - ms[0], S[i][1] - ms[1]], b = [e.ref[j][0] - mr[0], e.ref[j][1] - mr[1]]; sc += a[0] * b[0] + a[1] * b[1]; ss += a[0] * b[1] - a[1] * b[0]; }
        const th = atan2(ss, sc), cc = cos(th), sn = sin(th); dT = { x: mr[0] - (cc * ms[0] - sn * ms[1]), y: mr[1] - (sn * ms[0] + cc * ms[1]), th };
      } else {
        const A = L.z(3), b = [0, 0, 0];
        for (const [i, j] of e.pairs) {
          const q = S[i], r = e.ref[j], d = [q[0] - r[0], q[1] - r[1]], Jr = [-q[1], q[0]];
          if (p.mode === 'icp') { const nc = e.nrm[j]; if (!nc) continue; const ev = eig2(nc.a, nc.b, nc.c), n = [-sin(ev.an), cos(ev.an)], res = n[0] * d[0] + n[1] * d[1], J = [n[0], n[1], n[0] * Jr[0] + n[1] * Jr[1]]; for (let u = 0; u < 3; u++) { b[u] += J[u] * res; for (let v = 0; v < 3; v++) A[u][v] += J[u] * J[v]; } }
          else { const Cs = e.scov[i], Rm = [[cos(T.th), -sin(T.th)], [sin(T.th), cos(T.th)]], RC = L.mul(L.mul(Rm, Cs), L.T(Rm)), W = inv2([[e.rcov[j][0][0] + RC[0][0], e.rcov[j][0][1] + RC[0][1]], [e.rcov[j][1][0] + RC[1][0], e.rcov[j][1][1] + RC[1][1]]]), J = [[1, 0, Jr[0]], [0, 1, Jr[1]]];
            for (let u = 0; u < 3; u++) { for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) b[u] += J[k][u] * W[k][l] * d[l]; for (let v = 0; v < 3; v++) for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) A[u][v] += J[k][u] * W[k][l] * J[l][v]; } }
        }
        for (let u = 0; u < 3; u++) A[u][u] += 1e-6; const x = solve3(A, b.map(v => -v)); dT = { x: x[0], y: x[1], th: x[2] };
      }
    } else if (p.mode === 'ndt') {
      const A = L.z(3), b = [0, 0, 0], cs = e.ndt[e.lvl].cs; e.cells = e.ndt[e.lvl].cells; e.cmap = e.ndt[e.lvl].cmap; let score = 0, used = 0;
      for (let i = 0; i < S.length; i++) {
        const q = S[i], ci = floor(q[0] / cs), cj = floor(q[1] / cs), Jr = [-q[1], q[0]];
        for (let di = -1; di <= 1; di++) for (let dj = -1; dj <= 1; dj++) {
          const cell = e.cmap.get((ci + di) * 1000 + cj + dj); if (!cell) continue; const d = [q[0] - cell.m[0], q[1] - cell.m[1]], Si = cell.Si, m2 = d[0] * (Si[0][0] * d[0] + Si[0][1] * d[1]) + d[1] * (Si[1][0] * d[0] + Si[1][1] * d[1]); 
          const wgt = exp(-0.5 * m2); score += wgt; if (wgt < 1e-4) continue; used++; const J = [[1, 0, Jr[0]], [0, 1, Jr[1]]];
          for (let u = 0; u < 3; u++) { for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) b[u] += wgt * J[k][u] * Si[k][l] * d[l]; for (let v = 0; v < 3; v++) for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) A[u][v] += wgt * J[k][u] * Si[k][l] * J[l][v]; }
        }
      }
      e.fit = score / max(1, S.length); if (!used) return null; for (let u = 0; u < 3; u++) A[u][u] += 1e-3; const x = solve3(A, b.map(v => -v)); const sc = min(1, 0.5 / max(1e-9, hypot(x[0], x[1]))); dT = { x: x[0] * sc, y: x[1] * sc, th: H.clamp(x[2], -0.2, 0.2) };
    } else if (p.mode === 'csm') {
      // two passes: coarse exhaustive search, then fine search around the best coarse pose
      const fine = e.it > 0, init = { x: e.T.x, y: e.T.y, th: e.T.th }, st = fine ? p.res : p.res * 4, ast = (fine ? 0.5 : 2) * D, win = fine ? p.res * 4 : p.win, aw = fine ? 2 * D : p.awin * D;
      const r = H.csm(e.G, e.src, init, win, aw, st, ast); if (!fine) { e.resp = r; e.cov = H.csmCov(r); } e.fit = r.s; e.T = { x: r.x, y: r.y, th: r.th }; if (fine) e.done = true; return { x: 0, y: 0, th: 0, csm: true };
    }
    if (!dT) return null; e.T = comp(dT, e.T);
    return dT;
  },
  step(e) {
    const p = e.p; e.cnt++;
    if (e.done) { if (++e.hold > 110) { e.r = H.rng(e.seed * 13 + e.t); this.init(e); } return; }
    if (e.cnt < 30 || e.cnt % 9) return;
    const t0 = performance.now(), d = this.iterate(e); e.ms = performance.now() - t0; e.it++; e.hist.push(this.err(e));
    const conv = d && !d.csm && hypot(d.x, d.y) < 1e-4 && abs(d.th) < 1e-4;
    if (p.mode === 'ndt' && e.lvl === 1 && (conv || !d || e.it >= p.iters / 2)) { e.lvl = 0; return; }
    if (!d || conv || e.it >= p.iters) e.done = true;
    if (e.done) { const er = this.err(e); e.log.push([er.t, er.r, e.it]); }
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), A = e.A, c = g.ctx, p = e.p, R = p.maxR, v = H.view(m, -R, -R, R, R), T = e.T;
    // reference frame drawn with A at the origin
    c.save(); H.text(g, e.done ? 'Converged; next pair soon' : e.it ? `Iteration ${e.it}` : 'Initial guess: identity', m.x + 12, m.y + 22, { col: g.c.mut });
    if (p.mode === 'ndt' && e.cells) for (const cell of e.cells) H.dEll(g, v, cell.m[0], cell.m[1], cell.S[0][0], cell.S[0][1], cell.S[1][1], g.c.a('blue', 0.8), 2, g.c.a('blue', 0.06), 1.1);
    if (p.mode === 'csm' && e.G) H.dGrid(g, v, e.G, (val) => { const a = H.clamp(val, 0, 1); const P = g.c.rgb.panel, Q = g.c.rgb.blue; return [P[0] + (Q[0] - P[0]) * a * 0.5, P[1] + (Q[1] - P[1]) * a * 0.5, P[2] + (Q[2] - P[2]) * a * 0.5, 255]; });
    H.dPts(g, v, e.ref, g.c.ink, 1.7);
    const S = e.src.map(q => tfP(T, q)); c.strokeStyle = g.c.a('blue', 0.45); c.lineWidth = 1; c.beginPath(); for (const [i, j] of e.pairs) { c.moveTo(v.X(S[i][0]), v.Y(S[i][1])); c.lineTo(v.X(e.ref[j][0]), v.Y(e.ref[j][1])); } c.stroke();
    H.dPts(g, v, S, g.c.acc, 1.8);
    const tb = e.truth; H.dRobot(g, v, { x: 0, y: 0, th: 0 }, g.c.ink, 0.12); H.dRobot(g, v, tb, g.c.a('ink', 0.5), 0.12, { fill: 'transparent' }); if (p.mode === 'csm' && e.cov) H.dEll(g, v, T.x, T.y, e.cov[0], e.cov[1], e.cov[2], g.c.plum, 2, g.c.a('plum', 0.12), 1.8); H.dRobot(g, v, T, g.c.acc, 0.1, { fill: 'transparent' });
    c.restore();
    const rr = H.rows(s, 2);
    if (p.mode === 'csm' && e.resp && e.resp.resp) { const nt = e.resp.nt * 2 + 1, Rp = e.resp.resp; let mx = 0; for (const x of Rp) mx = max(mx, x); H.heat(g, rr[0], nt, nt, (i, j) => (Rp[(nt - 1 - i) * nt + j] || 0) / (mx || 1), { title: 'Score over (x, y) at best angle' }); }
    else H.plot(g, rr[0], [{ d: e.hist.map(h => h.r), c: 'blue' }], { title: 'Rotation error (°) per iteration', lo: 0, n: max(8, e.hist.length) });
    H.plot(g, rr[1], [{ d: e.hist.map(h => h.t * 100), c: 'acc' }], { title: 'Translation error (cm) per iteration', lo: 0, n: max(8, e.hist.length) });
  },
  stats(e) { const er = this.err(e); return [['Iteration', e.it], ['Translation error', (er.t * 100).toFixed(1) + ' cm'], ['Rotation error', er.r.toFixed(2) + '°'], [e.p.mode === 'ndt' ? 'Mean NDT score' : e.p.mode === 'csm' ? 'Match score' : 'Points matched', e.p.mode === 'ndt' || e.p.mode === 'csm' ? e.fit.toFixed(2) : (e.fit * 100).toFixed(0) + '%'], ['Time per iteration', e.ms.toFixed(1) + ' ms']]; },
  leg: e => { const m = e && e.p.mode; const o = [['ink', 'Reference scan (fixed)', 's'], ['acc', 'Source scan at the current estimate', 's']]; if (m === 'ndt') o.push(['blue', 'NDT cells: mean and covariance', 'o']); else if (m === 'csm') o.push(['blue', 'Blurred lookup table', 's'], ['plum', '2σ covariance from the coarse scores', 'o']); else o.push(['blue', 'Correspondences']); return o; },
});

/* =============== Hector SLAM: scan-to-map Gauss–Newton on bilinear-interpolated multi-resolution grids =============== */
H.eng('hector', {
  sim: true, P: { cols: 7, rows: 6, braid: 0.4, beams: 180, maxR: 4, sd: 0.01, res: 0.05, levels: 3, iters: 4, upd: 0.2, speed: 0.6, every: 1 },
  init(e) {
    const p = e.p, w = e.w; e.G = []; for (let l = 0; l < p.levels; l++) e.G.push(new H.Grid(w.w + 2, w.h + 2, p.res * 2 ** l, -1, -1));
    e.est = { ...e.sim.p }; e.lastUpd = null; e.path = []; e.err = H.err(); e.ms = 0; e.scan = null; e.upd = 0;
    this.insert(e, e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, p.sd), e.est);
  },
  insert(e, sc, pose) { for (const G of e.G) G.insert(pose, sc, -0.4, 0.9, -5, 5); e.lastUpd = { ...pose }; e.upd++; },
  // bilinear map value and gradient (probability of occupancy)
  mg(G, x, y) {
    const fx = (x - G.x0) / G.res - 0.5, fy = (y - G.y0) / G.res - 0.5, i = floor(fx), j = floor(fy), u = fx - i, v = fy - j;
    if (i < 0 || j < 0 || i + 1 >= G.nx || j + 1 >= G.ny) return [0, 0, 0];
    const P = k => 1 / (1 + exp(-G.d[k])), k00 = j * G.nx + i, m00 = P(k00), m10 = P(k00 + 1), m01 = P(k00 + G.nx), m11 = P(k00 + G.nx + 1);
    const M = v * (u * m11 + (1 - u) * m01) + (1 - v) * (u * m10 + (1 - u) * m00), dx = (v * (m11 - m01) + (1 - v) * (m10 - m00)) / G.res, dy = (u * (m11 - m10) + (1 - u) * (m01 - m00)) / G.res;
    return [M, dx, dy];
  },
  match(e, pts, init) {
    let x = { ...init }; e.res = [];
    for (let l = e.G.length - 1; l >= 0; l--) {
      const G = e.G[l];
      for (let it = 0; it < e.p.iters; it++) {
        const A = L.z(3), b = [0, 0, 0], c = cos(x.th), s = sin(x.th); let r2 = 0;
        for (const q of pts) { const wx = c * q[0] - s * q[1] + x.x, wy = s * q[0] + c * q[1] + x.y, [M, gx, gy] = this.mg(G, wx, wy), r = 1 - M, J = [gx, gy, gx * (-s * q[0] - c * q[1]) + gy * (c * q[0] - s * q[1])]; r2 += r * r; for (let u = 0; u < 3; u++) { b[u] += J[u] * r; for (let v = 0; v < 3; v++) A[u][v] += J[u] * J[v]; } }
        for (let u = 0; u < 3; u++) A[u][u] += 1e-3 + 0.02 * A[u][u]; const d = solve3(A, b);
        x = { x: x.x + H.clamp(d[0], -0.3, 0.3), y: x.y + H.clamp(d[1], -0.3, 0.3), th: H.wrap(x.th + H.clamp(d[2], -0.3, 0.3)) }; e.res.push(sqrt(r2 / pts.length));
      }
    }
    return x;
  },
  step(e) {
    const p = e.p; e.sim.step(); if (e.t % p.every) return;
    const t0 = performance.now(), sc = e.scan = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, p.sd), pts = H.scanPts(sc, 1);
    e.est = this.match(e, pts, e.est); // no odometry: the previous pose is the initial guess
    const lu = e.lastUpd; if (hypot(e.est.x - lu.x, e.est.y - lu.y) > p.upd || abs(H.wrap(e.est.th - lu.th)) > 0.3) this.insert(e, sc, e.est);
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
    if (e.t % 3 === 0) { e.path.push({ x: e.est.x, y: e.est.y }); if (e.path.length > 1500) e.path.shift(); }
    e.err.push(hypot(e.est.x - e.sim.p.x, e.est.y - e.sim.p.y), abs(H.wrap(e.est.th - e.sim.p.th)) / D);
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, -0.3, -0.3, w.w + 0.3, w.h + 0.3);
    H.dGrid(g, v, e.G[0], H.occFn(g)); H.dPath(g, v, e.sim.traj.slice(-600), g.c.a('ink', 0.35), 1.2); H.dPath(g, v, e.path, g.c.acc, 1.8);
    if (e.scan) H.dScan(g, v, e.est, e.scan, g.c.blue, false, 0.2, 1.5); H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); H.dRobot(g, v, e.est, g.c.acc, 0.11, { fill: 'transparent' });
    const rr = H.rows(s, 2), Gc = e.G[e.G.length - 1], bx = H.box(g, rr[0], `Coarsest level (${(Gc.res * 100).toFixed(0)} cm cells)`), vv = H.view(bx, -0.3, -0.3, w.w + 0.3, w.h + 0.3, 2); H.dGrid(g, vv, Gc, H.occFn(g));
    H.plot(g, rr[1], [{ d: e.err.e.d.map(x => x * 100), c: 'acc', l: 'position (cm)' }, { d: e.err.th.d, c: 'blue', l: 'heading (°)' }], { title: 'Error', lo: 0, lab: true });
  },
  stats(e) { return [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Heading error', (e.err.th.d.at(-1) || 0).toFixed(2) + '°'], ['Map levels', e.G.length], ['Map updates', e.upd], ['Match time', e.ms.toFixed(1) + ' ms']]; },
  leg: [['ink', 'Map (finest level) and true robot'], ['acc', 'Hector estimate (no odometry used)'], ['blue', 'Current scan']],
});

/* =============== LiDAR odometry and LiDAR–inertial odometry =============== */
// sweep with motion distortion: point i is captured at time tau_i in (0, dt]; returns points in the sensor frame at capture time and their times
const sweep = (e, p0, u, n, maxR, sd) => {
  const pts = [], ts = [], an = [];
  for (let i = 0; i < n; i++) { const tau = (i + 1) / n * u.dt, P = H.motion(p0, u.v, u.w, tau), a = -PI + i * TAU / n; let d = e.w.rayD(P.x, P.y, P.th + a, maxR); if (!(d < maxR)) continue; d += e.r.n(sd); pts.push([d * cos(a), d * sin(a)]); ts.push(tau / u.dt); an.push(a); }
  return { pts, ts, an };
};
// express each point in the end-of-sweep frame using an estimated sweep motion dm (pose change over the sweep)
const deskew = (sw, dm) => sw.pts.map((q, i) => { const s = sw.ts[i], Pi = { x: dm.x * s, y: dm.y * s, th: dm.th * s }, rel = H.rel(dm, Pi); return tfP(rel, q); });
H.eng('lio', {
  sim: true, P: { cols: 7, rows: 6, braid: 0.4, beams: 120, maxR: 4, sd: 0.015, speed: 0.6, deskew: true, wmax: 1.2, vs: 0.1, cap: 6, its: 4, bg: 2, an: 1, thr0: 0.5, tmin: 0.25, adapt: true, ce: 0.04, ew: 1, s2m: true, mode: 'fastlio' },
  init(e) {
    const p = e.p, s = e.sim.p; e.sim.wmax = p.wmax; e.est = { ...s }; e.vel = [0, 0]; e.bg = 0; e.P = L.eye(6, 1e-6); e.P[5][5] = (3 * D) ** 2; e.map = new VMap(p.vs, p.cap); e.path = []; e.err = H.err(); e.ms = 0; e.bgS = H.series(); e.thrS = H.series(); e.feat = null;
    e.prevU = { v: 0, w: 0, dt: 0.1 }; e.trueBg = p.bg * D * (e.r() < 0.5 ? -1 : 1); e.dlast = { x: 0, y: 0, th: 0 }; e.sig = []; e.prevScan = null; e.lastV = 0; e.prevV = [0, 0];
    const sw = sweep(e, s, { v: 0, w: 0, dt: 0.1 }, p.beams, p.maxR, p.sd); for (const q of sw.pts) { const w = tfP(e.est, q); e.map.add(w[0], w[1]); } e.prevScan = sw.pts; e.raw = null; e.cur = null; e.prevF = null; e.emap = null;
  },
  imu(e, u) { // gyro with bias and noise; accelerometer = the world acceleration that turns last step's velocity into this one, in the body frame at the start of the step
    const p = e.p, r = e.r, ng = 0.4 * D * p.an, na = 0.05 * p.an, s0 = e.s0, s1 = e.sim.p, ax = ((s1.x - s0.x) / u.dt - e.prevV[0]) / u.dt, ay = ((s1.y - s0.y) / u.dt - e.prevV[1]) / u.dt, c = cos(s0.th), sn = sin(s0.th);
    return { w: u.w + e.trueBg + r.n(ng), a: [c * ax + sn * ay + r.n(na), -sn * ax + c * ay + r.n(na)] };
  },
  // nearest-neighbour residuals against the local map: point-to-line (n.q) or point-to-point
  corr(e, pts, T, kind, dmax) {
    const c = cos(T.th), s = sin(T.th), out = [];
    for (const q of pts) { const wx = c * q[0] - s * q[1] + T.x, wy = s * q[0] + c * q[1] + T.y, nb = e.map.near(wx, wy, dmax, kind === 'p2l' ? 5 : 1); if (!nb.length) continue;
      if (kind === 'p2l') { if (nb.length < 3) continue; const lf = lineFit(nb.map(z => z[1])); if (lf.flat > 0.1) continue; const r = lf.n[0] * (wx - lf.m[0]) + lf.n[1] * (wy - lf.m[1]); out.push({ q, n: lf.n, r, w: [wx, wy] }); }
      else { const t = nb[0][1]; out.push({ q, t, w: [wx, wy], r: sqrt(nb[0][0]) }); } }
    return out;
  },
  gn(e, pts, T0, kind, dmax, its, kap) { // Gauss–Newton registration to the map (point-to-line or point-to-point with Geman–McClure weights)
    let T = { ...T0 }; let cs = [];
    for (let k = 0; k < its; k++) {
      cs = this.corr(e, pts, T, kind, dmax); if (cs.length < 5) break; const A = L.z(3), b = [0, 0, 0], c = cos(T.th), s = sin(T.th);
      for (const z of cs) { const Jr = [-s * z.q[0] - c * z.q[1], c * z.q[0] - s * z.q[1]];
        if (kind === 'p2l') { const J = [z.n[0], z.n[1], z.n[0] * Jr[0] + z.n[1] * Jr[1]]; for (let u = 0; u < 3; u++) { b[u] += J[u] * z.r; for (let v = 0; v < 3; v++) A[u][v] += J[u] * J[v]; } }
        else { const d = [z.w[0] - z.t[0], z.w[1] - z.t[1]], e2 = d[0] * d[0] + d[1] * d[1], wgt = kap ? kap * kap / (kap + e2) ** 2 : 1, J = [[1, 0, Jr[0]], [0, 1, Jr[1]]]; for (let u = 0; u < 3; u++) { for (let l = 0; l < 2; l++) b[u] += wgt * J[l][u] * d[l]; for (let v = 0; v < 3; v++) for (let l = 0; l < 2; l++) A[u][v] += wgt * J[l][u] * J[l][v]; } } }
      for (let u = 0; u < 3; u++) A[u][u] += 1e-6; const x = solve3(A, b.map(v => -v)); T = { x: T.x + x[0], y: T.y + x[1], th: T.th + x[2] }; if (hypot(x[0], x[1]) < 1e-4 && abs(x[2]) < 1e-4) break;
    }
    e.nc = cs.length; return T;
  },
  step(e) {
    const p = e.p, s0 = { ...e.sim.p }, u = e.sim.step(), t0 = performance.now();
    const sw = sweep(e, s0, u, p.beams, p.maxR, p.sd); e.raw = sw.pts;
    e.s0 = s0;
    if (p.mode === 'fastlio') this.fastlio(e, sw, u); else if (p.mode === 'kiss') this.kiss(e, sw); else if (p.mode === 'loam') this.loam(e, sw); else this.lo(e, sw);
    e.lastV = u.v; e.prevV = [(e.sim.p.x - s0.x) / u.dt, (e.sim.p.y - s0.y) / u.dt]; e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
    if (e.t % 3 === 0) { e.path.push({ x: e.est.x, y: e.est.y }); if (e.path.length > 1500) e.path.shift(); }
    e.err.push(hypot(e.est.x - e.sim.p.x, e.est.y - e.sim.p.y), abs(H.wrap(e.est.th - e.sim.p.th)) / D);
  },
  addMap(e, pts, T) { const c = cos(T.th), s = sin(T.th); for (const q of voxDown(pts, e.p.vs)) e.map.add(c * q[0] - s * q[1] + T.x, s * q[0] + c * q[1] + T.y); },
  fastlio(e, sw, u) {
    const p = e.p, im = this.imu(e, u), dt = u.dt, X = e.est, th = X.th, wc = im.w - e.bg, R = [[cos(th), -sin(th)], [sin(th), cos(th)]], aw = L.mv(R, im.a), dR = [[-sin(th), -cos(th)], [cos(th), -sin(th)]], daw = L.mv(dR, im.a);
    // propagate the state [x y th vx vy bg] and its covariance
    const vp = [e.vel[0] + aw[0] * dt, e.vel[1] + aw[1] * dt], xp = { x: X.x + vp[0] * dt, y: X.y + vp[1] * dt, th: X.th + wc * dt }; // semi-implicit Euler
    const F = L.eye(6); F[0][3] = dt; F[1][4] = dt; F[0][2] = daw[0] * dt * dt; F[1][2] = daw[1] * dt * dt; F[3][2] = daw[0] * dt; F[4][2] = daw[1] * dt; F[2][5] = -dt;
    const ng = 0.4 * D * p.an, na = 0.05 * p.an, Q = L.z(6); Q[2][2] = (ng * dt) ** 2 + 1e-8; Q[3][3] = Q[4][4] = (na * dt) ** 2 + 1e-6; Q[0][0] = Q[1][1] = 1e-6; Q[5][5] = (0.02 * D) ** 2 * dt;
    const Pp = L.add(L.mul(L.mul(F, e.P), L.T(F)), Q);
    // de-skew with the IMU-propagated sweep motion
    const dm = H.rel(X, xp), pts = voxDown(p.deskew ? deskew(sw, dm) : sw.pts, p.vs); e.cur = pts;
    // iterated EKF update with point-to-line residuals, gain computed in state dimension
    const xh = [xp.x, xp.y, xp.th, vp[0], vp[1], e.bg]; let xj = xh.slice(), K = null, Hm = null; const Ri = 1 / (0.03 ** 2), Pi = L.inv(Pp);
    for (let it = 0; it < p.its; it++) {
      const T = { x: xj[0], y: xj[1], th: xj[2] }, cs = this.corr(e, pts, T, 'p2l', 0.35); if (cs.length < 6) break; e.nc = cs.length;
      const HtH = L.z(6), Htr = new Float64Array(6), c = cos(T.th), s = sin(T.th), rows = [];
      for (const z of cs) { const Jr = [-s * z.q[0] - c * z.q[1], c * z.q[0] - s * z.q[1]], h = [z.n[0], z.n[1], z.n[0] * Jr[0] + z.n[1] * Jr[1], 0, 0, 0]; rows.push([h, z.r]); for (let a = 0; a < 3; a++) { Htr[a] += h[a] * z.r * Ri; for (let b = 0; b < 3; b++) HtH[a][b] += h[a] * h[b] * Ri; } }
      const Sinv = L.inv(L.add(HtH, Pi)), dx = xh.map((v, i) => v - xj[i]), Hdx = rows.map(([h]) => h[0] * dx[0] + h[1] * dx[1] + h[2] * dx[2]);
      const g = new Float64Array(6); rows.forEach(([h, r], k) => { for (let a = 0; a < 3; a++) g[a] += h[a] * Ri * (-r - Hdx[k]); });
      const corr = L.mv(Sinv, Array.from(g)); xj = xh.map((v, i) => v + corr[i]); K = Sinv; Hm = HtH;
    }
    e.P = K ? L.sym(L.sub(Pp, L.mul(L.mul(K, Hm), Pp))) : Pp; e.est = { x: xj[0], y: xj[1], th: xj[2] }; e.vel = [xj[3], xj[4]]; e.bg = xj[5];
    this.addMap(e, pts, e.est); e.bgS.push(e.bg / D);
  },
  kiss(e, sw) {
    const p = e.p, pred = comp(e.est, e.dlast), pts = voxDown(p.deskew ? deskew(sw, e.dlast) : sw.pts, p.vs * 0.5); e.cur = pts;
    const sig = e.sig.length ? sqrt(H.mean(e.sig)) : p.thr0 / 3, tau = p.adapt ? max(p.tmin || 0.1, 3 * sig) : p.thr0; e.thrS.push(tau);
    const T = this.gn(e, pts, pred, 'p2p', min(tau, 0.35), 30, tau / 3), dev = H.rel(pred, T), mdev = hypot(dev.x, dev.y) + 2 * p.maxR * abs(sin(dev.th / 2)); if (mdev > 0.01) { e.sig.push(mdev * mdev); if (e.sig.length > 50) e.sig.shift(); }
    e.dlast = H.rel(e.est, T); e.est = T; this.addMap(e, pts, T);
  },
  loamFeat(e, pts0) { // curvature features (indices). Edges: sharpest corners and occluding wall ends, spread out; planar: every other point
    const p = e.p, n = pts0.length, edges = [], planes = [], R = pts0.map(q => hypot(q[0], q[1])), seg = new Int32Array(n);
    for (let i = 1; i < n; i++) seg[i] = seg[i - 1] + (hypot(pts0[i][0] - pts0[i - 1][0], pts0[i][1] - pts0[i - 1][1]) > 0.25 ? 1 : 0);
    const cv = new Float64Array(n).fill(NaN), noEdge = new Uint8Array(n);
    for (let i = 0; i < n; i++) {
      if (i >= 3 && i < n - 3 && seg[i - 3] === seg[i] && seg[i + 3] === seg[i]) { let sx = 0, sy = 0; for (let j = -3; j <= 3; j++) { sx += pts0[i + j][0] - pts0[i][0]; sy += pts0[i + j][1] - pts0[i][1]; } cv[i] = hypot(sx, sy) / (6 * R[i]); }
      const a = pts0[max(0, i - 1)], c = pts0[min(n - 1, i + 1)], dx = c[0] - a[0], dy = c[1] - a[1]; if (abs(dx * pts0[i][0] + dy * pts0[i][1]) / (R[i] * hypot(dx, dy) + 1e-9) > 0.94) noEdge[i] = 1; // surface nearly parallel to the beam
    }
    for (let i = 0; i + 1 < n; i++) if (seg[i + 1] !== seg[i]) { // a depth jump: the nearer end is a real wall end, the farther side is occluded background
      if (R[i] < R[i + 1]) { cv[i] = 1e3; for (let j = i + 1; j <= min(n - 1, i + 3); j++) noEdge[j] = 1; } else { cv[i + 1] = 1e3; for (let j = max(0, i - 2); j <= i; j++) noEdge[j] = 1; } }
    const cand = []; for (let i = 0; i < n; i++) if (cv[i] > p.ce && !noEdge[i]) cand.push(i); cand.sort((u, v) => cv[v] - cv[u]);
    const taken = new Uint8Array(n), isE = new Uint8Array(n); for (const i of cand) { if (edges.length >= 24) break; if (taken[i]) continue; edges.push(i); isE[i] = 1; for (let j = -3; j <= 3; j++) if (i + j >= 0 && i + j < n) taken[i + j] = 1; }
    const seen = new Set(); for (let i = 0; i < n; i++) if (!isE[i]) { const k = floor(pts0[i][0] / p.vs) * 100003 + floor(pts0[i][1] / p.vs); if (!seen.has(k)) { seen.add(k); planes.push(i); } } // voxel down-sampled planar points
    return { edges, planes };
  },
  gnFeat(e, pl, ed, T0, PM, EM, gp, ge, its, sw, sk) { // Gauss–Newton on planar points (to lines) and edge points (to edge points); with a sweep, point i sits at (s_i·T) ⊕ q_i (LOAM's in-sweep motion model)
    const p = e.p; let T = { ...T0 }; e.nc = 0;
    for (let it = 0; it < its; it++) {
      const A = L.z(3), b = [0, 0, 0]; let m = 0;
      const add = (J, r, w) => { for (let u = 0; u < 3; u++) { b[u] += w * J[u] * r; for (let v = 0; v < 3; v++) A[u][v] += w * J[u] * J[v]; } };
      const at = (k, q) => { const s = sw && sk ? sw.ts[k] : 1, th = sw ? T.th * s : T.th, c = cos(th), sn = sin(th), x = sw ? T.x * s : T.x, y = sw ? T.y * s : T.y; return { s: sw ? s : 1, wx: c * q[0] - sn * q[1] + x, wy: sn * q[0] + c * q[1] + y, jr: [-sn * q[0] - c * q[1], c * q[0] - sn * q[1]] }; };
      for (let k = 0; k < pl.length; k++) { const q = sw ? sw.pts[pl[k]] : pl[k], z = at(sw ? pl[k] : k, q), nb = PM.near(z.wx, z.wy, gp, 5); if (nb.length < 3) continue; const lf = lineFit(nb.map(u => u[1])); if (lf.flat > 0.1) continue; m++;
        add([z.s * lf.n[0], z.s * lf.n[1], z.s * (lf.n[0] * z.jr[0] + lf.n[1] * z.jr[1])], lf.n[0] * (z.wx - lf.m[0]) + lf.n[1] * (z.wy - lf.m[1]), 1); }
      for (let k = 0; k < ed.length; k++) { const q = sw ? sw.pts[ed[k]] : ed[k], z = at(sw ? ed[k] : k, q), nn = EM.nn(z.wx, z.wy, ge); if (!nn) continue; m++;
        add([z.s, 0, z.s * z.jr[0]], z.wx - nn.q[0], p.ew); add([0, z.s, z.s * z.jr[1]], z.wy - nn.q[1], p.ew); }
      e.nc = m; if (m < 5) break; for (let u = 0; u < 3; u++) A[u][u] += 1e-6; const x = solve3(A, b.map(v => -v)); T = { x: T.x + x[0], y: T.y + x[1], th: T.th + x[2] }; if (hypot(x[0], x[1]) < 1e-4 && abs(x[2]) < 1e-4) break;
    }
    return T;
  },
  loam(e, sw) { // constant-velocity prediction and de-skew, curvature features, then edges and planes registered to their maps
    const p = e.p, und = p.deskew ? deskew(sw, e.dlast) : sw.pts, F = this.loamFeat(e, und), em = e.emap || (e.emap = new VMap(0.1, 4));
    const pl = F.planes.map(i => und[i]), ed = F.edges.map(i => und[i]), T = this.gnFeat(e, pl, ed, comp(e.est, e.dlast), e.map, em, 0.5, 0.15, 8);
    e.feat = { edges: ed, planes: pl }; e.dlast = H.rel(e.est, T); e.est = T; e.cur = und;
    this.addMap(e, pl, T); const c = cos(T.th), s = sin(T.th); for (const q of ed) em.add(c * q[0] - s * q[1] + T.x, s * q[0] + c * q[1] + T.y);
  },
  lo(e, sw) { // scan-to-scan odometry (optionally scan-to-map)
    const p = e.p, pts = voxDown(p.deskew ? deskew(sw, e.dlast) : sw.pts, p.vs); e.cur = pts; const pred = comp(e.est, e.dlast); let T;
    if (p.s2m) T = this.gn(e, pts, pred, 'p2l', 0.4, 6);
    else { const prev = e.prevMap; e.map = new VMap(p.vs, 8); this.addMap(e, e.prevScan, e.est); T = this.gn(e, pts, pred, 'p2l', 0.4, 6); }
    e.dlast = H.rel(e.est, T); e.est = T; if (p.s2m) this.addMap(e, pts, T); e.prevScan = pts; e.prevMap = null;
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, -0.3, -0.3, w.w + 0.3, w.h + 0.3), p = e.p, c = g.ctx;
    H.dMaze(g, v, w, { a: 0.12 }); H.dPts(g, v, e.map.pts(), g.c.a('ink', 0.75), 1.1); if (e.emap) H.dPts(g, v, e.emap.pts(), g.c.a('plum', 0.55), 1.4);
    H.dPath(g, v, e.sim.traj.slice(-600), g.c.a('ink', 0.35), 1.2); H.dPath(g, v, e.path, g.c.acc, 1.8);
    if (e.raw && !p.deskew) H.dPts(g, v, e.raw.map(q => tfP(e.est, q)), g.c.a('red', 0.7), 1.5);
    if (e.cur) { if (p.mode === 'loam' && e.feat) { H.dPts(g, v, e.feat.planes.map(q => tfP(e.est, q)), g.c.blue, 1.6); H.dPts(g, v, e.feat.edges.map(q => tfP(e.est, q)), g.c.plum, 2.6); } else H.dPts(g, v, e.cur.map(q => tfP(e.est, q)), g.c.blue, 1.6); }
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); H.dRobot(g, v, e.est, g.c.acc, 0.11, { fill: 'transparent' });
    const rr = H.rows(s, 2);
    if (p.mode === 'fastlio') H.plot(g, rr[0], [{ d: e.bgS.d, c: 'acc', l: 'estimate' }, { d: e.bgS.d.map(() => e.trueBg / D), c: 'mut', l: 'true', dash: [4, 3] }], { title: 'Gyro bias (°/s)', lab: true });
    else if (p.mode === 'kiss') H.plot(g, rr[0], [{ d: e.thrS.d.map(x => x * 100), c: 'blue' }], { title: 'Adaptive threshold τ (cm)', lo: 0 });
    else H.plot(g, rr[0], [{ d: e.err.th.d, c: 'blue' }], { title: 'Heading error (°)', lo: 0 });
    H.plot(g, rr[1], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Position error (cm)', lo: 0 });
  },
  stats(e) { const p = e.p, o = [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Heading error', (e.err.th.d.at(-1) || 0).toFixed(2) + '°'], ['Map points', e.map.n], ['Time per scan', e.ms.toFixed(1) + ' ms']]; if (p.mode === 'loam' && e.feat) o.splice(2, 0, ['Edge / planar features', `${e.feat.edges.length} / ${e.feat.planes.length}`]); if (p.mode === 'fastlio') o.splice(2, 0, ['Gyro bias est. / true', `${(e.bg / D).toFixed(2)} / ${(e.trueBg / D).toFixed(2)} °/s`]); return o; },
  leg: e => { const p = e && e.p; const o = [['ink', 'Map points and true path'], ['acc', 'Estimated trajectory'], ['blue', p && p.mode === 'loam' ? 'Planar features' : 'Current scan (de-skewed)', 's']]; if (p && p.mode === 'loam') o.push(['plum', 'Edge features', 's']); if (p && !p.deskew) o.push(['red', 'Raw distorted scan', 's']); return o; },
});
})();
