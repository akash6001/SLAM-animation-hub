/* eng-explore.js: autonomous exploration. One simulation shared by frontier-based exploration, next-best-view planning, active SLAM and multi-robot frontier allocation. H.Explorer also drives the sandbox's frontier mode. */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, exp, PI, hypot, SQRT2 } = Math, TAU = 2 * PI;
const COLS = ['acc', 'blue', 'teal', 'plum', 'gold'];
const NB = [[1, 0, 1], [-1, 0, 1], [0, 1, 1], [0, -1, 1], [1, 1, SQRT2], [1, -1, SQRT2], [-1, 1, SQRT2], [-1, -1, SQRT2]];
const ANG = {};

class Explorer {
  constructor(w, o = {}) {
    const res = 0.1; this.w = w; this.res = res; this.G = new H.Grid(w.w + res, w.h + res, res, -res / 2, -res / 2);
    this.N = this.G.nx * this.G.ny; this.thr = 0.3; this.minN = o.minN ?? 5; this.clr0 = 0.3; this.cver = -1; this.clr = null;
    this.stamp = new Int32Array(this.N); this.sn = 0; this.black = []; this.fr = []; this.finished = false; this.goal = null; this.P0 = {}; this.wait = 0; this.prog = null;
  }
  cx(k) { return this.G.x0 + (k % this.G.nx + 0.5) * this.res; }
  cy(k) { return this.G.y0 + (((k / this.G.nx) | 0) + 0.5) * this.res; }
  static scan(w, p, n, range, r = null, sd = 0.01) {
    const a = ANG[n] || (ANG[n] = Float64Array.from({ length: n }, (_, i) => -PI + i * TAU / n)), z = new Float64Array(n);
    for (let i = 0; i < n; i++) { let d = w.rayD(p.x, p.y, p.th + a[i], range); if (d < range && r) d = max(0.02, d + r.n(sd)); z[i] = d < range ? d : Infinity; }
    return { z, a, maxR: range };
  }
  sense(p, sc) {
    const G = this.G, d = G.d, mr = sc.maxR, fr = k => { const v = d[k] - 0.45; d[k] = v < -3 ? -3 : v; };
    for (let i = 0; i < sc.z.length; i++) {
      const z = sc.z[i], hit = z < mr, a = p.th + sc.a[i], c = cos(a), s = sin(a), rf = hit ? max(0, z - 0.08) : mr;
      G.trace(p.x, p.y, p.x + rf * c, p.y + rf * s, fr);
      if (hit) { const k = G.idx(p.x + z * c, p.y + z * s); if (k >= 0) { const v = d[k] + 0.9; d[k] = v > 3 ? 3 : v; } }
    }
    G.ver++;
  }
  clear() {
    const G = this.G; if (this.cver !== G.ver) {
      const d = G.d, t = this.thr, nx = G.nx, ny = G.ny, src = k => { if (d[k] > t) return true; if (d[k] < -t) return false; const i = k % nx, j = (k / nx) | 0; for (let n = 0; n < 8; n++) { const a = i + NB[n][0], b = j + NB[n][1]; if (a >= 0 && b >= 0 && a < nx && b < ny && d[b * nx + a] > t) return true; } return false; };
      this.clr = H.edt(nx, ny, G.res, src, 0.6); this.cver = G.ver;
    }
    return this.clr;
  }
  plan(x, y, P) {
    const G = this.G, nx = G.nx, ny = G.ny, N = this.N, d = G.d, t = this.thr, res = this.res, clr = this.clear(), c0 = this.clr0;
    if (!P.dist || P.dist.length !== N) { P.dist = new Float32Array(N); P.prev = new Int32Array(N); P.done = new Uint8Array(N); }
    const dist = P.dist, prev = P.prev, done = P.done; dist.fill(Infinity); prev.fill(-1); done.fill(0);
    const s = G.idx(x, y); P.src = s; if (s < 0) return P;
    const si = s % nx, sj = (s / nx) | 0, ok = k => d[k] < -t && (clr[k] >= c0 || (abs(k % nx - si) <= 2 && abs(((k / nx) | 0) - sj) <= 2));
    const q = new H.Heap(); dist[s] = 0; q.push(s, 0);
    while (q.size) {
      const u = q.pop(); if (done[u]) continue; done[u] = 1; const ui = u % nx, uj = (u / nx) | 0, du = dist[u];
      for (let n = 0; n < 8; n++) {
        const di = NB[n][0], dj = NB[n][1], i = ui + di, j = uj + dj; if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
        const v = j * nx + i; if (done[v] || !ok(v) || (di && dj && (!ok(uj * nx + i) || !ok(j * nx + ui)))) continue;
        const nd = du + res * NB[n][2] * (1 + 5 * max(0, 0.5 - clr[v])); if (nd < dist[v]) { dist[v] = nd; prev[v] = u; q.push(v, nd); }
      }
    }
    return P;
  }
  frontiers() {
    const G = this.G, nx = G.nx, ny = G.ny, N = this.N, d = G.d, t = this.thr, out = [];
    const F = this.isF || (this.isF = new Uint8Array(N)); F.fill(0);
    const unk = k => d[k] >= -t && d[k] <= t;
    for (let j = 1; j < ny - 1; j++) for (let i = 1; i < nx - 1; i++) { const k = j * nx + i; if (d[k] < -t && (unk(k - 1) || unk(k + 1) || unk(k - nx) || unk(k + nx))) F[k] = 1; }
    for (let k = 0; k < N; k++) {
      if (F[k] !== 1) continue; const cells = [k]; F[k] = 2;
      for (let h = 0; h < cells.length; h++) { const u = cells[h], ui = u % nx, uj = (u / nx) | 0; for (let n = 0; n < 8; n++) { const i = ui + NB[n][0], j = uj + NB[n][1]; if (i < 0 || j < 0 || i >= nx || j >= ny) continue; const v = j * nx + i; if (F[v] === 1) { F[v] = 2; cells.push(v); } } }
      if (cells.length < this.minN) continue;
      let sx = 0, sy = 0; for (const c of cells) { sx += this.cx(c); sy += this.cy(c); } sx /= cells.length; sy /= cells.length;
      let rep = cells[0], bd = Infinity; for (const c of cells) { const q = (this.cx(c) - sx) ** 2 + (this.cy(c) - sy) ** 2; if (q < bd) { bd = q; rep = c; } }
      const x = this.cx(rep), y = this.cy(rep); if (this.banned(x, y)) continue;
      out.push({ cells, n: cells.length, rep, x, y });
    }
    return (this.fr = out);
  }
  at(k, p, sp) { const x = this.cx(k), y = this.cy(k); return hypot(x - p.x, y - p.y) < 0.25 && !!sp && hypot(x - sp.x, y - sp.y) < 0.3; }
  banned(x, y) { for (const b of this.black) if (hypot(b.x - x, b.y - y) < 0.4) return true; return false; }
  reach(f, P) {
    const nx = this.G.nx, ny = this.G.ny, dist = P.dist, ri = f.rep % nx, rj = (f.rep / nx) | 0; let bk = -1, bq = Infinity;
    for (let dj = -3; dj <= 3; dj++) for (let di = -3; di <= 3; di++) { const i = ri + di, j = rj + dj; if (i < 0 || j < 0 || i >= nx || j >= ny) continue; const v = j * nx + i; if (!(dist[v] < Infinity)) continue; const q = di * di + dj * dj + dist[v] * 1e-3; if (q < bq) { bq = q; bk = v; } }
    if (bk >= 0) return [dist[bk], bk];
    for (const c of f.cells) { const ci = c % nx, cj = (c / nx) | 0; for (let dj = -2; dj <= 2; dj++) for (let di = -2; di <= 2; di++) { const i = ci + di, j = cj + dj; if (i < 0 || j < 0 || i >= nx || j >= ny) continue; const v = j * nx + i; if (!(dist[v] < Infinity)) continue; const q = (i - ri) ** 2 + (j - rj) ** 2 + dist[v] * 1e-3; if (q < bq) { bq = q; bk = v; } } }
    return bk >= 0 ? [dist[bk], bk] : [Infinity, -1];
  }
  gain(k, range, rays = 64) {
    const G = this.G, d = G.d, t = this.thr, st = this.stamp, sn = ++this.sn, x = this.cx(k), y = this.cy(k); let n = 0, stop = false;
    const fn = q => { if (stop) return; const v = d[q]; if (v > t) { stop = true; return; } if (v >= -t && st[q] !== sn) { st[q] = sn; n++; } };
    for (let i = 0; i < rays; i++) { const a = i * TAU / rays; stop = false; G.trace(x, y, x + range * cos(a), y + range * sin(a), fn); }
    return n * this.res * this.res;
  }
  path(P, k) {
    const cells = []; for (let u = k, n = 0; u >= 0 && n < 50000; n++) { cells.push(u); if (u === P.src) break; u = P.prev[u]; }
    cells.reverse(); const out = [];
    for (let i = 0; i < cells.length - 1;) { let j = min(cells.length - 1, i + 25); while (j > i + 1 && !this.los(cells[i], cells[j])) j--; out.push({ x: this.cx(cells[j]), y: this.cy(cells[j]) }); i = j; }
    if (!out.length) out.push({ x: this.cx(k), y: this.cy(k) });
    return out;
  }
  los(a, b) {
    const G = this.G, d = G.d, t = this.thr, clr = this.clear(), c0 = this.clr0; let ok = true;
    G.trace(this.cx(a), this.cy(a), this.cx(b), this.cy(b), k => { if (d[k] >= -t || clr[k] < c0) ok = false; }); return ok;
  }
  next(p, t) {
    if (!this.G.ver) return null;
    const fr = this.frontiers(), P = this.plan(p.x, p.y, this.P0); let best = null, bc = Infinity;
    for (const f of fr) { const [c, k] = this.reach(f, P); if (k < 0) continue; if (this.at(k, p, this.sp)) { this.black.push({ x: f.x, y: f.y }); continue; } if (c < bc) { bc = c; best = { f, k }; } }
    if (!best) { if (!fr.length || ++this.wait > 30) this.finished = true; this.goal = null; return null; }
    this.wait = 0; const gx = this.cx(best.k), gy = this.cy(best.k), dg = bc, pr = this.prog;
    if (pr && hypot(pr.x - gx, pr.y - gy) < 0.15) { if (dg < pr.d - 0.05) { pr.d = dg; pr.t = t; } else if (t - pr.t > 150) { this.black.push({ x: best.f.x, y: best.f.y }); this.prog = null; this.goal = null; return null; } }
    else this.prog = { x: gx, y: gy, d: dg, t };
    this.goal = { x: gx, y: gy }; return this.path(P, best.k);
  }
}
H.Explorer = Explorer;

const LAST = {}, CUR = {}, ODO = [0.006, 0.0001, 0.0015, 0.0003], GMIN = 0.25, WIN = 0.3;
const sig = R => H.ell2(R.S[0], R.S[1], R.S[3])[0];

H.eng('explore', {
  sim: true, drive: false,
  P: { cols: 9, rows: 6, braid: 0.3, mode: 'frontier', range: 2.5, minf: 0.5, gw: 0, rate: 1, lambda: 0.25, ncand: 30, policy: 'active', sthr: 0.2, an: 1, detour: 8, nr: 3, coord: 'burgard', beta: 0.1, speed: 0.6 },
  init(e) {
    const p = e.p, w = e.w, X = e.X = new Explorer(w, { minN: max(1, Math.round(p.minf / 0.1)) }), n = p.mode === 'multi' ? p.nr : 1;
    e.Xe = p.mode === 'active' ? new Explorer(w) : null; e.sim = null; e.done = false; e.tDone = 0; e.t90 = 0; e.lc = 0; e.lcs = []; e.fr = []; e.cands = []; e.disc = []; e.planMs = 0; e.nextPlan = 0; e.wait = 0; e.ate = 0; e.bestG = NaN;
    if (CUR[p.mode] && CUR[p.mode].length > 3) LAST[p.mode] = CUR[p.mode]; e.cov = CUR[p.mode] = []; e.aux = []; e.aux2 = [];
    e.mask = new Uint8Array(X.N); e.seen = new Uint8Array(X.N); e.nfree = 0; e.nseen = 0;
    for (let k = 0; k < X.N; k++) { const x = X.cx(k), y = X.cy(k); if (w.inside(x, y) && w.dist(x, y) > 0.08) { e.mask[k] = 1; e.nfree++; } }
    const c0 = w.cell(w.w * 0.06, w.h * 0.5), c = w.ctr(c0); e.R = [];
    for (let i = 0; i < n; i++) {
      const sim = new H.Sim(w, e.seed * 17 + i * 101, { speed: p.speed, start: c0 }), off = n > 1 ? 0.16 : 0, th = TAU * i / n;
      sim.mode = 'ext'; sim.p = { x: c.x + off * cos(th), y: c.y + off * sin(th), th }; sim.traj = [{ ...sim.p }];
      e.R.push({ i, sim, col: COLS[i % COLS.length], pe: { ...sim.p }, S: [0, 0, 0, 0, 0, 0], kf: [], route: [], ri: 0, goal: null, P: {}, dist: 0, prog: null, sc: null, rev: false, revK: null, arrived: false });
    }
    this.senseAll(e); this.sample(e, 0);
  },
  senseAll(e) {
    const p = e.p, X = e.X, G = X.G, mark = k => { if (e.mask[k] && !e.seen[k]) { e.seen[k] = 1; e.nseen++; } };
    for (const R of e.R) {
      const T = R.sim.p, sc = R.sc = Explorer.scan(e.w, T, 180, p.range, R.sim.r, 0.01);
      X.sense(T, sc); R.sp = { ...T }; if (e.Xe) e.Xe.sense(R.pe, sc);
      for (let i = 0; i < sc.z.length; i++) { const z = min(sc.z[i], p.range) - 0.05, a = T.th + sc.a[i]; G.trace(T.x, T.y, T.x + z * cos(a), T.y + z * sin(a), mark); }
      if (p.mode === 'active') R.kf.push({ Pe: { ...R.pe }, Pt: { ...T }, sc, S: R.S.slice(), sig: sig(R) });
    }
    e.fr = X.frontiers();
  },
  step(e) {
    const p = e.p, t = e.t + 1; if (e.done) return;
    for (const R of e.R) {
      R.sim.uext = this.ctrl(e, R); const u = R.sim.step(), T = R.sim.p; R.dist += abs(u.v) * u.dt;
      if (!R.mv || hypot(T.x - R.mv.x, T.y - R.mv.y) > 0.1 || !R.goal) R.mv = { x: T.x, y: T.y, t }; else if (t - R.mv.t > 50) { R.rec = 15; R.mv.t = t; if (++R.stuckN >= 2) this.ban(e, R); }
      if (p.mode === 'active') this.predict(e, R, u); else R.pe = { ...R.sim.p };
    }
    const arrived = e.R.some(R => R.arrived);
    if (t % 4 === 0 || arrived) { this.senseAll(e); if (p.mode === 'active') this.loops(e, e.R[0], t); }
    if (t >= e.nextPlan || arrived || this.stuck(e, t)) this.replan(e, t);
    if (t % 10 === 0) this.sample(e, t);
    if (t >= 6000 && !e.done) this.finish(e, t);
  },
  ctrl(e, R) {
    const Pe = R.sim.p; if (R.rec > 0) { R.rec--; return { v: -0.15, w: 1.2 }; }
    if (!R.route.length) return { v: 0, w: 0 };
    while (R.ri < R.route.length) { const q = R.route[R.ri], last = R.ri === R.route.length - 1; if (hypot(q.x - Pe.x, q.y - Pe.y) < (last ? 0.15 : 0.2)) R.ri++; else break; }
    if (R.ri >= R.route.length) { R.arrived = true; R.route = []; return { v: 0, w: 0 }; }
    const q = R.route[R.ri]; let hx = q.x - Pe.x, hy = q.y - Pe.y; const L = hypot(hx, hy) || 1; hx /= L; hy /= L;
    if (R.sc) {
      const sc = R.sc, k = TAU / sc.z.length; let rx = 0, ry = 0;
      for (let i = 0; i < sc.z.length; i++) { const z = sc.z[i]; if (z < 0.3) { const f = k * (0.3 - z) / 0.2, a = Pe.th + sc.a[i]; rx -= f * cos(a); ry -= f * sin(a); } }
      hx += 0.6 * rx; hy += 0.6 * ry;
    }
    const err = H.wrap(atan2(hy, hx) - Pe.th);
    return { v: R.sim.vmax * max(0, cos(err)) ** 4, w: H.clamp(3 * err, -2.2, 2.2) };
  },
  predict(e, R, u) {
    const a = ODO.map(x => x * e.p.an), o = R.sim.odo(u, a), P = R.pe, dt = o.dt, h = P.th + o.w * dt / 2, c = cos(h), s = sin(h), S = R.S;
    R.pe = H.motion(P, o.v, o.w, dt);
    const vv = a[0] * o.v * o.v + a[1] * o.w * o.w + 1e-8, ww = a[2] * o.v * o.v + a[3] * o.w * o.w + 1e-8, f02 = -o.v * dt * s, f12 = o.v * dt * c;
    const [xx, xy, xt, yy, yt, tt] = S, v00 = dt * c, v01 = -o.v * dt * dt * s / 2, v10 = dt * s, v11 = o.v * dt * dt * c / 2, v21 = dt;
    R.S = [xx + 2 * f02 * xt + f02 * f02 * tt + v00 * v00 * vv + v01 * v01 * ww, xy + f02 * yt + f12 * xt + f02 * f12 * tt + v00 * v10 * vv + v01 * v11 * ww, xt + f02 * tt + v01 * v21 * ww,
      yy + 2 * f12 * yt + f12 * f12 * tt + v10 * v10 * vv + v11 * v11 * ww, yt + f12 * tt + v11 * v21 * ww, tt + v21 * v21 * ww];
  },
  loops(e, R, t) {
    const n = R.kf.length - 1; if (n < 41 || t - (R.lcT ?? -99) < 20) return;
    const cur = R.kf[n]; let best = null, bj = -1;
    for (let j = 0; j < n - 40; j++) {
      const K = R.kf[j]; if (K.sig > 0.5 * cur.sig || (best && K.sig >= best.sig)) continue;
      if (hypot(K.Pt.x - cur.Pt.x, K.Pt.y - cur.Pt.y) > 1 || !e.w.sees(cur.Pt.x, cur.Pt.y, K.Pt.x, K.Pt.y, 0.05)) continue;
      const zt = H.rel(K.Pt, cur.Pt), ze = H.rel(K.Pe, cur.Pe); if (hypot(zt.x - ze.x, zt.y - ze.y) > WIN) continue; best = K; bj = j;
    }
    if (best) this.close(e, R, best, bj, t);
  },
  close(e, R, K, j0, t) {
    const r = R.sim.r, z = H.rel(K.Pt, R.sim.p), nw = H.oplus(K.Pe, { x: z.x + r.n(0.02), y: z.y + r.n(0.02), th: H.wrap(z.th + r.n(0.01)) }), old = R.pe, piv = K.Pe;
    const dth = H.wrap(nw.th - old.th), cd = cos(dth), sd = sin(dth), ox = old.x - piv.x, oy = old.y - piv.y, tx = nw.x - piv.x - (cd * ox - sd * oy), ty = nw.y - piv.y - (sd * ox + cd * oy);
    const n = R.kf.length - 1, s0 = K.sig * K.sig, rr = 0.02 * 0.02;
    for (let j = j0 + 1; j <= n; j++) {
      const F = R.kf[j], f = (j - j0) / (n - j0), cf = cos(f * dth), sf = sin(f * dth), qx = F.Pe.x - piv.x, qy = F.Pe.y - piv.y;
      F.Pe = { x: piv.x + cf * qx - sf * qy + f * tx, y: piv.y + sf * qx + cf * qy + f * ty, th: H.wrap(F.Pe.th + f * dth) };
      const ns = min(F.sig, sqrt(s0 * f + F.sig * F.sig * (1 - f) + rr)), q = F.sig > 1e-9 ? (ns / F.sig) ** 2 : 1; F.S = F.S.map(x => x * q); F.sig = ns;
    }
    R.pe = { ...R.kf[n].Pe }; R.S = K.S.map((x, i) => x + (i === 0 || i === 3 ? rr : i === 5 ? 1e-4 : 0)); R.kf[n].S = R.S.slice(); R.kf[n].sig = sig(R);
    R.lcT = t; e.lc++; e.lcs.push({ a: { ...K.Pe }, b: { ...R.pe }, t }); R.rev = false; R.revK = null;
    const Xe = e.Xe; Xe.G.d.fill(0); for (const Q of e.R) for (const F of Q.kf) Xe.sense(F.Pe, F.sc);
  },
  stuck(e, t) {
    let s = false;
    for (const R of e.R) { if (!R.goal || !R.prog) continue; const d = this.rem(R); if (d < R.prog.d - 0.05) { R.prog.d = d; R.prog.t = t; } else if (t - R.prog.t > 150) { this.ban(e, R); s = true; } }
    return s;
  },
  ban(e, R) { const G = R.goal; if (G.K) G.K.bad = true; else e.X.black.push(G.f ? { x: G.f.x, y: G.f.y } : { x: G.x, y: G.y }); R.goal = null; R.prog = null; R.route = []; R.ri = 0; },
  replan(e, t) {
    const p = e.p, X = e.X, t0 = performance.now(); e.nextPlan = t + max(1, Math.round(10 / p.rate));
    for (const R of e.R) { X.plan(R.sim.p.x, R.sim.p.y, R.P); R.arrived = false; }
    const fr = e.fr = e.fr.filter(f => !X.banned(f.x, f.y));
    const rc = e.R.map(R => fr.map(f => { const q = X.reach(f, R.P); if (q[1] >= 0 && X.at(q[1], R.sim.p, R.sp)) { X.black.push({ x: f.x, y: f.y }); return [Infinity, -1]; } return q; }));
    const any = rc.some(r => r.some(q => q[1] >= 0));
    if (!fr.length || (!any && ++e.wait > 30)) { this.finish(e, t); return; } if (any) e.wait = 0;
    if (p.mode === 'multi') this.assign(e, fr, rc);
    else {
      const R = e.R[0]; let g = null;
      if (p.mode === 'active') { if (R.rev && R.revK && hypot(R.revK.Pt.x - R.sim.p.x, R.revK.Pt.y - R.sim.p.y) < 0.3) { for (const K of R.kf) if (hypot(K.Pt.x - R.revK.Pt.x, K.Pt.y - R.revK.Pt.y) < 0.6) K.bad = true; } if (p.policy === 'active') g = this.revisit(e, R); }
      if (!g) { g = p.mode === 'nbv' ? this.nbv(e, R, fr, rc[0]) : this.nearest(e, fr, rc[0]); if (!g && p.mode === 'nbv' && any) { this.finish(e, t); return; } }
      this.go(e, R, g);
    }
    e.planMs = performance.now() - t0;
  },
  nearest(e, fr, rc) { const G0 = e.R[0].goal; let best = null, bs = Infinity; fr.forEach((f, j) => { const [c, k] = rc[j]; if (k < 0) return; const s = c - e.p.gw * f.n * e.X.res - (G0 && G0.f && hypot(G0.f.x - f.x, G0.f.y - f.y) < 0.6 ? 0.5 : 0); if (s < bs) { bs = s; best = { k, c, f }; } }); return best; },
  nbv(e, R, fr, rc) {
    const p = e.p, X = e.X, P = R.P, C = [];
    fr.forEach((f, j) => { if (rc[j][1] >= 0) C.push(rc[j][1]); });
    for (let tries = 0, n = 0; n < p.ncand && tries < p.ncand * 30; tries++) { const k = e.r.int(X.N); if (isFinite(P.dist[k]) && P.dist[k] > 0.3) { C.push(k); n++; } }
    let best = null, bu = 0; e.cands = [];
    for (const k of C) {
      const x = X.cx(k), y = X.cy(k); if (X.banned(x, y)) continue;
      const G = X.gain(k, p.range), L = P.dist[k], U = G * exp(-p.lambda * L); e.cands.push({ x, y, U, G });
      if (G >= GMIN && U > bu) { bu = U; best = { k, c: L, G, U }; }
    }
    e.bestG = best ? best.G : 0; return best;
  },
  revisit(e, R) {
    const p = e.p, X = e.X, s = sig(R);
    if (R.rev && R.revK && !R.revK.bad) { const k = X.G.idx(R.revK.Pt.x, R.revK.Pt.y); if (k >= 0 && R.P.dist[k] < Infinity) return { k, c: R.P.dist[k], K: R.revK }; }
    if (s < p.sthr) { R.rev = false; R.revK = null; return null; }
    const n = R.kf.length; let best = null, bc = Infinity;
    for (let j = 0; j < n - 40; j += 2) { const K = R.kf[j]; if (K.bad || K.sig > 0.5 * s) continue; const k = X.G.idx(K.Pt.x, K.Pt.y); if (k < 0) continue; const c = R.P.dist[k]; if (c < bc && c <= p.detour) { bc = c; best = { k, c, K }; } }
    R.rev = !!best; R.revK = best ? best.K : null; return best;
  },
  assign(e, fr, rc) {
    const p = e.p, R = e.R, U = fr.map(() => 1), free = new Set(R.map(r => r.i)), co = p.coord === 'burgard'; e.disc = [];
    while (free.size) {
      let bi = -1, bj = -1, bs = -Infinity;
      for (const i of free) for (let j = 0; j < fr.length; j++) { const [c, k] = rc[i][j]; if (k < 0) continue; const s = co ? U[j] - p.beta * c : -c; if (s > bs) { bs = s; bi = i; bj = j; } }
      if (bi < 0) break; free.delete(bi); this.go(e, R[bi], { k: rc[bi][bj][1], c: rc[bi][bj][0], f: fr[bj] });
      if (co) { for (let j = 0; j < fr.length; j++) { const d = hypot(fr[j].x - fr[bj].x, fr[j].y - fr[bj].y); if (d < p.range) U[j] -= 1 - d / p.range; } e.disc.push(fr[bj]); }
    }
    for (const i of free) this.go(e, R[i], null);
  },
  go(e, R, g) {
    if (!g) { R.route = []; R.ri = 0; R.goal = null; R.prog = null; return; }
    const X = e.X, gx = X.cx(g.k), gy = X.cy(g.k), same = R.goal && hypot(R.goal.x - gx, R.goal.y - gy) < 0.15;
    R.goal = { x: gx, y: gy, f: g.f || null, K: g.K || null };
    R.route = X.path(R.P, g.k); R.ri = 0;
    if (!same || !R.prog) { R.prog = { d: this.rem(R), t: e.t }; R.stuckN = 0; }
  },
  rem(R) { let d = 0, a = R.sim.p; for (let i = R.ri; i < R.route.length; i++) { const b = R.route[i]; d += hypot(b.x - a.x, b.y - a.y); a = b; } return d; },
  finish(e, t) { e.done = true; e.tDone = t; for (const R of e.R) { R.route = []; R.goal = null; } if (t % 10) this.sample(e, t); },
  ate(e) { const kf = e.R[0].kf; let s = 0; for (const K of kf) s += (K.Pe.x - K.Pt.x) ** 2 + (K.Pe.y - K.Pt.y) ** 2; return kf.length ? sqrt(s / kf.length) : 0; },
  sample(e, t) {
    const p = e.p, cov = e.nseen / max(1, e.nfree); e.cov.push(100 * cov); if (!e.t90 && cov >= 0.9) e.t90 = max(t, 1);
    if (p.mode === 'frontier') e.aux.push(e.fr.length);
    else if (p.mode === 'nbv') e.aux.push(e.bestG);
    else if (p.mode === 'active') { const R = e.R[0]; e.aux.push(hypot(R.pe.x - R.sim.p.x, R.pe.y - R.sim.p.y)); e.aux2.push(2 * sig(R)); e.ate = this.ate(e); }
    else { let s = 0, n = 0; for (let i = 0; i < e.R.length; i++) for (let j = i + 1; j < e.R.length; j++) { s += hypot(e.R[i].sim.p.x - e.R[j].sim.p.x, e.R[i].sim.p.y - e.R[j].sim.p.y); n++; } e.aux.push(n ? s / n : 0); }
  },
  draw(e, g) {
    const p = e.p, X = e.X, w = e.w, G = X.G, { m, s } = H.lay(g, 0.3), v = e.v = H.view(m, -0.15, -0.15, w.w + 0.15, w.h + 0.15), c = g.ctx, t = X.thr, P = g.c.rgb.panel, I = g.c.rgb.ink, act = p.mode === 'active';
    c.fillStyle = g.c.a('mut', 0.2); c.fillRect(v.X(-0.05), v.Y(-0.05), (w.w + 0.1) * v.s, (w.h + 0.1) * v.s);
    H.dGrid(g, v, act ? e.Xe.G : G, l => l < -t ? [P[0], P[1], P[2], 255] : l > t ? [I[0], I[1], I[2], 255] : [0, 0, 0, 0]);
    H.dMaze(g, v, w, { a: 0.16 });
    const cs = max(1.5, X.res * v.s); c.fillStyle = g.c.gold; for (const f of e.fr) for (const k of f.cells) c.fillRect(v.X(X.cx(k)) - cs / 2, v.Y(X.cy(k)) - cs / 2, cs, cs);
    c.save(); c.strokeStyle = g.c.a('red', 0.8); c.lineWidth = 1.5; c.beginPath(); for (const b of X.black) { const bx = v.X(b.x), by = v.Y(b.y); c.moveTo(bx - 4, by - 4); c.lineTo(bx + 4, by + 4); c.moveTo(bx + 4, by - 4); c.lineTo(bx - 4, by + 4); } c.stroke(); c.restore();
    if (p.mode === 'multi' && p.coord === 'burgard' && !e.done) { c.save(); c.fillStyle = g.c.a('mut', 0.08); c.strokeStyle = g.c.a('mut', 0.35); c.setLineDash([3, 4]); for (const f of e.disc) { c.beginPath(); c.arc(v.X(f.x), v.Y(f.y), p.range * v.s, 0, TAU); c.fill(); c.stroke(); } c.restore(); }
    if (p.mode === 'nbv' && !e.done && e.cands.length) { const um = max(1e-6, ...e.cands.map(q => q.U)); c.save(); for (const q of e.cands) { c.fillStyle = g.c.a('blue', 0.35 + 0.5 * q.U / um); c.beginPath(); c.arc(v.X(q.x), v.Y(q.y), 1.5 + 5 * sqrt(q.U / um), 0, TAU); c.fill(); } c.restore(); }
    for (const L of e.lcs) { const age = (e.done ? e.tDone : e.t) - L.t; if (age < 80) H.mLine(g, v.X(L.a.x), v.Y(L.a.y), v.X(L.b.x), v.Y(L.b.y), g.c.a('teal', 1 - age / 90), 2.5); }
    for (const R of e.R) {
      const col = p.mode === 'multi' ? R.col : 'acc';
      H.dPath(g, v, R.sim.traj, g.c.a(act ? 'ink' : col, act ? 0.3 : 0.45), 1.4);
      if (act) H.dPath(g, v, R.kf.map(K => K.Pe), g.c.a('acc', 0.8), 1.6);
      if (R.route.length && R.goal) { H.dPath(g, v, [R.sim.p, ...R.route.slice(R.ri)], g.c[R.rev ? 'teal' : col], 1.6, [5, 4]); c.save(); c.strokeStyle = g.c[R.rev ? 'teal' : col]; c.lineWidth = 2.2; c.beginPath(); c.arc(v.X(R.goal.x), v.Y(R.goal.y), max(6, 0.18 * v.s), 0, TAU); c.stroke(); c.restore(); }
      if (act) { H.dEll(g, v, R.pe.x, R.pe.y, R.S[0], R.S[1], R.S[3], g.c.acc, 2, g.c.a('acc', 0.1), 1.5); H.dRobot(g, v, R.sim.p, g.c.ink, 0.15); H.dRobot(g, v, R.pe, g.c.acc, 0.12, { fill: 'transparent', lw: 2.5 }); }
      else H.dRobot(g, v, R.sim.p, g.c[col], 0.15);
    }
    if (e.done) { const msg = `Exploration finished after ${(e.tDone / 10).toFixed(0)} s`, x = m.x + m.w / 2; H.font(g, 13, 600); const tw = c.measureText(msg).width + 20; c.fillStyle = g.c.a('panel', 0.92); c.fillRect(x - tw / 2, m.y + 8, tw, 26); H.text(g, msg, x, m.y + 26, { sz: 13, w: 600, al: 'center' }); }
    const rr = H.rows(s, 2), last = LAST[p.mode], n = max(60, e.cov.length, last ? last.length : 0), pad = d => d.length >= n ? d : d.concat(new Array(n - d.length).fill(NaN));
    const ser = []; if (last) ser.push({ d: pad(last), c: 'mut', dash: [4, 3], l: 'Previous run' }); ser.push({ d: pad(e.cov), c: 'acc', w: 2, l: 'This run' });
    H.plot(g, rr[0], ser, { title: `Explored (%) over ${n} s`, lo: 0, hi: 100, n, lab: !!last });
    if (p.mode === 'frontier') H.plot(g, rr[1], [{ d: pad(e.aux), c: 'gold' }], { title: 'Frontier clusters', lo: 0, n });
    else if (p.mode === 'nbv') H.plot(g, rr[1], [{ d: pad(e.aux), c: 'blue' }], { title: 'Gain of the chosen view (m²)', lo: 0, n });
    else if (act) H.plot(g, rr[1], [{ d: pad(e.aux2), c: 'mut', dash: [4, 3], l: '2σ' }, { d: pad(e.aux), c: 'acc', l: 'Error' }], { title: 'Position error and 2σ (m)', lo: 0, n, lab: true });
    else H.plot(g, rr[1], [{ d: pad(e.aux), c: 'plum' }], { title: 'Mean distance between robots (m)', lo: 0, n });
  },
  stats(e) {
    const p = e.p, cov = (100 * e.nseen / max(1, e.nfree)).toFixed(0) + '%', T = ((e.done ? e.tDone : e.t) / 10).toFixed(0) + ' s', t90 = e.t90 ? (e.t90 / 10).toFixed(0) + ' s' : '–', dist = e.R.reduce((a, R) => a + R.dist, 0).toFixed(1) + ' m';
    if (p.mode === 'active') { const R = e.R[0]; return [['Explored', cov], ['Position error', (hypot(R.pe.x - R.sim.p.x, R.pe.y - R.sim.p.y) * 100).toFixed(0) + ' cm'], ['Uncertainty σ', (sig(R) * 100).toFixed(0) + ' cm'], ['Loop closures', e.lc], ['Map error (RMS)', (100 * e.ate).toFixed(0) + ' cm']]; }
    const o = [['Explored', cov], ['Time', T], ['Time to 90%', t90], [p.mode === 'multi' ? 'Distance, all robots' : 'Distance', dist]];
    if (p.mode === 'frontier') o.push(['Frontiers', e.fr.length]); else if (p.mode === 'nbv') o.push(['Planning time', e.planMs.toFixed(1) + ' ms']);
    return o;
  },
  leg: e => {
    const m = e ? e.p.mode : 'frontier', base = [['gold', 'Frontier cells: known free space next to unknown', 's'], ['mut', 'Unknown space (faint lines: the true maze)', 's'], ['red', 'Red crosses: goals given up on']];
    if (m === 'active') return [['ink', 'True robot and path'], ['acc', 'SLAM estimate, its 2σ ellipse and the map built from it'], ['teal', 'Loop closure; teal ring: revisit goal'], ...base];
    if (m === 'multi') return [['acc', 'Robots, paths and goals (rings), one colour each'], ...base, ['mut', 'Dashed circles: utility lowered near assigned goals', 'd']];
    return [['acc', 'Robot, planned path and chosen goal (ring)'], ...(m === 'nbv' ? [['blue', 'Candidate views (bigger: higher utility)', 'o']] : []), ...base];
  },
});
})();
