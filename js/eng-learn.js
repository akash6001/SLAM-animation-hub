/* eng-learn.js: learning-based SLAM demos (neural implicit map, Gaussian splatting, learned VO, pointmap networks) */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, log10, PI, hypot, tanh } = Math, TAU = 2 * PI, D = PI / 180, L = H.L;
const sig = x => 1 / (1 + exp(-x)), bce = (l, t) => (l > 0 ? l + Math.log1p(exp(-l)) : Math.log1p(exp(l))) - t * l;
const ODO = an => [0.02, 0.002, 0.01, 0.03].map(x => x * an);

/* small fully connected network with manual backprop and Adam */
class MLP {
  constructor(sizes, r, act = 'relu') {
    this.s = sizes; this.act = act; this.off = []; let n = 0;
    for (let l = 0; l < sizes.length - 1; l++) { this.off.push(n); n += sizes[l] * sizes[l + 1] + sizes[l + 1]; }
    this.th = new Float64Array(n); this.g = new Float64Array(n);
    for (let l = 0; l < sizes.length - 1; l++) { const a = sizes[l], b = sizes[l + 1], o = this.off[l], sc = sqrt((act === 'relu' ? 2 : 1) / a); for (let i = 0; i < a * b; i++) this.th[o + i] = r.n(sc); }
    this.opt = new H.Adam(n, 0.001);
  }
  f(x) {
    const S = this.s, th = this.th, zs = [x]; let h = x;
    for (let l = 0; l < S.length - 1; l++) {
      const a = S[l], b = S[l + 1], o = this.off[l], z = new Float64Array(b), last = l === S.length - 2;
      for (let j = 0; j < b; j++) z[j] = th[o + a * b + j];
      for (let i = 0; i < a; i++) { const hi = h[i]; if (hi === 0) continue; const ro = o + i * b; for (let j = 0; j < b; j++) z[j] += hi * th[ro + j]; }
      if (!last) for (let j = 0; j < b; j++) z[j] = this.act === 'relu' ? (z[j] > 0 ? z[j] : 0) : tanh(z[j]);
      zs.push(z); h = z;
    }
    return { y: h, zs };
  }
  b(c, dy) {
    const S = this.s, th = this.th, g = this.g; let d = Float64Array.from(dy);
    for (let l = S.length - 2; l >= 0; l--) {
      const a = S[l], b = S[l + 1], o = this.off[l], hin = c.zs[l], dn = new Float64Array(a);
      for (let j = 0; j < b; j++) g[o + a * b + j] += d[j];
      for (let i = 0; i < a; i++) { const hi = hin[i], ro = o + i * b; let s = 0; for (let j = 0; j < b; j++) { g[ro + j] += hi * d[j]; s += th[ro + j] * d[j]; } dn[i] = s; }
      if (l > 0) for (let i = 0; i < a; i++) dn[i] *= this.act === 'relu' ? (hin[i] > 0 ? 1 : 0) : 1 - hin[i] * hin[i];
      d = dn;
    }
  }
  step(lr, n = 1) { const g = this.g; if (n !== 1) for (let i = 0; i < g.length; i++) g[i] /= n; this.opt.lr = lr; this.opt.step(this.th, g); g.fill(0); }
}
H.MLP = MLP;

/* =============== neural implicit SLAM: occupancy field learned online, tracking against it =============== */
H.eng('neural', {
  sim: true, P: { cols: 4, rows: 3, braid: 0.5, model: 'grid', replay: true, track: 'map', its: 2, rays: 18, lr: 1, L: 5, an: 1, beams: 48, maxR: 4, sd: 0.01, speed: 0.5 },
  init(e) {
    const p = e.p, w = e.w;
    if (p.model === 'grid') { let n = 0; e.lv = [0.4, 0.1].map(rs => { const l = { rs, nx: ceil(w.w / rs) + 2, ny: ceil(w.h / rs) + 2, o: n }; n += l.nx * l.ny; return l; }); e.th = new Float64Array(n); e.gr = new Float64Array(n); e.opt = new H.Adam(n, 0.05); e.np = n; }
    else { e.din = 2 + 4 * p.L; e.net = new MLP([e.din, 32, 32, 1], H.rng(e.seed + 5)); e.np = e.net.th.length; }
    e.est = { ...e.sim.p }; e.odo = { ...e.sim.p }; e.kfs = []; e.err = H.err(); e.acc = H.series(); e.path = [{ ...e.est }]; e.opath = [{ ...e.odo }]; e.ms = 0; e.loss = H.series();
    e.oc = 0.25; e.onx = ceil(w.w / e.oc); e.obs = new Uint8Array(e.onx * ceil(w.h / e.oc)); e.G = new H.Grid(w.w, w.h, 0.05); e.G.ver = 0; e.ev = this.evalPts(e);
    const sc = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, p.sd); e.cur = { P: { ...e.est }, z: sc.z, a: sc.a }; e.kfs.push(e.cur); this.mark(e, e.cur);
    for (let k = 0; k < 40; k++) this.train1(e, [e.cur]);
    this.image(e); this.evaluate(e);
  },
  enc(e, x, y) { const w = e.w, a = 2 * x / w.w - 1, b = 2 * y / w.h - 1, f = new Float64Array(e.din); f[0] = a; f[1] = b; for (let l = 0; l < e.p.L; l++) { const s = PI * 2 ** l; f[2 + 4 * l] = sin(s * a); f[3 + 4 * l] = cos(s * a); f[4 + 4 * l] = sin(s * b); f[5 + 4 * l] = cos(s * b); } return f; },
  gi(l, x, y) { const fx = H.clamp(x / l.rs + 0.5, 0, l.nx - 1.001), fy = H.clamp(y / l.rs + 0.5, 0, l.ny - 1.001), i = floor(fx), j = floor(fy); return [l.o + j * l.nx + i, fx - i, fy - j, l.nx]; },
  q(e, x, y) { if (e.p.model !== 'grid') return e.net.f(this.enc(e, x, y)).y[0]; let s = 0; const th = e.th; for (const l of e.lv) { const [k, u, v, nx] = this.gi(l, x, y); s += (1 - u) * (1 - v) * th[k] + u * (1 - v) * th[k + 1] + (1 - u) * v * th[k + nx] + u * v * th[k + nx + 1]; } return s; },
  sample(e, x, y, tg, wt) { // one supervised point: target 1 (occupied) or 0 (free); binary cross-entropy
    if (e.p.model === 'grid') { const lg = this.q(e, x, y), d = wt * (sig(lg) - tg), gr = e.gr; for (const l of e.lv) { const [k, u, v, nx] = this.gi(l, x, y); gr[k] += (1 - u) * (1 - v) * d; gr[k + 1] += u * (1 - v) * d; gr[k + nx] += (1 - u) * v * d; gr[k + nx + 1] += u * v * d; } return wt * bce(lg, tg); }
    const c = e.net.f(this.enc(e, x, y)), lg = c.y[0]; e.net.b(c, [wt * (sig(lg) - tg)]); return wt * bce(lg, tg);
  },
  rays(e, fr, nr) { const p = e.p, P = fr.P; let Ls = 0, n = 0;
    for (let k = 0; k < nr; k++) { const i = e.r.int(fr.z.length), z = fr.z[i], a = P.th + fr.a[i], ca = cos(a), sa = sin(a), hit = z < p.maxR, far = hit ? z : p.maxR, dl = 0.06;
      for (let s = 0; s < 6; s++) { const t = (s + e.r()) / 6 * max(0, far - dl); Ls += this.sample(e, P.x + t * ca, P.y + t * sa, 0, 1); n++; }
      if (hit) for (let s = 0; s < 2; s++) { const t = z + (e.r() - 0.5) * dl; Ls += this.sample(e, P.x + t * ca, P.y + t * sa, 1, 3); n++; } }
    return [Ls, n]; },
  train1(e, frames) { const p = e.p; let Ls = 0, n = 0; for (const fr of frames) { const [a, b] = this.rays(e, fr, max(1, Math.round(p.rays / frames.length))); Ls += a; n += b; }
    if (p.model === 'grid') { e.opt.lr = 0.05 * p.lr; for (let i = 0; i < e.gr.length; i++) if (e.gr[i]) e.gr[i] /= n; e.opt.step(e.th, e.gr); e.gr.fill(0); } else e.net.step(0.003 * p.lr, n);
    return Ls / max(1, n); },
  track(e, sc, pred) { // Gauss-Newton on 1 - occupancy at the scan endpoints, with a weak prior on the odometry prediction
    const p = e.p, pts = [], h = 0.025; let P = { ...pred };
    for (let i = 0; i < sc.z.length; i++) if (sc.z[i] < p.maxR) pts.push([sc.z[i] * cos(sc.a[i]), sc.z[i] * sin(sc.a[i])]);
    for (let it = 0; it < 4; it++) {
      const A = [[300, 0, 0], [0, 300, 0], [0, 0, 300]], b = [300 * (P.x - pred.x), 300 * (P.y - pred.y), 300 * H.wrap(P.th - pred.th)], c = cos(P.th), s = sin(P.th);
      for (const q of pts) { const [x, y] = H.tf(P, q[0], q[1]), o = sig(this.q(e, x, y)), r = 1 - o, gx = (sig(this.q(e, x + h, y)) - o) / h, gy = (sig(this.q(e, x, y + h)) - o) / h, J = [-gx, -gy, -(gx * (-s * q[0] - c * q[1]) + gy * (c * q[0] - s * q[1]))], wt = r < 0.5 ? 1 : 0.5 / r;
        for (let u = 0; u < 3; u++) { b[u] += wt * J[u] * r; for (let v = 0; v < 3; v++) A[u][v] += wt * J[u] * J[v]; } }
      const dx = L.mv(L.inv(A), b); P = { x: P.x - dx[0], y: P.y - dx[1], th: H.wrap(P.th - dx[2]) };
    }
    return P;
  },
  mark(e, fr) { const p = e.p, P = fr.P; for (let i = 0; i < fr.z.length; i++) { const z = min(fr.z[i] + 0.05, p.maxR), a = P.th + fr.a[i]; for (let t = 0; t <= z; t += 0.1) { const x = P.x + t * cos(a), y = P.y + t * sin(a); if (!e.w.inside(x, y)) break; e.obs[floor(y / e.oc) * e.onx + floor(x / e.oc)] = 1; } } },
  evalPts(e) { const w = e.w, o = []; for (const s of w.segs) { const L2 = hypot(s.x2 - s.x1, s.y2 - s.y1); for (let t = 0.05; t < L2; t += 0.1) o.push([s.x1 + (s.x2 - s.x1) * t / L2, s.y1 + (s.y2 - s.y1) * t / L2, 1]); }
    for (let x = 0.05; x < w.w; x += 0.1) for (let y = 0.05; y < w.h; y += 0.1) if (w.dist(x, y) > 0.12) o.push([x, y, 0]); return o; },
  evaluate(e) { let t1 = 0, n1 = 0, t0 = 0, n0 = 0; for (const [x, y, occ] of e.ev) { if (!e.obs[min(e.obs.length - 1, floor(y / e.oc) * e.onx + floor(x / e.oc))]) continue; const o = this.q(e, x, y) > 0; if (occ) { n1++; t1 += o; } else { n0++; t0 += !o; } } e.acc.push(n1 && n0 ? 50 * (t1 / n1 + t0 / n0) : 50); },
  image(e) { const G = e.G; for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) G.d[j * G.nx + i] = this.q(e, (i + 0.5) * G.res, (j + 0.5) * G.res); G.ver++; },
  step(e) {
    const p = e.p, u = e.sim.step(), uo = e.sim.odo(u, ODO(p.an)), t0 = performance.now();
    e.odo = H.motion(e.odo, uo.v, uo.w, uo.dt); const pred = H.motion(e.est, uo.v, uo.w, uo.dt), sc = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, p.sd);
    e.est = p.track === 'gt' ? { ...e.sim.p } : p.track === 'odom' ? pred : this.track(e, sc, pred);
    e.cur = { P: { ...e.est }, z: sc.z, a: sc.a };
    if (e.t % 5 === 0) { e.kfs.push(e.cur); this.mark(e, e.cur); if (e.kfs.length > 150) e.kfs.splice(1 + e.r.int(e.kfs.length - 1), 1); }
    let Ls = 0; for (let it = 0; it < p.its; it++) { const fr = [e.cur]; if (p.replay && e.kfs.length > 1) fr.push(e.kfs[e.r.int(e.kfs.length)], e.kfs[e.r.int(e.kfs.length)]); Ls += this.train1(e, fr); } e.loss.push(Ls / p.its);
    e.ms = 0.9 * e.ms + 0.1 * (performance.now() - t0);
    const s = e.sim.p; e.err.push(hypot(e.est.x - s.x, e.est.y - s.y), abs(H.wrap(e.est.th - s.th)) / D);
    if (e.t % 3 === 0) { e.path.push({ ...e.est }); e.opath.push({ ...e.odo }); if (e.path.length > 1500) { e.path.shift(); e.opath.shift(); } }
    if (e.t % 10 === 0) { this.image(e); this.evaluate(e); }
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), w = e.w, v = e.v = H.view(m, -0.1, -0.1, w.w + 0.1, w.h + 0.1);
    H.dGrid(g, v, e.G, H.occFn(g)); H.dMaze(g, v, w, { a: 0.18 });
    H.dPath(g, v, e.sim.traj.slice(-900), g.c.a('ink', 0.45), 1.2); if (p.track === 'map') H.dPath(g, v, e.opath, g.c.a('blue', 0.7), 1.2, [4, 3]); H.dPath(g, v, e.path, g.c.acc, 2);
    const pts = []; for (let i = 0; i < e.cur.z.length; i++) if (e.cur.z[i] < p.maxR) pts.push(H.tf(e.est, e.cur.z[i] * cos(e.cur.a[i]), e.cur.z[i] * sin(e.cur.a[i]))); H.dPts(g, v, pts, g.c.blue, 1.8);
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.12); H.dRobot(g, v, e.est, g.c.acc, 0.1, { fill: 'transparent' });
    const rr = H.rows(s, 2); H.plot(g, rr[0], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Tracking error (cm)', lo: 0 }); H.plot(g, rr[1], [{ d: e.acc.d, c: 'teal' }], { title: 'Map accuracy where observed (%)', lo: 50, hi: 100 });
  },
  stats(e) { return [[e.p.model === 'grid' ? 'Grid values' : 'Network weights', e.np.toLocaleString()], ['Keyframes', e.kfs.length], ['Tracking error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(1) + ' cm'], ['Map accuracy', (e.acc.d.at(-1) ?? 0).toFixed(1) + '%'], ['Time per frame', e.ms.toFixed(1) + ' ms']]; },
  leg: e => [['ink', 'Learned occupancy (dark = occupied)', 's'], ['blue', 'Current scan at the estimated pose', 's'], ['acc', 'Estimated path'], ...(e && e.p.track === 'map' ? [['blue', 'Odometry alone', 'd']] : []), ['ink', 'True path']],
});

/* =============== Gaussian splatting SLAM: 2D Gaussians rendered into a 1D camera =============== */
const adamG = (q, g, lr) => { if (!q.m) { q.m = [0, 0, 0, 0, 0]; q.v = [0, 0, 0, 0, 0]; q.t = 0; } q.t++; const c1 = 1 - 0.9 ** q.t, c2 = 1 - 0.999 ** q.t, k = ['x', 'y', 's', 'o', 'c'];
  for (let i = 0; i < 5; i++) { q.m[i] = 0.9 * q.m[i] + 0.1 * g[i]; q.v[i] = 0.999 * q.v[i] + 0.001 * g[i] * g[i]; q[k[i]] -= lr[i] * (q.m[i] / c1) / (sqrt(q.v[i] / c2) + 1e-8); } };
H.eng('splat', {
  sim: true, P: { cols: 4, rows: 3, braid: 0.5, feat: 6, npx: 64, fov: 90, its: 3, tits: 10, dens: 0.6, prune: 0.05, track: 'render', wd: 1, an: 1, lr: 1, speed: 0.4 },
  init(e) {
    const p = e.p; e.f = (p.npx / 2) / Math.tan(p.fov * D / 2); e.G = []; e.kfs = []; e.err = H.err(); e.psnr = H.series(); e.cnt = H.series(); e.est = { ...e.sim.p }; e.odo = { ...e.est }; e.path = [{ ...e.est }]; e.opath = [{ ...e.est }]; e.ms = 0; e.added = 0; e.pruned = 0;
    e.cur = { P: { ...e.est }, ...this.frame(e, e.sim.p) }; e.kfs.push(e.cur); this.densify(e, e.cur); for (let k = 0; k < 12; k++) this.map(e);
    e.rend = this.render(e, e.est, e.cur);
  },
  frame(e, P) { const c = H.cam(e.w, P, { n: e.p.npx, fov: e.p.fov * D, maxR: 8 }); return { I: c.I, Dm: c.D }; },
  // render the Gaussians into the 1D camera at pose P. With a target and mode 'map' it accumulates parameter gradients;
  // with mode 'track' it builds the Gauss-Newton system for the camera pose.
  render(e, P, tgt, mode) {
    const p = e.p, n = p.npx, f = e.f, c = cos(P.th), s = sin(P.th), list = [];
    for (const q of e.G) { const dx = q.x - P.x, dy = q.y - P.y, cx = c * dx + s * dy; if (cx < 0.05) continue; const cy = -s * dx + c * dy, su = max(0.3, f * exp(q.s) / cx), mu = f * cy / cx + n / 2; if (mu + 3.5 * su < 0 || mu - 3.5 * su > n) continue; q.r = { cx, cy, mu, su, o: sig(q.o), col: sig(q.c), gc: 0, go: 0, gs: 0, gx: 0, gy: 0 }; list.push(q); }
    list.sort((a, b) => a.r.cx - b.r.cx);
    const C = new Float64Array(n), Dp = new Float64Array(n), A = new Float64Array(n), JtJ = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], Jtr = [0, 0, 0], act = []; let se = 0, cnt = 0;
    for (let u = 0; u < n; u++) {
      const uc = u + 0.5; let T = 1, cc = 0, dd = 0; act.length = 0;
      for (const q of list) { const R = q.r, d = (uc - R.mu) / R.su; if (d * d > 12) continue; const gv = exp(-0.5 * d * d), al = min(0.99, R.o * gv); if (al < 0.004) continue; act.push(q, al, T, gv, d); cc += R.col * al * T; dd += R.cx * al * T; T *= 1 - al; if (T < 1e-3) break; }
      A[u] = 1 - T; C[u] = cc; Dp[u] = dd;
      if (!tgt) continue;
      const valid = tgt.Dm[u] > 0, eC = cc - tgt.I[u], eD = valid ? dd + T * tgt.Dm[u] - tgt.Dm[u] : 0; se += eC * eC; cnt++;
      if (!mode || (mode === 'track' && A[u] < 0.9)) continue;
      let accC = 0, accD = valid ? T * tgt.Dm[u] : 0; const Jc = [0, 0, 0], Jd = [0, 0, 0];
      for (let k = act.length - 5; k >= 0; k -= 5) {
        const q = act[k], al = act[k + 1], Ti = act[k + 2], gv = act[k + 3], d = act[k + 4], R = q.r;
        const dCa = R.col * Ti - accC / (1 - al), dDa = valid ? R.cx * Ti - accD / (1 - al) : 0; accC += R.col * al * Ti; accD += R.cx * al * Ti;
        const amu = al * d / R.su, asu = al * d * d / R.su, mux = -f * R.cy / (R.cx * R.cx), muy = f / R.cx, sux = -R.su / R.cx;
        const Cx = dCa * (amu * mux + asu * sux), Cy = dCa * amu * muy, Dx = dDa * (amu * mux + asu * sux) + (valid ? al * Ti : 0), Dy = dDa * amu * muy;
        if (mode === 'map') { const gC = 2 * eC, gD = 2 * p.wd * eD; R.gc += gC * al * Ti * R.col * (1 - R.col); R.go += (gC * dCa + gD * dDa) * gv * R.o * (1 - R.o); R.gs += (gC * dCa + gD * dDa) * asu * R.su; R.gx += gC * Cx + gD * Dx; R.gy += gC * Cy + gD * Dy; }
        else { Jc[0] += -c * Cx + s * Cy; Jc[1] += -s * Cx - c * Cy; Jc[2] += R.cy * Cx - R.cx * Cy; Jd[0] += -c * Dx + s * Dy; Jd[1] += -s * Dx - c * Dy; Jd[2] += R.cy * Dx - R.cx * Dy; }
      }
      if (mode === 'track') for (let a = 0; a < 3; a++) { Jtr[a] += Jc[a] * eC + p.wd * Jd[a] * eD; for (let b = 0; b < 3; b++) JtJ[a][b] += Jc[a] * Jc[b] + p.wd * Jd[a] * Jd[b]; }
    }
    return { C, Dp, A, mse: cnt ? se / cnt : 0, list, JtJ, Jtr };
  },
  map(e) { const p = e.p, views = [e.cur]; if (e.kfs.length > 1) views.push(e.kfs[e.r.int(e.kfs.length)]);
    for (const V of views) { const r = this.render(e, V.P, V, 'map'), c = cos(V.P.th), s = sin(V.P.th); for (const q of r.list) { const R = q.r; if (!R.gc && !R.go && !R.gs && !R.gx && !R.gy) continue; adamG(q, [R.gx * c - R.gy * s, R.gx * s + R.gy * c, R.gs, R.go, R.gc], [0.001, 0.001, 0.02, 0.05, 0.05].map(x => x * p.lr)); } } },
  densify(e, fr) { const p = e.p, n = p.npx, f = e.f, P = fr.P, r = this.render(e, P);
    for (let u = 0; u < n; u++) { const Dm = fr.Dm[u]; if (!(Dm > 0)) continue; const front = r.A[u] > 0.3 && r.Dp[u] / r.A[u] - Dm > 0.2; if (r.A[u] >= p.dens && !front) continue; if (e.G.length >= 3000) break;
      const z = Dm - 0.02, [x, y] = H.tf(P, z, z * (u + 0.5 - n / 2) / f), I = H.clamp(fr.I[u], 0.03, 0.97); e.G.push({ x, y, s: log(max(0.01, 1.1 * Dm / f)), o: 1, c: log(I / (1 - I)) }); e.added++; } },
  prune(e) { const p = e.p, w = e.w, n0 = e.G.length; e.G = e.G.filter(q => sig(q.o) >= p.prune && exp(q.s) < 0.25 && q.x > -0.05 && q.y > -0.05 && q.x < w.w + 0.05 && q.y < w.h + 0.05); e.pruned += n0 - e.G.length; },
  track(e, fr, pred) { const p = e.p, W = [60, 60, 200]; let P = { ...pred };
    for (let it = 0; it < p.tits; it++) { const r = this.render(e, P, fr, 'track'), d = [P.x - pred.x, P.y - pred.y, H.wrap(P.th - pred.th)], A = r.JtJ.map((row, i) => row.map((x, j) => x + (i === j ? W[i] + 1e-3 * x : 0))), b = r.Jtr.map((x, i) => x + W[i] * d[i]), dx = L.mv(L.inv(A), b); P = { x: P.x - dx[0], y: P.y - dx[1], th: H.wrap(P.th - dx[2]) }; }
    return P; },
  step(e) {
    const p = e.p, u = e.sim.step(), uo = e.sim.odo(u, ODO(p.an)), t0 = performance.now();
    e.odo = H.motion(e.odo, uo.v, uo.w, uo.dt); const pred = H.motion(e.est, uo.v, uo.w, uo.dt), fr = this.frame(e, e.sim.p);
    e.est = p.track === 'gt' ? { ...e.sim.p } : p.track === 'odom' ? pred : this.track(e, fr, pred);
    e.cur = { P: { ...e.est }, ...fr }; if (e.t % 2 === 0) this.densify(e, e.cur);
    for (let k = 0; k < p.its; k++) this.map(e);
    if (e.t % 8 === 0) { e.kfs.push(e.cur); if (e.kfs.length > 60) e.kfs.splice(e.r.int(e.kfs.length - 1), 1); }
    if (e.t % 5 === 0) this.prune(e);
    e.rend = this.render(e, e.est, fr); e.psnr.push(-10 * log10(max(e.rend.mse, 1e-6))); e.cnt.push(e.G.length); e.ms = 0.9 * e.ms + 0.1 * (performance.now() - t0);
    const s = e.sim.p; e.err.push(hypot(e.est.x - s.x, e.est.y - s.y), abs(H.wrap(e.est.th - s.th)) / D);
    if (e.t % 3 === 0) { e.path.push({ ...e.est }); e.opath.push({ ...e.odo }); if (e.path.length > 1500) { e.path.shift(); e.opath.shift(); } }
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.36), w = e.w, v = e.v = H.view(m, -0.1, -0.1, w.w + 0.1, w.h + 0.1), c = g.ctx;
    c.fillStyle = '#34373c'; c.fillRect(v.X(0), v.Y(0), w.w * v.s, w.h * v.s);
    c.save(); for (const q of e.G) { const k = 255 * sig(q.c) | 0; c.fillStyle = `rgba(${k},${k},${k},${(0.9 * sig(q.o)).toFixed(3)})`; c.beginPath(); c.arc(v.X(q.x), v.Y(q.y), max(1.2, 1.6 * exp(q.s) * v.s), 0, TAU); c.fill(); } c.restore();
    c.save(); c.strokeStyle = 'rgba(255,255,255,0.16)'; c.lineWidth = 1; c.beginPath(); for (const sg of w.segs) { c.moveTo(v.X(sg.x1), v.Y(sg.y1)); c.lineTo(v.X(sg.x2), v.Y(sg.y2)); } c.stroke(); c.restore();
    H.fov(g, v, e.est, p.fov * D, 1.2, 'blue'); H.dPath(g, v, e.sim.traj.slice(-900), 'rgba(255,255,255,0.45)', 1.2); if (p.track === 'render') H.dPath(g, v, e.opath, g.c.a('blue', 0.8), 1.2, [4, 3]); H.dPath(g, v, e.path, g.c.acc, 2);
    H.dRobot(g, v, e.sim.p, '#ffffff', 0.12); H.dRobot(g, v, e.est, g.c.acc, 0.1, { fill: 'transparent' });
    const rr = H.rows(s, 3), b = H.box(g, rr[0], 'Camera (top) and rendering (bottom)'), hh = max(8, (b.h - 26) / 2);
    H.strip(g, { x: b.x, y: b.y + 2, w: b.w, h: hh }, e.cur.I); if (e.rend) H.strip(g, { x: b.x, y: b.y + hh + 8, w: b.w, h: hh }, e.rend.C);
    H.plot(g, rr[1], [{ d: e.psnr.d, c: 'teal' }], { title: 'Rendered vs camera image (PSNR, dB)' }); H.plot(g, rr[2], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Tracking error (cm)', lo: 0 });
  },
  stats(e) { return [['Gaussians', e.G.length.toLocaleString()], ['Added / pruned', `${e.added} / ${e.pruned}`], ['PSNR', (e.psnr.d.at(-1) ?? 0).toFixed(1) + ' dB'], ['Tracking error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(1) + ' cm'], ['Time per frame', e.ms.toFixed(1) + ' ms']]; },
  leg: e => [['ink', 'Gaussians: grey level = colour, fade = opacity', 's'], ['acc', 'Estimated path'], ...(e && e.p.track === 'render' ? [['blue', 'Odometry alone', 'd']] : []), ['blue', 'Camera field of view']],
});

/* =============== learned visual odometry: a small network trained on another maze =============== */
const kabsch = (S, Tg, w) => { let sw = 0, ms = [0, 0], mt = [0, 0]; for (let i = 0; i < S.length; i++) { sw += w[i]; ms[0] += w[i] * S[i][0]; ms[1] += w[i] * S[i][1]; mt[0] += w[i] * Tg[i][0]; mt[1] += w[i] * Tg[i][1]; } if (sw < 1e-9) return null; ms = ms.map(x => x / sw); mt = mt.map(x => x / sw);
  let a = 0, b = 0, va = 0, vb = 0; for (let i = 0; i < S.length; i++) { const s0 = S[i][0] - ms[0], s1 = S[i][1] - ms[1], t0 = Tg[i][0] - mt[0], t1 = Tg[i][1] - mt[1]; a += w[i] * (s0 * t0 + s1 * t1); b += w[i] * (s0 * t1 - s1 * t0); va += w[i] * (s0 * s0 + s1 * s1); vb += w[i] * (t0 * t0 + t1 * t1); }
  const th = atan2(b, a), c = cos(th), sn = sin(th); return { th, c, sn, s: va > 1e-12 ? hypot(a, b) / va : 1, ss: va > 1e-12 ? sqrt(vb / va) : 1, ms, mt }; };
H.kabsch = kabsch;
H.eng('learnedvo', {
  sim: true, P: { cols: 7, rows: 5, braid: 0.4, mode: 'deepvo', data: 3000, nm: 3, hid: 32, shift: 'none', budget: 6000, tb: 12, gap: 1, speed: 0.6 },
  init(e) {
    const p = e.p, r = e.r; e.n = 24; e.fov = 100 * D;
    if (p.shift === 'cell') e.w = new H.World(e.seed, { cols: 5, rows: 4, braid: p.braid, cell: 1.4 });
    if (p.shift === 'cell' || p.shift === 'speed') e.sim = new H.Sim(e.w, e.seed, { speed: p.shift === 'speed' ? 1.0 : p.speed });
    const rn = H.rng(e.seed + 77); e.X = []; e.Y = []; e.sc = [0.06 * p.gap, 0.02 * p.gap, 0.2 * p.gap];
    for (let mz = 0; mz < p.nm; mz++) { const tw = new H.World(e.seed + 1000 + 17 * mz, { cols: 7, rows: 5, braid: 0.4 }), ts = new H.Sim(tw, e.seed + 1000 + 17 * mz, { speed: 0.6 }), want = (mz + 1) * p.data / p.nm; let prev = null;
      for (let k = 0; e.X.length < want && k < p.data * p.gap * 3; k++) { ts.step(); if (k % p.gap) continue; const f = this.feat(e, tw, ts.p, 0.01, rn); if (prev) { const d = H.rel(prev.P, ts.p); e.X.push(this.inp(prev.f, f)); e.Y.push([d.x / e.sc[0], d.y / e.sc[1], d.th / e.sc[2]]); } prev = { f, P: { ...ts.p } }; } }
    e.net = new MLP([2 * e.n, p.hid, p.hid, 3], H.rng(e.seed + 9), 'tanh'); e.upd = 0; e.tl = H.series(); e.vl = H.series(); e.tle = 0; e.vle = 0;
    for (let k = 0; k < 200; k++) this.train(e);
    e.est = { ...e.sim.p }; e.path = [{ ...e.est }]; e.err = H.err(); e.prev = null; e.dist = 0; e.rot = 0;
  },
  feat(e, w, P, nz, r) { const c = H.cam(w, P, { n: e.n, fov: e.fov, maxR: 10 }), f = new Float64Array(e.n); for (let u = 0; u < e.n; u++) f[u] = 0.7 * log(max(0.05, (c.D[u] || 10) * (1 + r.n(nz)))); return f; },
  inp(a, b) { const x = new Float64Array(2 * a.length); for (let i = 0; i < a.length; i++) { x[i] = a[i]; x[a.length + i] = 4 * (b[i] - a[i]); } return x; },
  train(e) { const B = 32; let Ls = 0; for (let k = 0; k < B; k++) { const i = e.r.int(e.X.length), c = e.net.f(e.X[i]), y = c.y, t = e.Y[i], d = [y[0] - t[0], y[1] - t[1], y[2] - t[2]]; Ls += d[0] * d[0] + d[1] * d[1] + d[2] * d[2]; e.net.b(c, d.map(x => 2 * x)); }
    e.net.step(0.003, B); e.upd++; e.tle = e.upd < 5 ? Ls / B : 0.97 * e.tle + 0.03 * Ls / B; },
  pts(e, P) { const c = H.cam(e.w, P, { n: 64, fov: e.fov, maxR: 10 }), f = (64 / 2) / Math.tan(e.fov / 2), o = []; for (let u = 0; u < 64; u++) { const d = c.D[u]; if (d > 0) { const z = d * (1 + e.r.n(e.p.shift === 'noise' ? 0.06 : 0.01)); o.push([z, z * (u + 0.5 - 32) / f]); } } return o; },
  icp(e, src, tgt, T0) { // point-to-line ICP (normals from neighbouring pixels of the previous frame)
    let T = { ...T0 }; const N = tgt.map((q, j) => { const nb = tgt.slice(max(0, j - 2), j + 3).filter(a => hypot(a[0] - q[0], a[1] - q[1]) < 0.5); if (nb.length < 3) return null; let mx = 0, my = 0; for (const a of nb) { mx += a[0]; my += a[1]; } mx /= nb.length; my /= nb.length; let sxx = 0, sxy = 0, syy = 0; for (const a of nb) { sxx += (a[0] - mx) ** 2; sxy += (a[0] - mx) * (a[1] - my); syy += (a[1] - my) ** 2; } const an = 0.5 * atan2(2 * sxy, sxx - syy), l2 = 0.5 * (sxx + syy) - sqrt(0.25 * (sxx - syy) ** 2 + sxy * sxy); return l2 / nb.length < 4e-4 ? [-sin(an), cos(an), 1 / max(1, q[0] * q[0])] : null; });
    for (let it = 0; it < 12; it++) { const gate = max(0.12, 0.5 * (1 - it / 6)), A = [[1e-6, 0, 0], [0, 1e-6, 0], [0, 0, 1e-6]], b = [0, 0, 0]; let n = 0;
      for (const q of src) { const [x, y] = H.tf(T, q[0], q[1]); let best = 1e9, bj = -1; for (let j = 0; j < tgt.length; j++) { const d = (tgt[j][0] - x) ** 2 + (tgt[j][1] - y) ** 2; if (d < best) { best = d; bj = j; } } const nn = N[bj]; if (best > gate * gate || !nn) continue;
        const r = nn[0] * (x - tgt[bj][0]) + nn[1] * (y - tgt[bj][1]), J = [nn[0], nn[1], -nn[0] * y + nn[1] * x], w = nn[2] * (abs(r) < 0.05 ? 1 : 0.05 / abs(r)); n++; for (let u = 0; u < 3; u++) { b[u] += w * J[u] * r; for (let v = 0; v < 3; v++) A[u][v] += w * J[u] * J[v]; } }
      if (n < 6) break; const d = L.mv(L.inv(A), b); T = H.oplus({ x: -d[0], y: -d[1], th: -d[2] }, T); if (hypot(d[0], d[1]) < 1e-5 && abs(d[2]) < 1e-6) break; }
    return T; },
  step(e) {
    const p = e.p, u = e.sim.step(); e.dist += abs(u.v) * u.dt;
    for (let k = 0; k < p.tb && e.upd < p.budget; k++) this.train(e);
    if (e.t % p.gap) return;
    const P = { ...e.sim.p }, f = this.feat(e, e.w, P, p.shift === 'noise' ? 0.06 : 0.01, e.r), pts = p.mode === 'deepvo' ? null : this.pts(e, P);
    if (e.prev) {
      const Dt = H.rel(e.prev.P, P); let d = { x: 0, y: 0, th: 0 };
      if (p.mode !== 'geo') { const y = e.net.f(this.inp(e.prev.f, f)).y, t = [Dt.x / e.sc[0], Dt.y / e.sc[1], Dt.th / e.sc[2]], l = (y[0] - t[0]) ** 2 + (y[1] - t[1]) ** 2 + (y[2] - t[2]) ** 2; e.vle = e.vle ? 0.95 * e.vle + 0.05 * l : l; d = { x: y[0] * e.sc[0], y: y[1] * e.sc[1], th: y[2] * e.sc[2] }; }
      if (p.mode !== 'deepvo') d = this.icp(e, pts, e.prev.pts, p.mode === 'hybrid' ? d : { x: 0, y: 0, th: 0 });
      e.fe = e.fe || []; e.fe.push([hypot(d.x - Dt.x, d.y - Dt.y), abs(H.wrap(d.th - Dt.th)), abs(Dt.th), hypot(Dt.x, Dt.y)]); if (e.fe.length > 3000) e.fe.shift(); e.est = H.oplus(e.est, d); e.path.push({ ...e.est }); if (e.path.length > 1500) e.path.shift();
    }
    e.prev = { f, P, pts }; e.tl.push(e.tle); if (p.mode !== 'geo' && e.vle) e.vl.push(e.vle); e.err.push(hypot(e.est.x - P.x, e.est.y - P.y), abs(H.wrap(e.est.th - P.th)) / D);
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), w = e.w, v = e.v = H.view(m, -0.5, -0.5, w.w + 0.5, w.h + 0.5), c = g.ctx;
    H.dMaze(g, v, w, { a: 0.5 }); c.save(); c.beginPath(); c.rect(m.x, m.y, m.w, m.h); c.clip(); H.dPath(g, v, e.sim.traj.slice(-900), g.c.a('ink', 0.45), 1.4); H.dPath(g, v, e.path, g.c.acc, 2); H.dRobot(g, v, e.sim.p, g.c.ink, 0.13); H.dRobot(g, v, e.est, g.c.acc, 0.1, { fill: 'transparent' }); c.restore();
    const rr = H.rows(s, 2); H.plot(g, rr[0], [{ d: e.tl.d, c: 'blue', l: 'training maze' }, ...(p.mode === 'geo' ? [] : [{ d: e.vl.d, c: 'acc', l: 'this maze' }])], { title: 'Network loss (motion error²)', lo: 0, lab: true });
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0 });
  },
  stats(e) { const er = e.err.e.d.at(-1) ?? 0; return [['Training updates', `${e.upd.toLocaleString()} / ${e.p.budget.toLocaleString()}`], ['Loss: training maze', e.tle.toFixed(3)], ['Loss: this maze', e.p.mode === 'geo' ? '–' : e.vle.toFixed(3)], ['Position error', er < 1 ? (er * 100).toFixed(0) + ' cm' : er.toFixed(2) + ' m'], ['Error / distance', e.dist > 1 ? (100 * er / e.dist).toFixed(1) + '%' : '–']]; },
  leg: [['ink', 'True path'], ['acc', 'Odometry estimate']],
});

/* =============== pointmap networks (DUSt3R / MASt3R-SLAM): simulated network, real alignment =============== */
H.eng('dust3r', {
  sim: true, P: { cols: 6, rows: 4, braid: 0.4, npx: 48, fov: 90, noise: 0.03, out: 0.05, conf: true, cthr: 1.5, scale: 'sim', kfd: 0.6, speed: 0.5 },
  init(e) { const p = e.p; e.f = (p.npx / 2) / Math.tan(p.fov * D / 2); e.K = []; e.est = { ...e.sim.p }; e.path = [{ ...e.est }]; e.err = H.err(); e.scl = H.series(); e.dist = 0; e.edist = 0; e.pair = null; e.nout = 0; e.used = 0;
    const P = { ...e.sim.p }, X = this.pts(e, P), W = X.map(q => q ? H.tf(P, q[0] * (1 + e.r.n(p.noise)), q[1] * (1 + e.r.n(p.noise))) : null); e.K.push({ Pt: P, Pe: { ...P }, W, c: X.map(q => q ? 2 : 0) }); },
  pts(e, P) { const p = e.p, c = H.cam(e.w, P, { n: p.npx, fov: p.fov * D, maxR: 8 }), o = []; for (let u = 0; u < p.npx; u++) { const d = c.D[u]; o.push(d > 0 ? [d, d * (u + 0.5 - p.npx / 2) / e.f] : null); } return o; },
  net(e, A, B) { // simulated network output for the pair (A, B): pointmaps of A and of B, both in A's camera frame, at one arbitrary scale, with confidences
    const p = e.p, r = e.r, s = exp(r.n(0.15)), T = H.rel(A, B), o = [[], []], cf = [[], []], bad = [[], []];
    [this.pts(e, A), this.pts(e, B)].forEach((X, k) => X.forEach(q => { if (!q) { o[k].push(null); cf[k].push(0); bad[k].push(false); return; }
      let [x, y] = q; const d = hypot(x, y), out = r() < p.out;
      if (out) { const m = 0.4 + 1.2 * r(); x *= m; y *= m; } else { const nr = r.n(p.noise * d), nl = r.n(p.noise * 0.3 * d); x += nr * q[0] / d - nl * q[1] / d; y += nr * q[1] / d + nl * q[0] / d; }
      let c = (1 + 3 * exp(-d / 2.5)) * (0.75 + 0.5 * r()); if (out && r() < 0.8) c *= 0.3;
      if (k === 1) [x, y] = H.tf(T, x, y); o[k].push([x * s, y * s]); cf[k].push(c); bad[k].push(out); }));
    return { XA: o[0], XB: o[1], cA: cf[0], cB: cf[1], bA: bad[0], bB: bad[1], s };
  },
  align(A, B, W, sim) { // weighted Sim(2) / SE(2) Procrustes with Huber reweighting
    let w = W.slice(), R = null;
    for (let it = 0; it < 4; it++) {
      const k = kabsch(A, B, w); if (!k) break; const s = sim ? k.ss : 1, tx = k.mt[0] - s * (k.c * k.ms[0] - k.sn * k.ms[1]), ty = k.mt[1] - s * (k.sn * k.ms[0] + k.c * k.ms[1]); R = { s, th: k.th, tx, ty };
      const res = A.map((a, i) => hypot(s * (k.c * a[0] - k.sn * a[1]) + tx - B[i][0], s * (k.sn * a[0] + k.c * a[1]) + ty - B[i][1])), nz = res.filter((x, i) => W[i] > 0).sort((a, b) => a - b), hk = max(0.03, 1.5 * (nz[floor(nz.length / 2)] || 0.05));
      w = W.map((w0, i) => w0 * (res[i] <= hk ? 1 : hk / res[i]));
    }
    return R || { s: 1, th: 0, tx: 0, ty: 0 };
  },
  step(e) {
    const p = e.p, u = e.sim.step(); e.dist += abs(u.v) * u.dt; if (e.t % 2) return;
    const K = e.K.at(-1), C = { ...e.sim.p }, n1 = this.net(e, K.Pt, C), n2 = this.net(e, C, K.Pt), wt = (a, b) => p.conf ? (a >= p.cthr && b >= p.cthr ? a * b : 0) : 1, few = (c, w) => { // too few confident points: fall back on the 12 most confident ones instead of losing track
      if (!p.conf || w.filter(x => x > 0).length >= 12) return false; c.map((x, i) => [x, i]).sort((x, y) => y[0] - x[0]).slice(0, 12).forEach(([x, i]) => { w[i] = x; }); return true; };
    const a1 = [], b1 = [], w1 = [], c1 = [], a2 = [], b2 = [], w2 = [], c2 = []; let nu = 0, no = 0;
    for (let i = 0; i < p.npx; i++) { if (n2.XA[i] && n1.XB[i]) { const ww = wt(n2.cA[i], n1.cB[i]); a1.push(n2.XA[i]); b1.push(n1.XB[i]); w1.push(ww); c1.push(n2.cA[i] * n1.cB[i]); if (ww > 0) { nu++; if (n2.bA[i] || n1.bB[i]) no++; } } if (n1.XA[i] && K.W[i]) { a2.push(n1.XA[i]); b2.push(K.W[i]); w2.push(wt(n1.cA[i], K.c[i])); c2.push(n1.cA[i] * K.c[i]); } }
    const f1 = few(c1, w1), f2 = few(c2, w2); e.weak = f1 || f2;
    e.used = nu; e.nout = no;
    const Ta = this.align(a1, b1, w1, p.scale === 'sim'), Tb = this.align(a2, b2, w2, p.scale === 'sim'), cb = cos(Tb.th), sb = sin(Tb.th), toW = q => [Tb.s * (cb * q[0] - sb * q[1]) + Tb.tx, Tb.s * (sb * q[0] + cb * q[1]) + Tb.ty];
    const prev = e.est, [X, Y] = toW([Ta.tx, Ta.ty]); e.est = { x: X, y: Y, th: H.wrap(Tb.th + Ta.th) }; e.edist += hypot(e.est.x - prev.x, e.est.y - prev.y);
    for (let i = 0; i < p.npx; i++) { const q = n1.XA[i]; if (!q || !K.W[i]) continue; const c = n1.cA[i]; if (p.conf && c < p.cthr) continue; const wq = toW(q), ck = K.c[i]; K.W[i] = [(ck * K.W[i][0] + c * wq[0]) / (ck + c), (ck * K.W[i][1] + c * wq[1]) / (ck + c)]; K.c[i] = min(ck + c, 40); }
    e.pair = { n1, K };
    if (hypot(C.x - K.Pt.x, C.y - K.Pt.y) > p.kfd || abs(H.wrap(C.th - K.Pt.th)) > 35 * D) { e.K.push({ Pt: C, Pe: { ...e.est }, W: n1.XB.map(q => q ? toW(q) : null), c: n1.cB.slice() }); if (e.K.length > 400) e.K.shift(); }
    e.path.push({ ...e.est }); if (e.path.length > 1500) e.path.shift();
    e.err.push(hypot(e.est.x - C.x, e.est.y - C.y), abs(H.wrap(e.est.th - C.th)) / D); if (e.dist > 0.5) e.scl.push(e.edist / e.dist);
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), w = e.w, v = e.v = H.view(m, -0.4, -0.4, w.w + 0.4, w.h + 0.4), c = g.ctx;
    H.dMaze(g, v, w, { a: 0.18 }); c.save(); c.beginPath(); c.rect(m.x, m.y, m.w, m.h); c.clip();
    for (const K of e.K) for (let i = 0; i < K.W.length; i++) { const q = K.W[i]; if (!q) continue; const cf = K.c[i]; c.fillStyle = cf >= p.cthr ? g.c.a('blue', min(0.8, 0.15 + cf / 12)) : g.c.a('red', 0.35); c.fillRect(v.X(q[0]) - 1.3, v.Y(q[1]) - 1.3, 2.6, 2.6); }
    for (const K of e.K) H.dRobot(g, v, K.Pe, g.c.a('plum', 0.6), 0.06, { fill: 'transparent' });
    H.dPath(g, v, e.sim.traj.slice(-900), g.c.a('ink', 0.45), 1.3); H.dPath(g, v, e.path, g.c.acc, 2); H.dRobot(g, v, e.sim.p, g.c.ink, 0.12); H.dRobot(g, v, e.est, g.c.acc, 0.1, { fill: 'transparent' }); c.restore();
    const rr = H.rows(s, 3), b = H.box(g, rr[0], 'Pointmaps for the current pair');
    if (e.pair) { const { n1 } = e.pair, all = n1.XA.concat(n1.XB).filter(Boolean); let mx = 1; for (const q of all) mx = max(mx, abs(q[0]), abs(q[1]) * 1.3); const sc = min(b.w / (mx * 1.1), b.h / mx), ox = b.x + 6, oy = b.y + b.h / 2;
      const P = (X, cf, col) => X.forEach((q, i) => { if (!q) return; const ok = !p.conf || cf[i] >= p.cthr; c.fillStyle = ok ? g.c.a(col, 0.85) : g.c.a('red', 0.3); c.fillRect(ox + q[0] * sc - 1.5, oy - q[1] * sc - 1.5, 3, 3); });
      P(n1.XA, n1.cA, 'blue'); P(n1.XB, n1.cB, 'acc'); c.fillStyle = g.c.ink; c.beginPath(); c.moveTo(ox, oy); c.lineTo(ox - 6, oy - 5); c.lineTo(ox - 6, oy + 5); c.fill(); }
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0 }); H.plot(g, rr[2], [{ d: e.scl.d, c: 'plum' }, { d: e.scl.d.map(() => 1), c: 'mut', dash: [4, 4] }], { title: 'Estimated ÷ true distance travelled (scale)', lo: 0.5, hi: 1.5 });
  },
  stats(e) { const er = e.err.e.d.at(-1) ?? 0; return [['Keyframes', e.K.length], ['Pixels used', e.used + (e.weak ? ' (too few: best 12)' : '')], ['Outliers among them', e.nout], ['Position error', er < 1 ? (er * 100).toFixed(0) + ' cm' : er.toFixed(2) + ' m'], ['Scale', (e.scl.d.at(-1) ?? 1).toFixed(3)]]; },
  leg: [['blue', 'Fused keyframe points (confident)', 's'], ['red', 'Low confidence', 's'], ['acc', 'Estimated path; current frame’s pointmap'], ['plum', 'Keyframes'], ['ink', 'True path']],
});
})();
