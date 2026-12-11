/* eng-fusion.js: sensor fusion and unusual sensors (robot_localization, IMU preintegration, radar, event camera) */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot, round } = Math, TAU = 2 * PI, D = PI / 180, L = H.L;
const inv = p => { const c = cos(p.th), s = sin(p.th); return { x: -c * p.x - s * p.y, y: s * p.x - c * p.y, th: -p.th }; };
const diag = a => { const M = L.z(a.length); a.forEach((x, i) => M[i][i] = x); return M; };
const grid = (g, v, x0, y0, x1, y1) => { const c = g.ctx; c.save(); c.strokeStyle = g.c.faint; c.lineWidth = 1; c.beginPath(); for (let i = ceil(x0); i <= x1; i++) { c.moveTo(v.X(i), v.Y(y0)); c.lineTo(v.X(i), v.Y(y1)); } for (let j = ceil(y0); j <= y1; j++) { c.moveTo(v.X(x0), v.Y(j)); c.lineTo(v.X(x1), v.Y(j)); } c.stroke(); c.restore(); };
const frame = (g, v, P, col, lab, len = 0.9) => { const X = v.X(P.x), Y = v.Y(P.y), l = len * v.s; H.arrow(g, X, Y, X + l * cos(P.th), Y + l * sin(P.th), col, 1.8, 7); H.arrow(g, X, Y, X - l * sin(P.th), Y + l * cos(P.th), col, 1.8, 7); H.text(g, lab, X - 6, Y - 6, { sz: 12.5, col, w: 650, al: 'right' }); };
const cross = (g, X, Y, r, col) => { const c = g.ctx; c.save(); c.strokeStyle = col; c.lineWidth = 2; c.beginPath(); c.moveTo(X - r, Y - r); c.lineTo(X + r, Y + r); c.moveTo(X - r, Y + r); c.lineTo(X + r, Y - r); c.stroke(); c.restore(); };
const cholL = A => { const n = A.length, Lc = L.z(n); for (let j = 0; j < n; j++) { let s = A[j][j]; for (let k = 0; k < j; k++) s -= Lc[j][k] ** 2; const d = sqrt(max(s, 1e-12)); Lc[j][j] = d; for (let i = j + 1; i < n; i++) { let t = A[i][j]; for (let k = 0; k < j; k++) t -= Lc[i][k] * Lc[j][k]; Lc[i][j] = t / d; } } return Lc; };

/* ================= robot_localization: two EKFs (odom and map frames) ================= */
// state [x, y, heading, forward speed, yaw rate]; constant-velocity model as in robot_localization's two_d_mode
const ekfPred = (f, dt, Q) => {
  const [x, y, th, v, w] = f.x, c = cos(th), s = sin(th); f.x = [x + v * c * dt, y + v * s * dt, H.wrap(th + w * dt), v, w];
  const F = L.eye(5); F[0][2] = -v * s * dt; F[0][3] = c * dt; F[1][2] = v * c * dt; F[1][3] = s * dt; F[2][4] = dt;
  f.P = L.sym(L.add(L.mul(L.mul(F, f.P), L.T(F)), Q));
};
const ekfUpd = (f, z, Hm, R, gate = Infinity) => { // Mahalanobis gate in standard deviations, like the *_rejection_threshold parameters
  const m = z.length, nu = z.map((zi, i) => { let d = zi; for (let k = 0; k < 5; k++) d -= Hm[i][k] * f.x[k]; return d; });
  const PHt = L.mul(f.P, L.T(Hm)), S = L.add(L.mul(Hm, PHt), R), Si = L.inv(S); let d2 = 0; for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) d2 += nu[i] * Si[i][j] * nu[j];
  if (d2 > gate * gate) return false;
  const K = L.mul(PHt, Si), dx = L.mv(K, nu); for (let k = 0; k < 5; k++) f.x[k] += dx[k]; f.x[2] = H.wrap(f.x[2]);
  f.P = L.sym(L.mul(L.sub(L.eye(5), L.mul(K, Hm)), f.P)); return true;
};
H.eng('rloc', {
  P: { grate: 1, gsd: 0.8, gout: 0.05, rej: 5, imu: true, gb: 0.2, ws: 2, q: 1 },
  truth(t) { const a = 0.07, A = 8, B = 5, vx = A * a * cos(a * t), vy = 2 * B * a * cos(2 * a * t), ax = -A * a * a * sin(a * t), ay = -4 * B * a * a * sin(2 * a * t), v = hypot(vx, vy); return { x: A * sin(a * t), y: B * sin(2 * a * t), th: atan2(vy, vx), v, w: (vx * ay - vy * ax) / (v * v) }; },
  init(e) {
    const p = e.p, r = e.r, s = this.truth(0); e.s = s; e.bg = p.gb * D * (r() < 0.5 ? -1 : 1);
    e.Lf = { x: [0, 0, 0, s.v, s.w], P: diag([1e-6, 1e-6, 1e-6, 0.01, 0.01]) }; // odom frame starts where the robot starts
    e.Gf = { x: [s.x + r.n(0.5), s.y + r.n(0.5), H.wrap(s.th + r.n(8 * D)), s.v, s.w], P: diag([0.25, 0.25, (8 * D) ** 2, 0.01, 0.01]) };
    e.start = { x: s.x, y: s.y, th: s.th }; e.m2o = { ...e.start }; e.out = 0;
    e.tr = []; e.gp = []; e.lp = []; e.fx = []; e.err = H.err(); e.errL = H.series(); e.jG = H.series(); e.jL = H.series(); e.nrej = 0; e.ngps = 0; e.nbad = 0; e.badok = 0;
  },
  step(e) {
    const p = e.p, r = e.r, dt = 0.1, s0 = e.s, s = e.s = this.truth((e.t + 1) * dt);
    e.bg += r.n(0.002 * D);
    const vm = s.v * (1 + p.ws / 100) + r.n(0.02), wm = s.w * (1 + p.ws / 100) + r.n(0.05), gm = s.w + e.bg + r.n(0.3 * D);
    const Q = diag([4e-4, 4e-4, 1e-4, 0.04, 0.04].map(x => x * p.q * dt)), Hw = [[0, 0, 0, 1, 0], [0, 0, 0, 0, 1]], Rw = diag([0.02 ** 2, 0.05 ** 2]);
    const Gp0 = { x: e.Gf.x[0], y: e.Gf.x[1] }, Lp0 = H.oplus(e.start, { x: e.Lf.x[0], y: e.Lf.x[1], th: e.Lf.x[2] });
    for (const f of [e.Lf, e.Gf]) { ekfPred(f, dt, Q); ekfUpd(f, [vm, wm], Hw, Rw); if (p.imu) ekfUpd(f, [gm], [[0, 0, 0, 0, 1]], [[(0.3 * D) ** 2]]); }
    if (e.out > 0) e.out--;
    else if ((e.t + 1) % max(1, round(10 / p.grate)) === 0) { // GPS (navsat_transform output) goes to the map-frame filter only
      const bad = r() < p.gout, z = [s.x + r.n(p.gsd) + (bad ? r.n(6) : 0), s.y + r.n(p.gsd) + (bad ? r.n(6) : 0)];
      const ok = ekfUpd(e.Gf, z, [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0]], diag([p.gsd ** 2, p.gsd ** 2]), p.rej >= 20 ? Infinity : p.rej);
      e.ngps++; if (!ok) e.nrej++; if (bad) { e.nbad++; if (ok) e.badok++; } e.fx.push({ x: z[0], y: z[1], t: e.t, ok }); if (e.fx.length > 40) e.fx.shift();
    }
    const Gp = { x: e.Gf.x[0], y: e.Gf.x[1], th: e.Gf.x[2] }, Lo = { x: e.Lf.x[0], y: e.Lf.x[1], th: e.Lf.x[2] }, Lp = H.oplus(e.start, Lo);
    e.m2o = H.oplus(Gp, inv(Lo)); // map -> odom = (map -> base) * (odom -> base)^-1
    e.tr.push({ x: s.x, y: s.y }); e.gp.push(Gp); e.lp.push(Lp); if (e.tr.length > 1300) { e.tr.shift(); e.gp.shift(); e.lp.shift(); }
    e.err.push(hypot(Gp.x - s.x, Gp.y - s.y)); e.errL.push(hypot(Lp.x - s.x, Lp.y - s.y));
    const tdx = s.x - s0.x, tdy = s.y - s0.y; e.jG.push(100 * hypot(Gp.x - Gp0.x - tdx, Gp.y - Gp0.y - tdy)); e.jL.push(100 * hypot(Lp.x - Lp0.x - tdx, Lp.y - Lp0.y - tdy));
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.33), v = H.view(m, -10, -6.6, 10, 6.6), c = g.ctx;
    grid(g, v, -10, -6.6, 10, 6.6); c.save(); c.beginPath(); c.rect(m.x, m.y, m.w, m.h); c.clip();
    H.dPath(g, v, e.tr, g.c.ink, 1.4); H.dPath(g, v, e.lp, g.c.blue, 1.8, [6, 4]); H.dPath(g, v, e.gp, g.c.acc, 2);
    for (const z of e.fx) { const a = 0.3 + 0.7 * max(0, 1 - (e.t - z.t) / 300); if (z.ok) { c.fillStyle = g.c.a('teal', a); c.beginPath(); c.arc(v.X(z.x), v.Y(z.y), 4, 0, TAU); c.fill(); } else cross(g, v.X(z.x), v.Y(z.y), 5, g.c.a('red', a)); }
    frame(g, v, { x: 0, y: 0, th: 0 }, g.c.mut, 'map'); frame(g, v, e.m2o, g.c.plum, 'odom');
    const G = e.Gf; H.dEll(g, v, G.x[0], G.x[1], G.P[0][0], G.P[0][1], G.P[1][1], g.c.acc, 2, g.c.a('acc', 0.12));
    H.dRobot(g, v, e.s, g.c.ink, 0.28); H.dRobot(g, v, { x: G.x[0], y: G.x[1], th: G.x[2] }, g.c.acc, 0.28, { fill: 'transparent', lw: 2.5 }); const lp = e.lp.at(-1); if (lp) H.dRobot(g, v, lp, g.c.blue, 0.24, { fill: 'transparent' });
    c.restore(); if (e.out > 0) H.text(g, `GPS blocked: ${ceil(e.out / 10)} s left`, m.x + 14, m.y + 24, { sz: 14, col: g.c.red, w: 650 });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.errL.d, c: 'blue', l: 'odom EKF' }, { d: e.err.e.d, c: 'acc', l: 'map EKF' }], { title: 'Position error (m)', lo: 0, lab: true });
    H.plot(g, rr[1], [{ d: e.jL.d, c: 'blue', w: 1.4 }, { d: e.jG.d, c: 'acc', w: 1.4 }], { title: 'Jump in each step (cm)', lo: 0 });
  },
  stats(e) { return [['Map EKF error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Odom EKF error', ((e.errL.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['GPS fixes rejected', `${e.nrej} of ${e.ngps}`], ['Bad fixes let through', `${e.badok} of ${e.nbad}`]]; },
  leg: [['ink', 'True path'], ['acc', 'Map-frame EKF (wheels, IMU, GPS)'], ['blue', 'Odom-frame EKF (wheels, IMU)', 'd'], ['teal', 'GPS fixes used', 's'], ['red', 'Fixes rejected by the gate', 's'], ['plum', 'odom frame origin (map → odom)']],
  act: [['Block GPS for 20 s', e => { e.out = 200; }]],
});

/* ================= factor graph fusion with IMU preintegration (sliding window) ================= */
// state per keyframe: [px, py, heading, vx, vy, gyro bias, accel bias x, accel bias y]
const preint = (buf, bg, ba, dt) => { let th = 0, vx = 0, vy = 0, px = 0, py = 0; for (const m of buf) { const ax = m.a[0] - ba[0], ay = m.a[1] - ba[1], c = cos(th), s = sin(th), wx = c * ax - s * ay, wy = s * ax + c * ay; px += vx * dt + 0.5 * wx * dt * dt; py += vy * dt + 0.5 * wy * dt * dt; vx += wx * dt; vy += wy * dt; th += (m.w - bg) * dt; } return [th, vx, vy, px, py]; };
const preCov = (buf, bg, ba, dt, sg, sa, sbg, sba) => { // covariance of [dθ, dv, dp], sample by sample; the bias wander inside the interval is carried along as extra states
  let S = L.z(8), th = 0; const Qn = diag([sg * sg, sa * sa, sa * sa, sbg * sbg, sba * sba, sba * sba]);
  for (const m of buf) { const ax = m.a[0] - ba[0], ay = m.a[1] - ba[1], c = cos(th), s = sin(th), jx = -c * ay - s * ax, jy = -s * ay + c * ax, A = L.eye(8), B = L.z(8, 6), h = 0.5 * dt * dt;
    A[1][0] = jx * dt; A[2][0] = jy * dt; A[3][0] = jx * h; A[4][0] = jy * h; A[3][1] = dt; A[4][2] = dt;
    A[0][5] = -dt; A[1][6] = -c * dt; A[1][7] = s * dt; A[2][6] = -s * dt; A[2][7] = -c * dt; A[3][6] = -c * h; A[3][7] = s * h; A[4][6] = -s * h; A[4][7] = -c * h;
    B[0][0] = dt; B[1][1] = c * dt; B[1][2] = -s * dt; B[2][1] = s * dt; B[2][2] = c * dt; B[3][1] = c * h; B[3][2] = -s * h; B[4][1] = s * h; B[4][2] = c * h; B[5][3] = 1; B[6][4] = 1; B[7][5] = 1;
    S = L.add(L.mul(L.mul(A, S), L.T(A)), L.mul(L.mul(B, Qn), L.T(B))); th += (m.w - bg) * dt; }
  const o = L.z(5); for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) o[i][j] = S[i][j]; return L.sym(o);
};
H.eng('fgo', {
  P: { win: 10, kfdt: 0.5, gevery: 2, gsd: 0.5, an: 0.05, wn: 0.5, bi: 0.3, marg: 'marg', its: 2 },
  truth: t => H.E.eskf.truth(t),
  init(e) {
    const p = e.p, r = e.r, s = this.truth(0), th = atan2(s.v[1], s.v[0]);
    e.bt = { a: [r.n(0.15), r.n(0.15)], g: r.n(1.5) * D }; e.buf = []; e.k = 0; e.S = []; e.F = [];
    const x0 = [s.p[0] + r.n(0.3), s.p[1] + r.n(0.3), H.wrap(th + r.n(3 * D)), s.v[0] + r.n(0.1), s.v[1] + r.n(0.1), 0, 0, 0], st = { x: Float64Array.from(x0), t: 0, k: 0 };
    e.S.push(st); const s0 = [0.3, 0.3, 3 * D, 0.1, 0.1, 3 * D, 0.3, 0.3]; this.addF(e, 'prior', [st], xs => { const x = xs[0]; return x0.map((a, i) => (i === 2 ? H.wrap(x[i] - a) : x[i] - a) / s0[i]); });
    e.ins = { p: [...s.p], v: [...s.v], th }; e.tr = []; e.est = []; e.is = []; e.gz = []; e.err = H.err(); e.errS = H.series(); e.bgS = H.series(); e.bgE = H.series(); e.ms = 0; e.out = { x: x0[0], y: x0[1], th: x0[2] };
  },
  addF(e, type, vars, res, o = {}) { const f = Object.assign({ type, vars, res }, o); e.F.push(f); return f; },
  // current IMU-rate output: newest keyframe state pushed through the samples since then
  cur(e) { const x = e.S.at(-1).x, d = preint(e.buf, x[5], [x[6], x[7]], 0.02), c = cos(x[2]), s = sin(x[2]), T = e.buf.length * 0.02; return { x: x[0] + x[3] * T + c * d[3] - s * d[4], y: x[1] + x[4] * T + s * d[3] + c * d[4], th: H.wrap(x[2] + d[0]) }; },
  keyframe(e) {
    const p = e.p, a = e.S.at(-1), xa = a.x, bg = xa[5], ba = [xa[6], xa[7]], dt = 0.02, n = e.buf.length, T = n * dt, buf = e.buf.slice();
    const D0 = preint(buf, bg, ba, dt), J = [[], [], [], [], []], hs = [1e-4, 1e-3, 1e-3];
    for (let q = 0; q < 3; q++) { const d = preint(buf, bg + (q === 0 ? hs[0] : 0), [ba[0] + (q === 1 ? hs[1] : 0), ba[1] + (q === 2 ? hs[2] : 0)], dt); for (let k = 0; k < 5; k++) J[k][q] = (d[k] - D0[k]) / hs[q]; }
    const Sg = preCov(buf, bg, ba, dt, p.wn * D, p.an, 0.02 * D * p.bi, 0.002 * p.bi), W = L.T(cholL(L.inv(L.add(Sg, L.eye(5, 1e-10)))));
    const c = cos(xa[2]), s = sin(xa[2]), xb = Float64Array.from(xa); xb[0] += xa[3] * T + c * D0[3] - s * D0[4]; xb[1] += xa[4] * T + s * D0[3] + c * D0[4]; xb[2] = H.wrap(xa[2] + D0[0]); xb[3] += c * D0[1] - s * D0[2]; xb[4] += s * D0[1] + c * D0[2];
    const b = { x: xb, t: (e.t + 1) * 0.1, k: ++e.k }; e.S.push(b);
    this.addF(e, 'imu', [a, b], xs => { const [u, w] = xs, db = [u[5] - bg, u[6] - ba[0], u[7] - ba[1]], Dl = D0.map((d, k) => d + J[k][0] * db[0] + J[k][1] * db[1] + J[k][2] * db[2]);
      const cc = cos(u[2]), ss = sin(u[2]), dvx = w[3] - u[3], dvy = w[4] - u[4], dpx = w[0] - u[0] - u[3] * T, dpy = w[1] - u[1] - u[4] * T;
      const rr = [H.wrap(w[2] - u[2] - Dl[0]), cc * dvx + ss * dvy - Dl[1], -ss * dvx + cc * dvy - Dl[2], cc * dpx + ss * dpy - Dl[3], -ss * dpx + cc * dpy - Dl[4]];
      return W.map(row => row[0] * rr[0] + row[1] * rr[1] + row[2] * rr[2] + row[3] * rr[3] + row[4] * rr[4]); });
    const sbg = 0.02 * D * p.bi * sqrt(n) + 1e-5, sba = 0.002 * p.bi * sqrt(n) + 1e-5;
    this.addF(e, 'bias', [a, b], xs => [(xs[1][5] - xs[0][5]) / sbg, (xs[1][6] - xs[0][6]) / sba, (xs[1][7] - xs[0][7]) / sba]);
    if (b.k % max(1, round(p.gevery)) === 0) { const tr = this.truth(b.t), z = [tr.p[0] + e.r.n(p.gsd), tr.p[1] + e.r.n(p.gsd)]; b.gps = z; this.addF(e, 'gps', [b], xs => [(xs[0][0] - z[0]) / p.gsd, (xs[0][1] - z[1]) / p.gsd]); e.gz.push({ x: z[0], y: z[1], t: e.t }); if (e.gz.length > 40) e.gz.shift(); }
    e.buf = [];
    while (e.S.length > max(2, round(p.win))) this.marginalise(e);
    const t0 = performance.now(); this.solve(e, p.its); e.ms = performance.now() - t0;
  },
  build(e, states, facs) { const ns = new H.NLS(), id = new Map(); ns.lam = 1e-4; for (const st of states) id.set(st, ns.add(st.x, false, [2])); for (const f of facs) ns.fac(f.vars.map(v => id.get(v)), f.res); return { ns, id }; },
  solve(e, its) { const { ns, id } = this.build(e, e.S, e.F); ns.solve(its, false); for (const st of e.S) st.x.set(ns.v[id.get(st)].x); },
  marginalise(e) { // remove the oldest state; keep what its factors said about the next state as a Gaussian prior (Schur complement)
    const m = e.S[0], n = e.S[1], fm = e.F.filter(f => f.vars.includes(m));
    e.F = e.F.filter(f => !f.vars.includes(m)); e.S.shift();
    const x0 = Float64Array.from(n.x);
    if (e.p.marg === 'marg') {
      const { ns } = this.build(e, [m, n], fm); ns.index(); const { A, b } = ns.lin(), N = 8, Amm = L.z(N), Amn = L.z(N), Ann = L.z(N);
      for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) { Amm[i][j] = A[i * 16 + j] + (i === j ? 1e-9 : 0); Amn[i][j] = A[i * 16 + N + j]; Ann[i][j] = A[(N + i) * 16 + N + j]; }
      const Mi = L.inv(Amm), K = L.mul(L.T(Amn), Mi), Hn = L.sym(L.sub(Ann, L.mul(K, Amn))), bm = [...b.slice(0, N)], bn = b.slice(N).map((x, i) => x - K[i].reduce((s2, k, j) => s2 + k * bm[j], 0));
      for (let i = 0; i < N; i++) Hn[i][i] += 1e-9; const Lc = cholL(Hn), Li = L.inv(Lc), off = L.mv(Li, bn), Lt = L.T(Lc);
      this.addF(e, 'marg', [n], xs => { const d = Array.from(xs[0], (x, i) => i === 2 ? H.wrap(x - x0[i]) : x - x0[i]); return Lt.map((row, i) => row.reduce((s2, a, j) => s2 + a * d[j], off[i])); });
    } else { const s0 = [1, 1, 10 * D, 0.5, 0.5, 2 * D, 0.5, 0.5]; this.addF(e, 'weak', [n], xs => Array.from(xs[0], (x, i) => (i === 2 ? H.wrap(x - x0[i]) : x - x0[i]) / s0[i])); }
    e.est.push({ x: m.x[0], y: m.x[1] }); if (e.est.length > 600) e.est.shift();
  },
  step(e) {
    const p = e.p, r = e.r, dt = 0.02;
    for (let k = 0; k < 5; k++) {
      const t = (e.t * 5 + k) * dt, s = this.truth(t), th = atan2(s.v[1], s.v[0]), s2 = this.truth(t + dt), om = H.wrap(atan2(s2.v[1], s2.v[0]) - th) / dt;
      e.bt.a[0] += r.n(0.002 * p.bi); e.bt.a[1] += r.n(0.002 * p.bi); e.bt.g += r.n(0.02 * D * p.bi);
      const c = cos(th), sn = sin(th), ab = [c * s.a[0] + sn * s.a[1], -sn * s.a[0] + c * s.a[1]], m = { w: om + e.bt.g + r.n(p.wn * D), a: [ab[0] + e.bt.a[0] + r.n(p.an), ab[1] + e.bt.a[1] + r.n(p.an)] };
      e.buf.push(m); const I = e.ins, ci = cos(I.th), si = sin(I.th); I.p[0] += I.v[0] * dt; I.p[1] += I.v[1] * dt; I.v[0] += (ci * m.a[0] - si * m.a[1]) * dt; I.v[1] += (si * m.a[0] + ci * m.a[1]) * dt; I.th += m.w * dt;
    }
    if ((e.t + 1) % max(1, round(p.kfdt / 0.1)) === 0) this.keyframe(e);
    const s = this.truth((e.t + 1) * 0.1), P = this.cur(e); e.out = P;
    e.tr.push({ x: s.p[0], y: s.p[1] }); e.is.push({ x: e.ins.p[0], y: e.ins.p[1] }); if (e.tr.length > 700) { e.tr.shift(); e.is.shift(); }
    e.err.push(hypot(P.x - s.p[0], P.y - s.p[1])); const o = e.S[0], so = this.truth(o.t); e.errS.push(hypot(o.x[0] - so.p[0], o.x[1] - so.p[1])); e.bgS.push(e.bt.g / D); e.bgE.push(e.S.at(-1).x[5] / D);
    if (e.t > 3000) { this.init(e); e.t = -1; }
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.36), v = H.view(m, -6.5, -4.2, 6.5, 4.2), c = g.ctx;
    grid(g, v, -6.5, -4.2, 6.5, 4.2); c.save(); c.beginPath(); c.rect(m.x, m.y, m.w, m.h); c.clip();
    H.dPath(g, v, e.is, g.c.mut, 1.3, [4, 4]); H.dPath(g, v, e.tr, g.c.ink, 1.4); H.dPath(g, v, e.est, g.c.acc, 2);
    for (const z of e.gz) { c.fillStyle = g.c.a('blue', 0.25 + 0.7 * max(0, 1 - (e.t - z.t) / 200)); c.beginPath(); c.arc(v.X(z.x), v.Y(z.y), 3.5, 0, TAU); c.fill(); }
    H.dPath(g, v, e.S.map(st => ({ x: st.x[0], y: st.x[1] })), g.c.acc, 2.5); for (const st of e.S) { c.fillStyle = g.c.acc; c.beginPath(); c.arc(v.X(st.x[0]), v.Y(st.x[1]), 4, 0, TAU); c.fill(); }
    H.dRobot(g, v, e.out, g.c.acc, 0.22, { fill: 'transparent', lw: 2.5 }); c.restore();
    const rr = H.rows(s, 3); this.drawGraph(e, g, rr[0]);
    H.plot(g, rr[1], [{ d: e.bgS.d, c: 'ink', w: 1.4 }, { d: e.bgE.d, c: 'acc' }], { title: 'Gyro bias: true and estimated (°/s)' });
    H.plot(g, rr[2], [{ d: e.err.e.d, c: 'acc', l: 'newest' }, { d: e.errS.d, c: 'teal', l: 'oldest in window' }], { title: 'Position error (m)', lo: 0, lab: true });
  },
  drawGraph(e, g, r) { // the factor graph inside the window
    const b = H.box(g, r, 'Window: states and factors'), c = g.ctx, n = e.S.length, dx = (b.w - 40) / max(1, n - 1), y = b.y + b.h * 0.55, X = i => b.x + 30 + i * dx, sq = (x, y2, col) => { c.fillStyle = col; c.fillRect(x - 4, y2 - 4, 8, 8); };
    c.save(); c.lineWidth = 1.2;
    for (const f of e.F) { const i = e.S.indexOf(f.vars[0]); if (i < 0) continue;
      if (f.type === 'imu' || f.type === 'bias') { const x = X(i + 0.5), y2 = f.type === 'imu' ? y : y + 16; c.strokeStyle = g.c.a('ink', 0.35); c.beginPath(); c.moveTo(X(i), y); c.lineTo(x, y2); c.lineTo(X(i + 1), y); c.stroke(); sq(x, y2, f.type === 'imu' ? g.c.acc : g.c.gold); }
      else { const y2 = f.type === 'gps' ? y - 20 : y, x = f.type === 'gps' ? X(i) : X(i) - 20; c.strokeStyle = g.c.a('ink', 0.35); c.beginPath(); c.moveTo(X(i), y); c.lineTo(x, y2); c.stroke(); sq(x, y2, f.type === 'gps' ? g.c.blue : f.type === 'weak' ? g.c.mut : g.c.plum); } }
    for (let i = 0; i < n; i++) { c.fillStyle = g.c.panel; c.strokeStyle = g.c.ink; c.beginPath(); c.arc(X(i), y, 5.5, 0, TAU); c.fill(); c.stroke(); }
    c.restore(); const pr = e.F.find(f => f.vars[0] === e.S[0] && f.type !== 'gps' && f.type !== 'imu' && f.type !== 'bias');
    H.text(g, H.fitText(g, pr ? (pr.type === 'marg' ? 'purple: prior from marginalised states' : pr.type === 'weak' ? 'grey: weak guess (old states dropped)' : 'purple: initial prior') : '', b.w - 6, 12, 500), b.x + 4, b.y + b.h - 2, { sz: 12, col: g.c.mut });
  },
  stats(e) { const x = e.S.at(-1).x; return [['Error, newest state', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Error, oldest state', ((e.errS.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Gyro bias, true / est. (°/s)', `${(e.bt.g / D).toFixed(2)} / ${(x[5] / D).toFixed(2)}`], ['Solve time', e.ms.toFixed(1) + ' ms']]; },
  leg: [['ink', 'True path'], ['acc', 'Estimate (dots: states in the window)'], ['mut', 'IMU integration only', 'd'], ['blue', 'GPS fixes', 's'], ['gold', 'Bias random-walk factors', 's'], ['plum', 'Prior factor', 's']],
});

/* ================= radar odometry: CFAR detection and Doppler ego-velocity ================= */
const NA = 90, NR = 64, DR = 0.1;
H.eng('radar', {
  sim: true,
  P: { cols: 7, rows: 5, braid: 0.4, det: 'cfar', pfa: 1e-3, ntr: 8, ng: 2, thr: 13, ghost: 0.5, nmov: 4, ransac: true, fog: 0, speed: 0.6 },
  init(e) {
    const p = e.p, r = e.r, w = e.w; e.mov = [];
    for (let k = 0; k < p.nmov; k++) { const c = w.ctr(r.int(w.C * w.R)), a = r() * TAU, sp = 0.5 + 0.6 * r(); e.mov.push({ x: c.x, y: c.y, vx: sp * cos(a), vy: sp * sin(a) }); }
    e.rad = { ...e.sim.p }; e.lid = { ...e.sim.p }; e.prevScan = this.lidar(e, e.sim.p); e.trR = [{ ...e.rad }]; e.trL = [{ ...e.lid }]; e.err = H.err(); e.errL = H.series(); e.dets = []; e.vel = [0, 0]; e.vt = [0, 0]; e.lpts = []; e.img = new Float32Array(NA * NR); e.fa = 0; e.nd = 0; e.bg = e.r.n(0.05) * D; e.ds = 1 + e.r.n(0.01); // gyro bias and Doppler scale error (calibration)
  },
  moveTargets(e, dt) { const w = e.w; for (const o of e.mov) { let nx = o.x + o.vx * dt, ny = o.y + o.vy * dt; if (!w.sees(o.x, o.y, nx + 0.15 * Math.sign(o.vx), o.y, 0.01)) { o.vx = -o.vx; nx = o.x; } if (!w.sees(o.x, o.y, o.x, ny + 0.15 * Math.sign(o.vy), 0.01)) { o.vy = -o.vy; ny = o.y; } o.x = nx; o.y = ny; } },
  radar(e, P, u) { // synthesise one spinning-radar sweep: power image in azimuth x range, plus Doppler for every cell
    const p = e.p, r = e.r, w = e.w, img = e.img, src = new Int8Array(NA * NR), dop = new Float32Array(NA * NR);
    for (let i = 0; i < NA; i++) { const az = -PI + (i + 0.5) * TAU / NA, ca = cos(az), sa = sin(az), wd = w.rayD(P.x, P.y, P.th + az, NR * DR), vr = -u.v * ca;
      for (let j = 0; j < NR; j++) { const rg = (j + 0.5) * DR; img[i * NR + j] = (1 + 25 * exp(-rg / 0.4)) * -log(1 - r() + 1e-12); dop[i * NR + j] = r.n(0.6); } // noise floor: speckled, with strong leakage at short range
      const put = (d, A, v, k) => { for (let j = max(0, floor(d / DR) - 2); j <= min(NR - 1, floor(d / DR) + 2); j++) { const q = ((j + 0.5) * DR - d) / (0.7 * DR), pw = A * exp(-0.5 * q * q) * -log(1 - r() + 1e-12); if (pw > img[i * NR + j]) { src[i * NR + j] = k; dop[i * NR + j] = e.ds * v + r.n(0.05); } img[i * NR + j] += pw; } };
      let tgt = Infinity, tv = 0; for (const o of e.mov) { const dx = o.x - P.x, dy = o.y - P.y, d = hypot(dx, dy); if (d < 0.2 || d > wd) continue; if (abs(H.wrap(atan2(dy, dx) - P.th - az)) > max(TAU / NA / 2, 0.14 / d)) continue; if (!w.sees(P.x, P.y, o.x, o.y, 0.02)) continue; if (d < tgt) { tgt = d; tv = vr + o.vx * cos(P.th + az) + o.vy * sin(P.th + az); } }
      if (tgt < Infinity) put(tgt, 900 / max(tgt, 0.4) ** 2, tv, 3);
      if (wd < NR * DR) { put(wd, 600 / max(wd, 0.4) ** 2, vr, 1); const gd = wd * (1.8 + 0.3 * r()); if (p.ghost > 0 && gd < NR * DR && r() < 0.6) put(gd, p.ghost * 120 / max(wd, 0.4) ** 2, vr, 2); }
    }
    return { src, dop };
  },
  detect(e, src, dop) { // CA-CFAR (or a fixed threshold) along range, local peaks only
    const p = e.p, img = e.img, out = [], fixed = 10 ** (p.thr / 10);
    for (let i = 0; i < NA; i++) { const az = -PI + (i + 0.5) * TAU / NA;
      for (let j = 1; j < NR - 1; j++) { const k = i * NR + j, P = img[k]; if (P < img[k - 1] || P < img[k + 1]) continue; let hit;
        if (p.det === 'cfar') { let s = 0, n = 0; for (let q = p.ng + 1; q <= p.ng + p.ntr; q++) { if (j - q >= 0) { s += img[k - q]; n++; } if (j + q < NR) { s += img[k + q]; n++; } } hit = n > 0 && P > n * (p.pfa ** (-1 / n) - 1) * s / n; } // threshold factor for the wanted false-alarm rate
        else hit = P > fixed;
        if (hit) out.push({ az: az + e.r.n(1 * D), rg: (j + 0.5) * DR, v: dop[k], s: src[k] }); } }
    return out;
  },
  egoVel(e, dets) { // radial velocity of a static point: vr = -(vx cos az + vy sin az); least squares, optionally inside RANSAC
    const fit = ds => { let a = 0, b = 0, c = 0, u = 0, w = 0; for (const d of ds) { const x = cos(d.az), y = sin(d.az); a += x * x; b += x * y; c += y * y; u -= x * d.v; w -= y * d.v; } const det = a * c - b * b; return abs(det) < 1e-6 ? null : [(c * u - b * w) / det, (a * w - b * u) / det]; };
    const res = (vv, d) => abs(d.v + vv[0] * cos(d.az) + vv[1] * sin(d.az));
    if (dets.length < 3) return null; let best = null, bi = -1;
    if (e.p.ransac) { for (let it = 0; it < 40; it++) { const a = dets[e.r.int(dets.length)], b = dets[e.r.int(dets.length)]; if (abs(sin(a.az - b.az)) < 0.3) continue; const vv = fit([a, b]); if (!vv) continue; let n = 0; for (const d of dets) if (res(vv, d) < 0.08) n++; if (n > bi) { bi = n; best = vv; } } if (!best) return null; const inl = dets.filter(d => res(best, d) < 0.08); for (const d of dets) d.in = res(best, d) < 0.08; return fit(inl) || best; }
    const vv = fit(dets); for (const d of dets) d.in = vv ? res(vv, d) < 0.08 : false; return vv;
  },
  lidar(e, P) { // 120-beam lidar; fog attenuates returns and adds early returns from droplets
    const p = e.p, r = e.r, w = e.w, o = []; for (let i = 0; i < 120; i++) { const a = -PI + i * TAU / 120; let d = w.rayD(P.x, P.y, P.th + a, 6); for (const m of e.mov) { const dx = m.x - P.x, dy = m.y - P.y, t = dx * cos(P.th + a) + dy * sin(P.th + a); if (t > 0 && t < d && abs(-dx * sin(P.th + a) + dy * cos(P.th + a)) < 0.12) d = t; }
      if (p.fog > 0 && r() < p.fog * 0.4) d = 0.15 + r() * 1.2; else if (!(d < 6) || r() > exp(-p.fog * 1.4 * d)) continue; d += r.n(0.01); o.push([d * cos(a), d * sin(a)]); }
    return o;
  },
  icp(src, tgt, T0) { // scan-to-scan point-to-line ICP
    let T = { ...T0 }; if (src.length < 8 || tgt.length < 8) return T;
    const N = tgt.map((q, j) => { const a = tgt[(j + tgt.length - 1) % tgt.length], b = tgt[(j + 1) % tgt.length]; if (hypot(a[0] - b[0], a[1] - b[1]) > 0.35) return null; const tx = b[0] - a[0], ty = b[1] - a[1], l = hypot(tx, ty) || 1; return [-ty / l, tx / l]; });
    for (let it = 0; it < 15; it++) { const A = [[1e-6, 0, 0], [0, 1e-6, 0], [0, 0, 1e-6]], bb = [0, 0, 0]; let n = 0;
      for (const q of src) { const [x, y] = H.tf(T, q[0], q[1]); let best = 0.09, bj = -1; for (let j = 0; j < tgt.length; j++) { const d = (tgt[j][0] - x) ** 2 + (tgt[j][1] - y) ** 2; if (d < best) { best = d; bj = j; } } if (bj < 0 || !N[bj]) continue;
        const nn = N[bj], rr = nn[0] * (x - tgt[bj][0]) + nn[1] * (y - tgt[bj][1]), J = [nn[0], nn[1], -nn[0] * y + nn[1] * x], wt = abs(rr) < 0.05 ? 1 : 0.05 / abs(rr); n++; for (let a = 0; a < 3; a++) { bb[a] += wt * J[a] * rr; for (let b = 0; b < 3; b++) A[a][b] += wt * J[a] * J[b]; } }
      if (n < 8) break; const d = L.mv(L.inv(A), bb); T = H.oplus({ x: -d[0], y: -d[1], th: -d[2] }, T); if (hypot(d[0], d[1]) < 1e-5 && abs(d[2]) < 1e-6) break; }
    return T;
  },
  step(e) {
    const p = e.p, u = e.sim.step(), P = { ...e.sim.p }; this.moveTargets(e, u.dt);
    const { src, dop } = this.radar(e, P, u), dets = this.detect(e, src, dop); e.dets = dets; e.nd = dets.length; e.fa = dets.filter(d => d.s === 0).length;
    const vv = this.egoVel(e, dets); if (vv) e.vel = vv; e.vt = [u.v, 0];
    const gz = u.w + e.bg + e.r.n(0.3 * D); { const R = e.rad, c = cos(R.th + gz * u.dt / 2), s = sin(R.th + gz * u.dt / 2); R.x += (c * e.vel[0] - s * e.vel[1]) * u.dt; R.y += (s * e.vel[0] + c * e.vel[1]) * u.dt; R.th = H.wrap(R.th + gz * u.dt); }
    const sc = this.lidar(e, P); e.lpts = sc; if (e.prevScan) e.lid = H.oplus(e.lid, this.icp(sc, e.prevScan, { x: 0, y: 0, th: gz * u.dt })); e.prevScan = sc; // the gyro gives the initial rotation
    e.trR.push({ ...e.rad }); e.trL.push({ ...e.lid }); if (e.trR.length > 1500) { e.trR.shift(); e.trL.shift(); }
    e.err.push(hypot(e.rad.x - P.x, e.rad.y - P.y)); e.errL.push(hypot(e.lid.x - P.x, e.lid.y - P.y));
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), w = e.w, v = e.v = H.view(m, -0.3, -0.3, w.w + 0.3, w.h + 0.3), c = g.ctx, P = e.sim.p;
    if (p.fog > 0) { c.fillStyle = g.c.a('mut', 0.3 * p.fog); c.fillRect(m.x, m.y, m.w, m.h); }
    H.dMaze(g, v, w); H.dPath(g, v, e.sim.traj, g.c.a('ink', 0.5), 1.2);
    c.fillStyle = g.c.a('blue', 0.7); for (const q of e.lpts) { const [x, y] = H.tf(P, q[0], q[1]); c.fillRect(v.X(x) - 1.2, v.Y(y) - 1.2, 2.4, 2.4); }
    for (const d of e.dets) { const x = P.x + d.rg * cos(P.th + d.az), y = P.y + d.rg * sin(P.th + d.az); c.fillStyle = d.in ? g.c.teal : g.c.red; c.beginPath(); c.arc(v.X(x), v.Y(y), 2.6, 0, TAU); c.fill(); }
    for (const o of e.mov) { c.strokeStyle = g.c.plum; c.lineWidth = 2; c.beginPath(); c.arc(v.X(o.x), v.Y(o.y), 0.12 * v.s, 0, TAU); c.stroke(); H.arrow(g, v.X(o.x), v.Y(o.y), v.X(o.x + o.vx * 0.5), v.Y(o.y + o.vy * 0.5), g.c.plum, 1.5, 5); }
    H.dPath(g, v, e.trL, g.c.blue, 1.8, [5, 4]); H.dPath(g, v, e.trR, g.c.acc, 2);
    H.dRobot(g, v, P, g.c.ink, 0.13); H.dRobot(g, v, e.rad, g.c.acc, 0.11, { fill: 'transparent', lw: 2.5 });
    const rr = H.rows(s, 2), lo = 0, hi = 3.2, hm = H.heat(g, rr[0], NR, NA, (j, i) => (log(1 + e.img[i * NR + (NR - 1 - j)]) / log(10) - lo) / (hi - lo), { title: 'Radar power: angle across, range up', col: 'ink' });
    for (const d of e.dets) { const i = floor((d.az + PI) / TAU * NA), j = NR - 1 - floor(d.rg / DR); c.strokeStyle = d.in ? g.c.teal : g.c.red; c.lineWidth = 1.5; c.strokeRect(hm.ox + i * hm.cs - 1, hm.oy + j * hm.cs - 1, hm.cs + 2, hm.cs + 2); }
    const b = H.box(g, rr[1], 'Doppler speed vs angle, and the fitted ego-motion'), X = az => b.x + 6 + (b.w - 12) * (az + PI) / TAU, Y = vr => b.y + b.h / 2 - vr * b.h / 3.2;
    c.strokeStyle = g.c.line; c.lineWidth = 1; c.beginPath(); c.moveTo(b.x, Y(0)); c.lineTo(b.x + b.w, Y(0)); c.stroke();
    c.strokeStyle = g.c.acc; c.lineWidth = 2; c.beginPath(); for (let k = 0; k <= 60; k++) { const az = -PI + k * TAU / 60, vr = -(e.vel[0] * cos(az) + e.vel[1] * sin(az)); k ? c.lineTo(X(az), Y(vr)) : c.moveTo(X(az), Y(vr)); } c.stroke();
    for (const d of e.dets) { c.fillStyle = d.in ? g.c.teal : g.c.red; c.beginPath(); c.arc(X(d.az), Y(H.clamp(d.v, -1.5, 1.5)), 2.6, 0, TAU); c.fill(); }
  },
  stats(e) { return [['Radar odometry error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Lidar odometry error', ((e.errL.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Detections (false alarms)', `${e.nd} (${e.fa})`], ['Speed error', (hypot(e.vel[0] - e.vt[0], e.vel[1] - e.vt[1]) * 100).toFixed(1) + ' cm/s']]; },
  leg: [['ink', 'True robot'], ['acc', 'Radar odometry (Doppler + gyro)'], ['blue', 'Lidar odometry (scan matching)', 'd'], ['teal', 'Detections that fit the ego-motion', 's'], ['red', 'Detections rejected (moving or false)', 's'], ['plum', 'Moving people']],
});

/* ================= event camera: contrast maximisation for rotation ================= */
H.eng('event', {
  P: { C: 0.15, noise: 1, refr: 0.5, nwin: 800, wmax: 8, npx: 128, fov: 60, exp: 15, fps: 30, lux: 1 },
  init(e) {
    const p = e.p, r = e.r, n = e.n = round(p.npx), NT = 4096, tex = e.tex = new Float32Array(NT), K = [];
    for (let k = 0; k < 14; k++) K.push([1 + r.int(40), r() * TAU, 0.12 + 0.2 * r() / (1 + k / 4)]);
    const edges = []; for (let k = 0; k < 16; k++) edges.push([r() * TAU, 0.05 + r() * 0.4, (r() - 0.5) * 0.7]);
    for (let i = 0; i < NT; i++) { const b = i / NT * TAU; let v = 0.5; for (const [f, ph, a] of K) v += a * sin(f * b + ph) * 0.6; for (const [b0, wd, a] of edges) { const d = H.wrap(b - b0); if (d > 0 && d < wd) v += a; } tex[i] = H.clamp(v, 0.03, 0.97); }
    e.f = (n / 2) / Math.tan(p.fov * D / 2); e.bu = Float64Array.from({ length: n }, (_, u) => atan2(u + 0.5 - n / 2, e.f));
    e.Lr = new Float64Array(n); e.tl = new Float64Array(n).fill(-1); e.Cu = Float64Array.from({ length: n }, () => p.C * (1 + r.n(0.05)));
    e.th = 0; e.tt = 0; for (let u = 0; u < n; u++) e.Lr[u] = log(this.I(e, e.bu[u]));
    e.ev = []; e.hist = []; e.wE = H.series(); e.wF = H.series(); e.wT = H.series(); e.estE = 0; e.estF = 0; e.curve = []; e.iwe0 = null; e.iwe1 = null; e.frames = []; e.lastF = -1; e.t0w = 0; e.rate = 0; e.err = H.err(); e.erF = H.series();
  },
  I(e, b) { const NT = e.tex.length, x = ((b / TAU) % 1 + 1) % 1 * NT, i = floor(x), t = x - i; return e.tex[i % NT] * (1 - t) + e.tex[(i + 1) % NT] * t; },
  omega(e, t) { return e.p.wmax * sin(0.45 * t) * (0.55 + 0.45 * sin(0.17 * t + 1)); },
  iwe(e, evs, w, tref) { // image of warped events: rotate each event's bearing to the reference time, each event a small Gaussian
    const n = e.n, c = n / 2, Hh = new Float64Array(n); for (const q of evs) { const b = q.b - w * (tref - q.t); if (abs(b) > 1.5) continue; const x = c + e.f * Math.tan(b) - 0.5, i = round(x), d = x - i; if (i > 0 && i < n - 1) { Hh[i - 1] += 0.5 * (0.5 - d) ** 2; Hh[i] += 0.75 - d * d; Hh[i + 1] += 0.5 * (0.5 + d) ** 2; } } return Hh; },
  vari(h) { let s = 0, s2 = 0; for (const x of h) { s += x; s2 += x * x; } return s2 / h.length - (s / h.length) ** 2; },
  step(e) {
    const p = e.p, r = e.r, n = e.n, dt = 0.00025, ns = 400, refr = p.refr / 1000; let cnt = 0;
    for (let k = 0; k < ns; k++) {
      const t = e.tt + dt, w = this.omega(e, t); e.th += w * dt; e.tt = t; e.hist.push([t, e.th]);
      for (let u = 0; u < n; u++) { const Lg = log(this.I(e, e.th + e.bu[u])), Cu = e.Cu[u];
        if (t - e.tl[u] >= refr) { let d = Lg - e.Lr[u]; while (abs(d) >= Cu) { const pol = d > 0 ? 1 : -1; e.ev.push({ u: u + 0.5, b: e.bu[u], t, p: pol }); e.Lr[u] += pol * Cu; d -= pol * Cu; e.tl[u] = t; cnt++; if (refr > 0) break; } }
        if (r() < p.noise * (1 + 0.3 / p.lux) * dt) { e.ev.push({ u: u + 0.5, b: e.bu[u], t, p: r() < 0.5 ? 1 : -1 }); cnt++; } }
    }
    const cut = (a, t0, f) => { let k = 0; while (k < a.length && f(a[k]) < t0) k++; return k ? a.slice(k) : a; }; e.hist = cut(e.hist, e.tt - 0.2, h => h[0]); e.ev = cut(e.ev, e.tt - 0.2, q => q.t);
    e.rate = cnt / (ns * dt);
    // contrast maximisation over the last window: search the angular velocity that makes the warped events sharpest
    const tref = e.tt, all = []; for (let i = e.ev.length - 1; i >= 0 && all.length < p.nwin && e.ev[i].t > tref - 0.15; i--) all.push(e.ev[i]); e.t0w = all.length ? all.at(-1).t : tref; const sk = ceil(all.length / 1500), evs = sk > 1 ? all.filter((_, i) => i % sk === 0) : all; // the newest events, a fixed count (the time span adapts to the speed), at most 1500 per evaluation
    const W = 1.4 * p.wmax + 0.5, NC = 81, vs = []; e.curve = [];
    for (let k = 0; k < NC; k++) { const w = -W + 2 * W * k / (NC - 1); vs.push(this.vari(this.iwe(e, evs, w, tref))); }
    const v0 = max(...vs) || 1, Jf = (w, v2) => v2 / v0 - 0.15 * ((w - e.estE) / 2) ** 2; // sharpness, plus a weak pull towards the last estimate (matters only when the curve is flat)
    let bw = 0, bv = -Infinity; for (let k = 0; k < NC; k++) { const w = -W + 2 * W * k / (NC - 1), j2 = Jf(w, vs[k]); e.curve.push([w, vs[k]]); if (j2 > bv) { bv = j2; bw = w; } }
    let lo = bw - 2 * W / (NC - 1), hi = bw + 2 * W / (NC - 1); for (let it = 0; it < 14; it++) { const a = lo + (hi - lo) * 0.382, b = lo + (hi - lo) * 0.618; if (Jf(a, this.vari(this.iwe(e, evs, a, tref))) > Jf(b, this.vari(this.iwe(e, evs, b, tref)))) hi = b; else lo = a; }
    e.estE = evs.length > 30 ? (lo + hi) / 2 : e.estE; e.iwe0 = this.iwe(e, evs, 0, tref); e.iwe1 = this.iwe(e, evs, e.estE, tref); e.nev = all.length; // with too few events the last estimate is kept
    // frame camera: average intensity over the exposure (motion blur), then shift by cross-correlation between frames
    const fdt = 1 / p.fps; while (e.lastF < 0 || e.tt - e.lastF >= fdt) { const tf = e.lastF < 0 ? e.tt : e.lastF + fdt; if (tf > e.tt) break; e.lastF = tf;
      const ex = min(fdt, p.exp / 1000 / min(1, p.lux)), G = p.lux * ex / (p.exp / 1000), J = new Float64Array(n), hs = e.hist.filter(h => h[0] > tf - ex && h[0] <= tf); e.texp = ex; for (const [, th] of hs.length ? hs : [e.hist.at(-1)]) for (let u = 0; u < n; u++) J[u] += this.I(e, th + e.bu[u]); for (let u = 0; u < n; u++) J[u] = H.clamp(G * J[u] / max(1, hs.length) + r.n(0.01 / sqrt(min(G, 1))), 0, 1); // auto-exposure: longer (more blur) in the dark; saturates when bright, noisy when dark
      const fh = p.fov * D / 2, Jb = new Float64Array(n); for (let k = 0; k < n; k++) { const x = H.clamp(n / 2 + e.f * Math.tan(-fh + (k + 0.5) * 2 * fh / n) - 0.5, 0, n - 1.001), i = floor(x), a = x - i; Jb[k] = J[i] * (1 - a) + J[i + 1] * a; } // resample to equal angles
      const pf = e.frames.at(-1); e.frames.push({ J, Jb, t: tf }); if (e.frames.length > 2) e.frames.shift();
      if (pf) { let bs = 0, bc = -2; const S = 30, cc = [];
        for (let s2 = -S; s2 <= S; s2++) { let sa = 0, sb = 0, sab = 0, saa = 0, sbb = 0, m2 = 0; for (let u = 0; u < n; u++) { const v2 = u + s2; if (v2 < 0 || v2 >= n) continue; const a = pf.Jb[u], b = Jb[v2]; sa += a; sb += b; sab += a * b; saa += a * a; sbb += b * b; m2++; } if (m2 < n / 3) { cc.push(-2); continue; } const cv = (sab - sa * sb / m2) / sqrt(max(1e-12, (saa - sa * sa / m2) * (sbb - sb * sb / m2))); cc.push(cv); if (cv > bc) { bc = cv; bs = s2; } }
        const i0 = bs + S; let sub = 0; if (i0 > 0 && i0 < cc.length - 1) { const a = cc[i0 - 1], b = cc[i0], c2 = cc[i0 + 1], dn = a - 2 * b + c2; if (dn < 0) sub = 0.5 * (a - c2) / dn; }
        e.estF = -(bs + sub) * (2 * fh / n) / (tf - pf.t); } }
    const wt = this.omega(e, e.tt); e.wT.push(wt); e.wE.push(e.estE); e.wF.push(e.estF); e.err.push(abs(e.estE - wt)); e.erF.push(abs(e.estF - wt));
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), c = g.ctx, n = e.n, sq = min(m.h - 20, m.w * 0.42), cx = m.x + 10 + sq / 2, cy = m.y + m.h / 2, R = sq / 2 - 10;
    // the room from above: textured wall, camera with its field of view
    for (let k = 0; k < 360; k++) { const b = k * D, v = this.I(e, b) * 255 | 0; c.strokeStyle = `rgb(${v},${v},${v})`; c.lineWidth = 9; c.beginPath(); c.arc(cx, cy, R, b - 0.6 * D, b + 0.6 * D); c.stroke(); }
    c.fillStyle = g.c.a('acc', 0.15); c.strokeStyle = g.c.acc; c.lineWidth = 1.5; c.beginPath(); c.moveTo(cx, cy); c.arc(cx, cy, R - 6, e.th - p.fov * D / 2, e.th + p.fov * D / 2); c.closePath(); c.fill(); c.stroke();
    c.fillStyle = g.c.ink; c.beginPath(); c.arc(cx, cy, 5, 0, TAU); c.fill();
    // events in space and time: newest on the right
    const bx = { x: m.x + sq + 26, y: m.y + 14, w: m.w - sq - 40, h: m.h - 70 }, T = 0.2, X = t => bx.x + bx.w * (1 - (e.tt - t) / T), Y = u => bx.y + bx.h * u / n;
    c.strokeStyle = g.c.line; c.lineWidth = 1; c.strokeRect(bx.x + 0.5, bx.y + 0.5, bx.w - 1, bx.h - 1); c.fillStyle = g.c.a('gold', 0.14); c.fillRect(X(e.t0w), bx.y, bx.w - (X(e.t0w) - bx.x), bx.h);
    const cp = g.c.acc, cn = g.c.blue; for (const q of e.ev) { if (q.t < e.tt - T) continue; c.fillStyle = q.p > 0 ? cp : cn; c.fillRect(X(q.t) - 0.8, Y(q.u) - 0.8, 1.6, 1.6); }
    H.text(g, H.fitText(g, 'Events: pixel down, time across (last 0.2 s); shaded: window used', g.W - bx.x - 6, 12.5, 500), bx.x, bx.y + bx.h + 18, { sz: 12.5, col: g.c.mut });
    const fr = e.frames.at(-1); if (fr) { H.strip(g, { x: bx.x, y: bx.y + bx.h + 28, w: bx.w, h: 16 }, Float32Array.from(fr.J)); }
    const rr = H.rows(s, 3), b0 = H.box(g, rr[0], 'Sharpness vs trial ω');
    if (e.curve.length) { const mx = max(...e.curve.map(q => q[1])) || 1, W = e.curve.at(-1)[0], XX = w => b0.x + 4 + (b0.w - 8) * (w + W) / (2 * W), YY = v2 => b0.y + b0.h - 2 - (b0.h - 6) * v2 / mx;
      c.strokeStyle = g.c.acc; c.lineWidth = 2; c.beginPath(); e.curve.forEach(([w, v2], i) => i ? c.lineTo(XX(w), YY(v2)) : c.moveTo(XX(w), YY(v2))); c.stroke();
      const wt = this.omega(e, e.tt); H.mLine(g, XX(wt), b0.y, XX(wt), b0.y + b0.h, g.c.ink, 1.5, [4, 3]); H.mLine(g, XX(e.estE), b0.y, XX(e.estE), b0.y + b0.h, g.c.acc, 1.5); }
    const b1 = H.box(g, rr[1], 'Warped events: none vs best ω');
    if (e.iwe1) { const mx = max(...e.iwe1, ...e.iwe0) || 1, XX = u => b1.x + (b1.w) * u / n, YY = v2 => b1.y + b1.h - (b1.h - 4) * v2 / mx;
      for (const [h, col] of [[e.iwe0, g.c.mut], [e.iwe1, g.c.acc]]) { c.strokeStyle = col; c.lineWidth = 1.6; c.beginPath(); for (let u = 0; u < n; u++) u ? c.lineTo(XX(u), YY(h[u])) : c.moveTo(XX(u), YY(h[u])); c.stroke(); } }
    H.plot(g, rr[2], [{ d: e.wT.d, c: 'ink', w: 1.4 }, { d: e.wF.d, c: 'blue', w: 1.4 }, { d: e.wE.d, c: 'acc' }], { title: 'Angular velocity (rad/s)' });
  },
  stats(e) { const wt = e.wT.d.at(-1) ?? 0; return [['True ω', wt.toFixed(2) + ' rad/s'], ['Event estimate error', abs(e.estE - wt).toFixed(2) + ' rad/s'], ['Frame estimate error', abs(e.estF - wt).toFixed(2) + ' rad/s'], ['Events per second', (e.rate / 1000).toFixed(0) + 'k']]; },
  leg: [['ink', 'True angular velocity'], ['acc', 'Event camera (contrast maximisation)'], ['blue', 'Frame camera (shift between blurred frames)'], ['acc', 'Brighter (+) events', 's'], ['blue', 'Darker (−) events', 's']],
});
})();
