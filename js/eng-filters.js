/* eng-filters.js: Kalman family, histogram, particle filters, ESKF, invariant EKF, MHT */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, exp, log, PI, hypot } = Math;
const L = H.L, D = PI / 180;

/* =============== linear tracking: KF and information filter =============== */
H.eng('track', {
  P: { q: 0.6, r: 0.6, qt: 0.6, rt: 0.6, every: 3, man: 0, mode: 'kf' },
  init(e) {
    e.T = { x: -4, y: 0, vx: 0.7, vy: 0.2 }; e.x = [-4, 0, 0, 0]; e.P = L.eye(4, 1); e.P[0][0] = e.P[1][1] = 0.5;
    e.tr = []; e.es = []; e.zs = []; e.err = H.err(); e.ex = H.series(); e.bx = [H.series(), H.series()]; e.K = H.series(); e.nis = []; e.dt = 0.1;
  },
  step(e) {
    const p = e.p, r = e.r, T = e.T, dt = e.dt, t = e.t * dt;
    let ax = r.n(p.qt), ay = r.n(p.qt);
    ax += p.man * 0.3 * cos(t * 0.35) - 0.02 * T.x - 0.03 * T.vx; ay += p.man * 0.3 * sin(t * 0.5) - 0.03 * T.y - 0.03 * T.vy;
    T.x += T.vx * dt + 0.5 * ax * dt * dt; T.y += T.vy * dt + 0.5 * ay * dt * dt; T.vx += ax * dt; T.vy += ay * dt;
    // predict (constant velocity, white acceleration noise)
    const F = [[1, 0, dt, 0], [0, 1, 0, dt], [0, 0, 1, 0], [0, 0, 0, 1]], q = p.q * p.q, a = dt ** 4 / 4 * q, b = dt ** 3 / 2 * q, c = dt * dt * q;
    const Q = [[a, 0, b, 0], [0, a, 0, b], [b, 0, c, 0], [0, b, 0, c]];
    e.x = L.mv(F, e.x); e.P = L.add(L.mul(L.mul(F, e.P), L.T(F)), Q);
    if (e.t % p.every === 0) {
      const sens = p.mode === 'if' ? [[p.rt * 0.35, p.rt * 1.6], [p.rt * 1.6, p.rt * 0.35]] : [[p.rt, p.rt]];
      const fr = p.mode === 'if' ? [[p.r * 0.35, p.r * 1.6], [p.r * 1.6, p.r * 0.35]] : [[p.r, p.r]];
      if (p.mode === 'if') {
        // information form: Y = P^-1, y = Y x; each sensor adds H^T R^-1 H
        const Y = L.inv(e.P), y = L.mv(Y, e.x); const zz = [];
        sens.forEach((s, i) => { const z = [T.x + r.n(s[0]), T.y + r.n(s[1])]; zz.push({ z, s: fr[i] }); const ix = 1 / fr[i][0] ** 2, iy = 1 / fr[i][1] ** 2; Y[0][0] += ix; Y[1][1] += iy; y[0] += ix * z[0]; y[1] += iy * z[1]; });
        e.P = L.inv(Y); e.x = L.mv(e.P, y); e.zs.push({ t: e.t, m: zz });
        e.K.push(e.P[0][0] / (e.P[0][0] + 1e-9) * 0 + (1 / fr[0][0] ** 2) * e.P[0][0]);
      } else {
        const z = [T.x + r.n(sens[0][0]), T.y + r.n(sens[0][1])], R = p.r * p.r, S = [[e.P[0][0] + R, e.P[0][1]], [e.P[1][0], e.P[1][1] + R]], Si = L.inv(S);
        const PHt = e.P.map(row => [row[0], row[1]]), K = L.mul(PHt, Si), nu = [z[0] - e.x[0], z[1] - e.x[1]];
        e.nis.push(nu[0] * (Si[0][0] * nu[0] + Si[0][1] * nu[1]) + nu[1] * (Si[1][0] * nu[0] + Si[1][1] * nu[1])); if (e.nis.length > 200) e.nis.shift();
        e.x = e.x.map((v, i) => v + K[i][0] * nu[0] + K[i][1] * nu[1]);
        const KH = L.z(4); for (let i = 0; i < 4; i++) { KH[i][0] = K[i][0]; KH[i][1] = K[i][1]; }
        e.P = L.sym(L.mul(L.sub(L.eye(4), KH), e.P)); e.K.push(K[0][0]); e.zs.push({ t: e.t, m: [{ z, s: [p.r, p.r] }] });
      }
      if (e.zs.length > 40) e.zs.shift();
    }
    e.tr.push({ x: T.x, y: T.y }); e.es.push({ x: e.x[0], y: e.x[1] }); if (e.tr.length > 500) { e.tr.shift(); e.es.shift(); }
    const ex = e.x[0] - T.x; e.err.push(hypot(ex, e.x[1] - T.y)); e.ex.push(ex); const s = 2 * sqrt(e.P[0][0]); e.bx[0].push(-s); e.bx[1].push(s);
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.34), v = H.view(m, -8, -6, 8, 6), c = g.ctx; e.v = null;
    c.strokeStyle = g.c.faint; c.lineWidth = 1; c.beginPath(); for (let i = -8; i <= 8; i++) { c.moveTo(v.X(i), v.Y(-6)); c.lineTo(v.X(i), v.Y(6)); } for (let j = -6; j <= 6; j++) { c.moveTo(v.X(-8), v.Y(j)); c.lineTo(v.X(8), v.Y(j)); } c.stroke();
    H.dPath(g, v, e.tr, g.c.ink, 1.5); H.dPath(g, v, e.es, g.c.acc, 2);
    for (const zz of e.zs) { const a = 0.2 + 0.8 * (1 - (e.t - zz.t) / 120); for (const q of zz.m) { c.fillStyle = g.c.a('blue', max(0.1, a)); c.beginPath(); c.arc(v.X(q.z[0]), v.Y(q.z[1]), 3, 0, H.TAU); c.fill(); } }
    const last = e.zs[e.zs.length - 1]; if (last && e.p.mode === 'if') for (const q of last.m) H.dEll(g, v, q.z[0], q.z[1], q.s[0] ** 2, 0, q.s[1] ** 2, g.c.a('blue', 0.7), 2, null, 1.2);
    H.dEll(g, v, e.x[0], e.x[1], e.P[0][0], e.P[0][1], e.P[1][1], g.c.acc, 2, g.c.a('acc', 0.1), 2);
    H.arrow(g, v.X(e.x[0]), v.Y(e.x[1]), v.X(e.x[0] + e.x[2]), v.Y(e.x[1] + e.x[3]), g.c.acc, 2);
    c.fillStyle = g.c.ink; c.beginPath(); c.arc(v.X(e.T.x), v.Y(e.T.y), 4, 0, H.TAU); c.fill();
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.ex.d, c: 'acc', band: [e.bx[0].d, e.bx[1].d] }], { title: 'x error and ±2σ band (m)' });
    H.plot(g, rr[1], [{ d: e.K.d, c: 'blue' }], { title: e.p.mode === 'if' ? 'Weight on sensor A in x' : 'Kalman gain on x position', lo: 0, hi: 1 });
  },
  stats(e) { const o = [['RMSE', (e.err.rmse() * 100).toFixed(1) + ' cm'], ['Position σ', (100 * sqrt(e.P[0][0])).toFixed(1) + ' cm'], ['Gain', (e.K.d[e.K.d.length - 1] ?? 0).toFixed(2)]]; if (e.p.mode !== 'if') o.push(['Mean NIS (ideal 2)', H.mean(e.nis).toFixed(2)]); return o; },
  leg: e => [['ink', 'True target'], ['blue', 'Measurements', 's'], ['acc', 'Estimate with 2σ ellipse']].concat(e && e.p.mode === 'if' ? [['blue', 'Sensor A and B 2σ', 'o']] : []),
});

/* =============== landmark localisation: EKF, UKF, EIF =============== */
const motJ = (mu, o) => { const h = mu[2] + o.w * o.dt / 2, v = o.v, dt = o.dt; return { G: [[1, 0, -v * dt * sin(h)], [0, 1, v * dt * cos(h)], [0, 0, 1]], V: [[dt * cos(h), -v * dt * dt * sin(h) / 2], [dt * sin(h), v * dt * dt * cos(h) / 2], [0, dt]] }; };
const fmov = (x, o) => { const h = x[2] + o.w * o.dt / 2; return [x[0] + o.v * o.dt * cos(h), x[1] + o.v * o.dt * sin(h), H.wrap(x[2] + o.w * o.dt)]; };
const chol3 = A => { const n = A.length, Lm = L.z(n); for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) { let s = A[i][j]; for (let k = 0; k < j; k++) s -= Lm[i][k] * Lm[j][k]; Lm[i][j] = i === j ? sqrt(max(s, 1e-12)) : s / Lm[j][j]; } return Lm; };
const cmean = (pts, w, ai) => { let x = 0, y = 0; pts.forEach((p, i) => { x += w[i] * cos(p[ai]); y += w[i] * sin(p[ai]); }); return atan2(y, x); };
H.eng('loc', {
  sim: true, P: { cols: 9, rows: 6, braid: 0.3, lm: 0.45, an: 1, sr: 0.08, sb: 3, maxR: 3, fov: 360, ms: 1, every: 2, ua: 0.5, ub: 2, uk: 0, mode: 'ekf' },
  init(e) {
    const s = e.sim.p; e.mu = [s.x + 0.05, s.y - 0.05, s.th + 0.03]; e.S = L.eye(3, 0.01); e.S[2][2] = 0.003; e.dr = { x: e.mu[0], y: e.mu[1], th: e.mu[2] };
    e.est = []; e.drp = []; e.err = H.err(); e.eb = H.series(); e.th = H.series(); e.tb = H.series(); e.nees = []; e.obs = []; e.ms = 0; e.ld = H.series(); e.gap = H.series(); e.ek = e.p.mode === 'ukf' ? { mu: e.mu.slice(), S: e.S.map(r => r.slice()), p: { mode: 'ekf' } } : null; // the UKF page runs an EKF on the same data for comparison
    if (e.p.mode === 'eif') { e.Om = L.inv(e.S); e.xi = L.mv(e.Om, e.mu); }
  },
  A(p) { const k = 0.02 * p.an; return [k, k * 0.2, k * 0.4, k * 1.2]; },
  step(e) {
    const p = e.p, u = e.sim.step(), A = this.A(p), o = e.sim.odo(u, A), t0 = performance.now(), k2 = p.ms * p.ms;
    const M = [[k2 * (A[0] * o.v * o.v + A[1] * o.w * o.w) + 1e-6, 0], [0, k2 * (A[2] * o.v * o.v + A[3] * o.w * o.w) + 1e-6]];
    e.dr = H.motion(e.dr, o.v, o.w, o.dt);
    if (p.mode === 'ukf') { this.ukfPred(e, o, M); const k = e.ek, { G, V } = motJ(k.mu, o); k.mu = fmov(k.mu, o); k.S = L.sym(L.add(L.mul(L.mul(G, k.S), L.T(G)), L.mul(L.mul(V, M), L.T(V)))); } else {
      if (p.mode === 'eif') { e.S = L.inv(e.Om); e.mu = L.mv(e.S, e.xi); e.mu[2] = H.wrap(e.mu[2]); }
      const { G, V } = motJ(e.mu, o); e.mu = fmov(e.mu, o); e.S = L.sym(L.add(L.mul(L.mul(G, e.S), L.T(G)), L.mul(L.mul(V, M), L.T(V))));
      if (p.mode === 'eif') { e.Om = L.inv(e.S); e.xi = L.mv(e.Om, e.mu); }
    }
    if (e.t % p.every === 0) {
      e.obs = e.sim.lms(e.sim.p, p.maxR, p.fov * D, p.sr, p.sb * D);
      const Q = [[k2 * p.sr * p.sr, 0], [0, k2 * (p.sb * D) ** 2]];
      for (const z of e.obs) { const l = e.w.lms[z.id]; if (p.mode === 'ukf') { this.ukfUpd(e, z, l, Q); this.upd(e.ek, z, l, Q); } else this.upd(e, z, l, Q); }
      if (p.mode === 'eif') { e.S = L.inv(e.Om); e.mu = L.mv(e.S, e.xi); e.mu[2] = H.wrap(e.mu[2]); }
    }
    e.ms = 0.9 * e.ms + 0.1 * (performance.now() - t0);
    const tp = e.sim.p, dx = e.mu[0] - tp.x, dy = e.mu[1] - tp.y, dth = H.wrap(e.mu[2] - tp.th);
    if (e.ek) e.gap.push(100 * hypot(e.mu[0] - e.ek.mu[0], e.mu[1] - e.ek.mu[1]));
    e.err.push(hypot(dx, dy)); e.eb.push(2 * sqrt(e.S[0][0] + e.S[1][1])); e.th.push(dth / D); e.tb.push(2 * sqrt(e.S[2][2]) / D);
    try { const Si = L.inv(e.S), d = [dx, dy, dth]; let n = 0; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) n += d[i] * Si[i][j] * d[j]; e.nees.push(n); if (e.nees.length > 300) e.nees.shift(); } catch (x) { /* ignore */ }
    if (p.mode === 'eif') { const dt3 = e.Om[0][0] * (e.Om[1][1] * e.Om[2][2] - e.Om[1][2] * e.Om[2][1]) - e.Om[0][1] * (e.Om[1][0] * e.Om[2][2] - e.Om[1][2] * e.Om[2][0]) + e.Om[0][2] * (e.Om[1][0] * e.Om[2][1] - e.Om[1][1] * e.Om[2][0]); e.ld.push(log(max(dt3, 1e-12)) / log(10)); }
    if (e.t % 3 === 0) { e.est.push({ x: e.mu[0], y: e.mu[1] }); e.drp.push({ ...e.dr }); if (e.est.length > 1500) { e.est.shift(); e.drp.shift(); } }
  },
  hz(mu, l) { const dx = l.x - mu[0], dy = l.y - mu[1], q = dx * dx + dy * dy, r = sqrt(q); return { z: [r, H.wrap(atan2(dy, dx) - mu[2])], Hm: [[-dx / r, -dy / r, 0], [dy / q, -dx / q, -1]] }; },
  upd(e, z, l, Q) {
    const { z: zh, Hm } = this.hz(e.mu, l), nu = [z.r - zh[0], H.wrap(z.b - zh[1])];
    if (e.p.mode === 'eif') { const Qi = [[1 / Q[0][0], 0], [0, 1 / Q[1][1]]], Ht = L.T(Hm), HtQi = L.mul(Ht, Qi); e.Om = L.add(e.Om, L.mul(HtQi, Hm)); const Hmu = L.mv(Hm, e.mu), add = L.mv(HtQi, [nu[0] + Hmu[0], nu[1] + Hmu[1]]); e.xi = e.xi.map((v, i) => v + add[i]); return; }
    const Ht = L.T(Hm), S = L.add(L.mul(L.mul(Hm, e.S), Ht), Q), K = L.mul(L.mul(e.S, Ht), L.inv(S));
    e.mu = e.mu.map((v, i) => v + K[i][0] * nu[0] + K[i][1] * nu[1]); e.mu[2] = H.wrap(e.mu[2]);
    const IKH = L.sub(L.eye(3), L.mul(K, Hm)); e.S = L.sym(L.add(L.mul(L.mul(IKH, e.S), L.T(IKH)), L.mul(L.mul(K, Q), L.T(K))));
  },
  sig(e) { const p = e.p, n = 3, a = p.ua, lam = a * a * (n + p.uk) - n, Lm = chol3(L.sc(e.S, n + lam)), X = [e.mu.slice()]; for (let j = 0; j < n; j++) { X.push(e.mu.map((v, i) => v + Lm[i][j])); X.push(e.mu.map((v, i) => v - Lm[i][j])); } const wm = [lam / (n + lam)], wc = [lam / (n + lam) + (1 - a * a + p.ub)]; for (let i = 1; i < 2 * n + 1; i++) { wm.push(1 / (2 * (n + lam))); wc.push(1 / (2 * (n + lam))); } return { X, wm, wc }; },
  ukfPred(e, o, M) {
    const { X, wm, wc } = this.sig(e), Y = X.map(x => fmov(x, o)); e.sp = Y;
    const mu = [0, 0, 0]; Y.forEach((y, i) => { mu[0] += wm[i] * y[0]; mu[1] += wm[i] * y[1]; }); mu[2] = cmean(Y, wm, 2);
    const S = L.z(3); Y.forEach((y, i) => { const d = [y[0] - mu[0], y[1] - mu[1], H.wrap(y[2] - mu[2])]; for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += wc[i] * d[a] * d[b]; });
    const { V } = motJ(e.mu, o); e.mu = mu; e.S = L.sym(L.add(S, L.mul(L.mul(V, M), L.T(V))));
  },
  ukfUpd(e, z, l, Q) {
    const { X, wm, wc } = this.sig(e), Z = X.map(x => this.hz(x, l).z); const zh = [0, 0]; Z.forEach((q, i) => { zh[0] += wm[i] * q[0]; }); zh[1] = cmean(Z, wm, 1);
    const S = [[Q[0][0], 0], [0, Q[1][1]]], C = L.z(3, 2);
    Z.forEach((q, i) => { const dz = [q[0] - zh[0], H.wrap(q[1] - zh[1])], dx = [X[i][0] - e.mu[0], X[i][1] - e.mu[1], H.wrap(X[i][2] - e.mu[2])]; for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) S[a][b] += wc[i] * dz[a] * dz[b]; for (let a = 0; a < 3; a++) for (let b = 0; b < 2; b++) C[a][b] += wc[i] * dx[a] * dz[b]; });
    const K = L.mul(C, L.inv(S)), nu = [z.r - zh[0], H.wrap(z.b - zh[1])];
    e.mu = e.mu.map((v, i) => v + K[i][0] * nu[0] + K[i][1] * nu[1]); e.mu[2] = H.wrap(e.mu[2]); e.S = L.sym(L.sub(e.S, L.mul(L.mul(K, S), L.T(K))));
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, 0, 0, w.w, w.h), c = g.ctx, tp = e.sim.p;
    H.dMaze(g, v, w); H.dLms(g, v, w.lms, g.c.a('ink', 0.55), 6);
    c.strokeStyle = g.c.a('blue', 0.65); c.lineWidth = 1.2; c.beginPath(); for (const z of e.obs) { const l = w.lms[z.id]; c.moveTo(v.X(tp.x), v.Y(tp.y)); c.lineTo(v.X(l.x), v.Y(l.y)); } c.stroke();
    H.dLms(g, v, e.obs.map(z => w.lms[z.id]), g.c.blue, 8);
    H.dPath(g, v, e.drp, g.c.mut, 1.3, [4, 4]); H.dPath(g, v, e.sim.traj.slice(-500), g.c.a('ink', 0.5), 1.2); H.dPath(g, v, e.est.slice(-500), g.c.acc, 1.8);
    H.dRobot(g, v, e.dr, g.c.mut, 0.12, { lw: 1.5 });
    H.dRobot(g, v, tp, g.c.ink, 0.15);
    const mu = { x: e.mu[0], y: e.mu[1], th: e.mu[2] }, st = 2 * sqrt(e.S[2][2]);
    c.fillStyle = g.c.a('acc', 0.12); c.beginPath(); c.moveTo(v.X(mu.x), v.Y(mu.y)); c.arc(v.X(mu.x), v.Y(mu.y), 0.45 * v.s, mu.th - st, mu.th + st); c.closePath(); c.fill();
    H.dEll(g, v, mu.x, mu.y, e.S[0][0], e.S[0][1], e.S[1][1], g.c.acc, 2, g.c.a('acc', 0.12), 2); H.dRobot(g, v, mu, g.c.acc, 0.13, { fill: 'transparent' });
    if (e.ek) { const k = e.ek; H.dEll(g, v, k.mu[0], k.mu[1], k.S[0][0], k.S[0][1], k.S[1][1], g.c.blue, 2, null, 1.5); H.dRobot(g, v, { x: k.mu[0], y: k.mu[1], th: k.mu[2] }, g.c.blue, 0.1, { fill: 'transparent' }); }
    if (e.p.mode === 'ukf' && e.sp) H.dPts(g, v, e.sp, g.c.plum, 2.2);
    const rr = H.rows(s, e.ek ? 3 : 2);
    if (e.ek) { // the spread of the sigma points and the two ellipses are only a few pixels wide on the map
      const b = H.box(g, rr[2], 'Magnified: sigma points and 2σ'), S = e.S, R = 3 * sqrt(max(S[0][0], S[1][1], 1e-6)), k = min(b.w, b.h) / 2 / R, z = { s: k, X: x => b.x + b.w / 2 + (x - mu.x) * k, Y: y => b.y + b.h / 2 - (y - mu.y) * k }, q = e.ek;
      c.save(); c.beginPath(); c.rect(b.x, b.y, b.w, b.h); c.clip(); H.dEll(g, z, q.mu[0], q.mu[1], q.S[0][0], q.S[0][1], q.S[1][1], g.c.blue, 2, null, 1.6); H.dEll(g, z, mu.x, mu.y, S[0][0], S[0][1], S[1][1], g.c.acc, 2, g.c.a('acc', 0.1), 1.8); H.dPts(g, z, this.sig(e).X, g.c.plum, 3.4); c.restore(); H.text(g, `${(100 * R).toFixed(0)} cm`, b.x + b.w, b.y + b.h - 2, { sz: 11.5, col: g.c.mut, al: 'right' });
    }
    H.plot(g, rr[0], [{ d: e.eb.d, c: 'line', w: 1.2 }, { d: e.err.e.d, c: 'acc' }], { title: 'Position error and 2σ bound (m)', lo: 0 });
    if (e.p.mode === 'eif') H.plot(g, rr[1], [{ d: e.ld.d, c: 'blue' }], { title: 'Information content log10 det Ω' });
    else if (e.ek) H.plot(g, rr[1], [{ d: e.gap.d, c: 'blue' }], { title: 'UKF and EKF disagree by (cm)', lo: 0 });
    else H.plot(g, rr[1], [{ d: e.th.d, c: 'acc', band: [e.tb.d.map(x => -x), e.tb.d] }], { title: 'Heading error and ±2σ (deg)' });
  },
  stats(e) { const tp = e.sim.p; return [['Position error', (e.err.e.d.at(-1) * 100 || 0).toFixed(1) + ' cm'], ...(e.ek ? [['EKF on the same data', (100 * hypot(e.ek.mu[0] - tp.x, e.ek.mu[1] - tp.y)).toFixed(1) + ' cm']] : []), ['Heading error', abs(e.th.d.at(-1) || 0).toFixed(1) + '°'], ['RMSE', (e.err.rmse() * 100).toFixed(1) + ' cm'], ['Mean NEES (ideal 3)', H.mean(e.nees).toFixed(2)], ['Filter time', e.ms.toFixed(2) + ' ms']]; },
  leg: e => [['ink', 'True robot'], ['acc', 'Estimate, 2σ ellipse and heading fan'], ['mut', 'Odometry only', 'd'], ['blue', 'Landmarks seen', 's']].concat(e && e.p.mode === 'ukf' ? [['plum', 'Sigma points', 's'], ['blue', 'EKF on the same data, 2σ', 'o']] : []),
});

/* =============== histogram (Markov) grid localisation =============== */
H.eng('gridloc', {
  sim: true, P: { cols: 8, rows: 5, braid: 0.35, res: 0.2, blur: 0.4, sig: 0.15, beams: 12, every: 4, an: 1 },
  init(e) {
    const p = e.p, w = e.w; e.nx = Math.ceil(w.w / p.res); e.ny = Math.ceil(w.h / p.res); const N = e.nx * e.ny; e.b = new Float64Array(N).fill(1 / N);
    e.acc = [0, 0]; e.err = H.err(); e.ent = H.series(); e.ms = 0; e.scan = null; e.G = new H.Grid(w.w, w.h, p.res); e.G.d = new Float32Array(N);
  },
  step(e) {
    const p = e.p, u = e.sim.step(), k = 0.02 * p.an, o = e.sim.odo(u, [k, k * 0.2, k * 0.4, k]), th = e.sim.p.th;
    e.acc[0] += o.v * o.dt * cos(th); e.acc[1] += o.v * o.dt * sin(th);
    if (e.t % p.every) return;
    const t0 = performance.now(), nx = e.nx, ny = e.ny, res = p.res, b = e.b, nb = new Float64Array(nx * ny);
    // motion: shift by accumulated displacement with bilinear splat
    const sx = e.acc[0] / res, sy = e.acc[1] / res, mv = hypot(e.acc[0], e.acc[1]); e.acc = [0, 0];
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const m = b[j * nx + i]; if (m < 1e-12) continue; const x = i + sx, y = j + sy, i0 = floor(x), j0 = floor(y), fx = x - i0, fy = y - j0;
      const put = (ii, jj, ww) => { ii = H.clamp(ii, 0, nx - 1); jj = H.clamp(jj, 0, ny - 1); nb[jj * nx + ii] += m * ww; };
      put(i0, j0, (1 - fx) * (1 - fy)); put(i0 + 1, j0, fx * (1 - fy)); put(i0, j0 + 1, (1 - fx) * fy); put(i0 + 1, j0 + 1, fx * fy);
    }
    // blur with gaussian kernel (motion noise)
    const sg = max(0.35, p.blur * mv / res + 0.25), R = Math.ceil(2.5 * sg), ker = []; for (let q = -R; q <= R; q++) ker.push(exp(-0.5 * (q / sg) ** 2)); const ks = ker.reduce((a, c) => a + c, 0);
    const tmp = new Float64Array(nx * ny);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { let s = 0; for (let q = -R; q <= R; q++) { const ii = H.clamp(i + q, 0, nx - 1); s += nb[j * nx + ii] * ker[q + R]; } tmp[j * nx + i] = s / ks; }
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { let s = 0; for (let q = -R; q <= R; q++) { const jj = H.clamp(j + q, 0, ny - 1); s += tmp[jj * nx + i] * ker[q + R]; } nb[j * nx + i] = s / ks; }
    // measurement: likelihood field on each cell centre, heading assumed known
    const sc = e.scan = e.sim.scan(e.sim.p, p.beams, H.TAU, 3, 0.03), ll = new Float64Array(nx * ny); let mx = -Infinity;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const cx = (i + 0.5) * res, cy = (j + 0.5) * res; let s = 0;
      for (let q = 0; q < sc.z.length; q++) { const z = sc.z[q]; if (!(z < 3)) continue; const a = th + sc.a[q], d = e.w.dist(cx + z * cos(a), cy + z * sin(a)); s += log(0.9 * exp(-d * d / (2 * p.sig * p.sig)) + 0.1); }
      ll[j * nx + i] = s; if (s > mx) mx = s;
    }
    let tot = 0; for (let k2 = 0; k2 < nb.length; k2++) { nb[k2] *= exp(ll[k2] - mx); tot += nb[k2]; }
    let best = 0, H2 = 0; for (let k2 = 0; k2 < nb.length; k2++) { nb[k2] /= tot; if (nb[k2] > nb[best]) best = k2; if (nb[k2] > 1e-15) H2 -= nb[k2] * Math.log2(nb[k2]); }
    e.b = nb; e.best = best; e.ent.push(H2); const bx = (best % nx + 0.5) * res, by = (floor(best / nx) + 0.5) * res; e.err.push(hypot(bx - e.sim.p.x, by - e.sim.p.y));
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
    let m2 = 0; for (const x of nb) if (x > m2) m2 = x; for (let k2 = 0; k2 < nb.length; k2++) e.G.d[k2] = nb[k2] / m2; e.G.ver++;
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, 0, 0, w.w, w.h), A = g.c.rgb.acc, P = g.c.rgb.panel;
    H.dGrid(g, v, e.G, x => { const t = sqrt(x); return [P[0] + (A[0] - P[0]) * t, P[1] + (A[1] - P[1]) * t, P[2] + (A[2] - P[2]) * t, 255]; });
    H.dMaze(g, v, w); if (e.scan) H.dScan(g, v, e.sim.p, e.scan, g.c.blue, true, 0.25);
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.15);
    if (e.best !== undefined) { const c = g.ctx, r = e.p.res; c.strokeStyle = g.c.ink; c.lineWidth = 2; c.strokeRect(v.X((e.best % e.nx) * r), v.Y(floor(e.best / e.nx) * r), r * v.s, r * v.s); }
    const rr = H.rows(s, 2); H.plot(g, rr[0], [{ d: e.ent.d, c: 'acc' }], { title: 'Belief entropy (bits)', lo: 0 }); H.plot(g, rr[1], [{ d: e.err.e.d, c: 'blue' }], { title: 'Error of most likely cell (m)', lo: 0 });
  },
  stats(e) { return [['Cells', (e.nx * e.ny).toLocaleString()], ['Entropy', (e.ent.d.at(-1) ?? Math.log2(e.nx * e.ny)).toFixed(2) + ' bits'], ['Mode error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Update time', e.ms.toFixed(1) + ' ms']]; },
  leg: [['acc', 'Belief (darker = more likely)', 's'], ['ink', 'True robot and best cell'], ['blue', 'LiDAR beams']],
});

/* =============== particle filter: MCL, AMCL, kidnapped robot =============== */
H.eng('pf', {
  sim: true, P: { cols: 8, rows: 5, braid: 0.3, n: 1500, beams: 12, sig: 0.3, an: 1, neff: 0.5, kld: false, nmin: 100, nmax: 4000, eps: 0.05, inject: false, aslow: 0.002, afast: 0.12, every: 3, mode: 'mcl', kid: 0, rmin: 0 },
  init(e) {
    const p = e.p, cap = max(p.nmax, p.n, 100); e.X = new Float64Array(cap); e.Y = new Float64Array(cap); e.T = new Float64Array(cap); e.W = new Float64Array(cap); e.D = new Uint8Array(cap); e.dead = 0; e.scat = 0;
    e.N = p.kld ? p.nmax : p.n; for (let i = 0; i < e.N; i++) this.rand(e, i); e.W.fill(1 / e.N, 0, e.N);
    e.err = H.err(); e.ns = H.series(); e.inj = 0; e.ws = 0; e.wf = 0; e.ms = 0; e.neff = 1; e.scan = null; e.injS = H.series(); e.res = 0; e.kt = -1; e.recs = []; e.nk = 0;
  },
  rand(e, i) { const w = e.w, r = e.r; e.X[i] = r() * w.w; e.Y[i] = r() * w.h; e.T[i] = (r() * 2 - 1) * PI; },
  kidnap(e) { const w = e.w, id = e.r.int(w.C * w.R), c = w.ctr(id); e.sim.p = { x: c.x, y: c.y, th: (e.r() * 2 - 1) * PI }; e.sim.route = []; e.sim.ri = 0; e.kt = e.t; e.nk++; },
  step(e) {
    const p = e.p, r = e.r; if (p.kid > 0 && e.t > 0 && e.t % Math.round(p.kid * 10) === 0) this.kidnap(e);
    const u = e.sim.step(), k = 0.02 * p.an, A = [k, k * 0.2, k * 0.4, k * 1.2], o = e.sim.odo(u, A);
    for (let i = 0; i < e.N; i++) {
      const v = o.v + r.n(sqrt(A[0] * o.v * o.v + A[1] * o.w * o.w) * 1.5 + 0.004), w = o.w + r.n(sqrt(A[2] * o.v * o.v + A[3] * o.w * o.w) * 1.5 + 0.01), h = e.T[i] + w * o.dt / 2;
      const dx = v * o.dt * cos(h), dy = v * o.dt * sin(h), L2 = hypot(dx, dy);
      // map-aware motion: a particle that would pass through a wall or leave the map is impossible, so it is marked dead
      if (!e.D[i] && (!e.w.inside(e.X[i] + dx, e.Y[i] + dy) || (L2 > 1e-6 && e.w.ray(e.X[i], e.Y[i], atan2(dy, dx), L2).d <= L2))) e.D[i] = 1;
      e.X[i] += dx; e.Y[i] += dy; e.T[i] = H.wrap(e.T[i] + w * o.dt);
    }
    let nd = 0; for (let i = 0; i < e.N; i++) nd += e.D[i]; e.dead = nd / e.N;
    if (nd === e.N) { for (let i = 0; i < e.N; i++) this.rand(e, i); e.D.fill(0); e.W.fill(1 / e.N, 0, e.N); e.scat++; }
    if (e.t % p.every) { this.est(e); return; }
    const t0 = performance.now(), sc = e.scan = e.sim.scan(e.sim.p, p.beams, H.TAU, 3.5, 0.03, 0.02), w = e.w, s2 = 2 * p.sig * p.sig;
    let mx = -Infinity; const lw = new Float64Array(e.N); let nb = 0; for (let q = 0; q < sc.z.length; q++) if (sc.z[q] < 3.5) nb++;
    for (let i = 0; i < e.N; i++) {
      const x = e.X[i], y = e.Y[i], th = e.T[i]; let s = 0;
      if (e.D[i] || !w.inside(x, y)) s = -50 * nb; else for (let q = 0; q < sc.z.length; q++) { const z = sc.z[q]; if (!(z < 3.5)) continue; const a = th + sc.a[q], ex = x + z * cos(a), ey = y + z * sin(a), d = w.inside(ex, ey) ? w.dist(ex, ey) : 0.5; s += log(0.92 * exp(-d * d / s2) + 0.08); }
      lw[i] = s; if (s > mx) mx = s;
    }
    let avg = 0, tot = 0; for (let i = 0; i < e.N; i++) { avg += exp(lw[i] / max(nb, 1)); e.W[i] *= exp(lw[i] - mx); tot += e.W[i]; }
    avg /= e.N; for (let i = 0; i < e.N; i++) e.W[i] /= tot || 1;
    if (!e.ws) { e.ws = avg; e.wf = avg; } e.ws += p.aslow * (avg - e.ws); e.wf += p.afast * (avg - e.wf);
    let s2w = 0; for (let i = 0; i < e.N; i++) s2w += e.W[i] * e.W[i]; e.neff = 1 / s2w / e.N;
    const injP = p.inject ? max(p.rmin || 0, 1 - e.wf / e.ws) : 0; e.injS.push(injP * 100);
    if (e.neff < p.neff || p.kld || injP > 0.01 || e.dead > 0.02) this.resample(e, injP);
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0); this.est(e);
  },
  resample(e, injP) {
    // Fixed N: decide how many slots get random particles first (Binomial(target, injP)), then run the low-variance wheel
    // with step 1/M over the remaining M slots, so the whole weight distribution is covered.
    // KLD: the final count is unknown in advance, so particles are drawn independently from the cumulative weights (Fox 2003).
    const p = e.p, r = e.r, N = e.N, cap = e.X.length, X = Float64Array.from(e.X.subarray(0, N)), Y = Float64Array.from(e.Y.subarray(0, N)), T = Float64Array.from(e.T.subarray(0, N));
    const C = new Float64Array(N); let acc = 0; for (let j = 0; j < N; j++) { acc += e.W[j]; C[j] = acc; } if (!(acc > 0)) { for (let j = 0; j < N; j++) C[j] = (j + 1) / N; acc = 1; }
    const pick = u => { let lo = 0, hi = N - 1; u *= acc; while (lo < hi) { const mid = (lo + hi) >> 1; if (C[mid] < u) lo = mid + 1; else hi = mid; } return lo; };
    const put = (n, i) => { e.X[n] = X[i]; e.Y[n] = Y[i]; e.T[n] = T[i]; };
    let n = 0, inj = 0;
    if (p.kld) {
      const bins = new Set(); let target = cap;
      while (n < target && n < cap) {
        if (injP > 0 && r() < injP) { this.rand(e, n); inj++; } else put(n, pick(r()));
        const key = floor(e.X[n] / 0.25) + ',' + floor(e.Y[n] / 0.25) + ',' + floor((e.T[n] + PI) / (10 * D));
        if (!bins.has(key)) { bins.add(key); const k2 = bins.size; if (k2 > 1) { const a = 2 / (9 * (k2 - 1)), zq = 2.326; target = max(p.nmin, Math.ceil((k2 - 1) / (2 * p.eps) * (1 - a + sqrt(a) * zq) ** 3)); } }
        n++;
      }
    } else {
      const target = min(cap, max(10, Math.round(p.n)));
      if (injP > 0) for (let j = 0; j < target; j++) if (r() < injP) inj++;
      const M = target - inj, step = 1 / max(M, 1); let u = r() * step, i = 0;
      for (; n < M; n++, u += step) { while (C[i] < u * acc && i < N - 1) i++; put(n, i); }
      for (; n < target; n++) this.rand(e, n);
    }
    e.N = max(n, 10); e.W.fill(1 / e.N, 0, e.N); e.D.fill(0); e.inj = inj; e.res++;
  },
  est(e) {
    let x = 0, y = 0, cx = 0, cy = 0; for (let i = 0; i < e.N; i++) { const w = e.W[i]; x += w * e.X[i]; y += w * e.Y[i]; cx += w * cos(e.T[i]); cy += w * sin(e.T[i]); }
    e.mu = { x, y, th: atan2(cy, cx) }; let sp = 0; for (let i = 0; i < e.N; i++) sp += e.W[i] * ((e.X[i] - x) ** 2 + (e.Y[i] - y) ** 2); e.spread = sqrt(sp);
    const er = hypot(x - e.sim.p.x, y - e.sim.p.y); e.err.push(er); e.ns.push(e.N); if (e.kt >= 0 && er < 0.3) { e.recs.push((e.t - e.kt) / 10); e.kt = -1; }
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, 0, 0, w.w, w.h), c = g.ctx;
    H.dMaze(g, v, w); if (e.scan) H.dScan(g, v, e.sim.p, e.scan, g.c.blue, true, 0.18);
    const stp = max(1, floor(e.N / 2500)); c.strokeStyle = g.c.a('acc', 0.55); c.lineWidth = 1; c.beginPath(); const L2 = 0.09 * v.s;
    for (let i = 0; i < e.N; i += stp) { const X = v.X(e.X[i]), Y = v.Y(e.Y[i]); c.moveTo(X, Y); c.lineTo(X + L2 * cos(e.T[i]), Y + L2 * sin(e.T[i])); } c.stroke();
    c.fillStyle = g.c.acc; for (let i = 0; i < e.N; i += stp) c.fillRect(v.X(e.X[i]) - 1.2, v.Y(e.Y[i]) - 1.2, 2.4, 2.4);
    H.dPath(g, v, e.sim.traj.slice(-300), g.c.a('ink', 0.4), 1.2); H.dRobot(g, v, e.sim.p, g.c.ink, 0.15);
    if (e.mu && e.spread < 0.6) H.dRobot(g, v, e.mu, g.c.acc, 0.12, { lw: 2.5, fill: 'transparent' });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.err.e.d, c: 'acc' }], { title: 'Error of weighted mean (m)', lo: 0 });
    if (e.p.inject) H.plot(g, rr[1], [{ d: e.injS.d, c: 'blue' }], { title: 'Random particle injection (%)', lo: 0 });
    else H.plot(g, rr[1], [{ d: e.ns.d, c: 'blue' }], { title: 'Particle count', lo: 0 });
  },
  stats(e) { const o = [['Particles', e.N.toLocaleString()], ['Effective N', (e.neff * 100).toFixed(0) + '%'], ['Mean error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['Cloud spread', ((e.spread || 0) * 100).toFixed(0) + ' cm']]; if (e.p.kid > 0 || e.nk) o.push(['Kidnaps / recovered', `${e.nk} / ${e.recs.length}${e.recs.length ? ' (avg ' + H.mean(e.recs).toFixed(1) + ' s)' : ''}`]); else o.push(['Update time', e.ms.toFixed(1) + ' ms']); return o; },
  act: [['Kidnap the robot', (e) => H.E.pf.kidnap(e)], ['Scatter particles', (e) => { for (let i = 0; i < e.N; i++) H.E.pf.rand(e, i); e.D.fill(0); e.W.fill(1 / e.N, 0, e.N); }]],
  leg: [['acc', 'Particles (pose hypotheses)', 's'], ['ink', 'True robot'], ['blue', 'LiDAR beams']],
});

/* =============== error-state Kalman filter (IMU + GPS) =============== */
const R2 = th => [[cos(th), -sin(th)], [sin(th), cos(th)]];
H.eng('eskf', {
  P: { an: 0.05, gn: 0.5, bi: 1, gps: 0.6, grate: 10, est: true },
  truth(t) { const a = 0.15, b = 0.3; return { p: [5 * sin(a * t), 3 * sin(b * t)], v: [5 * a * cos(a * t), 3 * b * cos(b * t)], a: [-5 * a * a * sin(a * t), -3 * b * b * sin(b * t)] }; },
  init(e) {
    const s = this.truth(0), th = atan2(s.v[1], s.v[0]), r = e.r;
    e.bt = { a: [r.n(0.15), r.n(0.15)], g: r.n(1.5) * D }; e.th0 = th;
    e.x = { p: [...s.p], v: [...s.v], th, ba: [0, 0], bg: 0 }; e.ins = { p: [...s.p], v: [...s.v], th };
    e.P = L.eye(8, 0); [0.01, 0.01, 0.01, 0.01, (2 * D) ** 2, 0.04, 0.04, (2 * D) ** 2].forEach((x, i) => e.P[i][i] = x);
    e.tr = []; e.es = []; e.is = []; e.gz = []; e.err = H.err(); e.bgS = H.series(); e.bgE = H.series(); e.bgB = [H.series(), H.series()]; e.thp = th;
  },
  step(e) {
    const p = e.p, r = e.r, sub = 5, dt = 0.02;
    for (let k = 0; k < sub; k++) {
      const t = (e.t * sub + k) * dt, s = this.truth(t), th = atan2(s.v[1], s.v[0]), s2 = this.truth(t + dt), th2 = atan2(s2.v[1], s2.v[0]), om = H.wrap(th2 - th) / dt;
      e.bt.a[0] += r.n(0.002 * p.bi); e.bt.a[1] += r.n(0.002 * p.bi); e.bt.g += r.n(0.02 * D * p.bi);
      const ab = L.mv(L.T(R2(th)), s.a), am = [ab[0] + e.bt.a[0] + r.n(p.an), ab[1] + e.bt.a[1] + r.n(p.an)], gm = om + e.bt.g + r.n(p.gn * D);
      // nominal propagation
      const x = e.x, an = [am[0] - x.ba[0], am[1] - x.ba[1]], Rm = R2(x.th), aw = L.mv(Rm, an);
      x.p[0] += x.v[0] * dt + 0.5 * aw[0] * dt * dt; x.p[1] += x.v[1] * dt + 0.5 * aw[1] * dt * dt; x.v[0] += aw[0] * dt; x.v[1] += aw[1] * dt; x.th = H.wrap(x.th + (gm - x.bg) * dt);
      const I = e.ins, aw2 = L.mv(R2(I.th), am); I.p[0] += I.v[0] * dt; I.p[1] += I.v[1] * dt; I.v[0] += aw2[0] * dt; I.v[1] += aw2[1] * dt; I.th = H.wrap(I.th + gm * dt);
      // error-state covariance: δp, δv, δθ, δba, δbg
      const F = L.eye(8), Ra = [[-sin(x.th), -cos(x.th)], [cos(x.th), -sin(x.th)]], dRa = L.mv(Ra, an);
      F[0][2] = dt; F[1][3] = dt; F[2][4] = dRa[0] * dt; F[3][4] = dRa[1] * dt; F[2][5] = -Rm[0][0] * dt; F[2][6] = -Rm[0][1] * dt; F[3][5] = -Rm[1][0] * dt; F[3][6] = -Rm[1][1] * dt; F[4][7] = -dt;
      const Q = L.z(8); Q[2][2] = Q[3][3] = (p.an * dt) ** 2; Q[4][4] = (p.gn * D * dt) ** 2; Q[5][5] = Q[6][6] = p.est ? (0.002 * p.bi) ** 2 : 0; Q[7][7] = p.est ? (0.02 * D * p.bi) ** 2 : 0;
      e.P = L.sym(L.add(L.mul(L.mul(F, e.P), L.T(F)), Q)); if (!p.est) for (let i = 5; i < 8; i++) for (let j = 0; j < 8; j++) e.P[i][j] = e.P[j][i] = 0;
    }
    const t = (e.t + 1) * sub * dt, s = this.truth(t);
    if ((e.t + 1) % max(1, Math.round(p.grate)) === 0) {
      const z = [s.p[0] + r.n(p.gps), s.p[1] + r.n(p.gps)], x = e.x, S = [[e.P[0][0] + p.gps ** 2, e.P[0][1]], [e.P[1][0], e.P[1][1] + p.gps ** 2]], Si = L.inv(S);
      const K = e.P.map(row => [row[0] * Si[0][0] + row[1] * Si[1][0], row[0] * Si[0][1] + row[1] * Si[1][1]]), nu = [z[0] - x.p[0], z[1] - x.p[1]], dx = K.map(k => k[0] * nu[0] + k[1] * nu[1]);
      x.p[0] += dx[0]; x.p[1] += dx[1]; x.v[0] += dx[2]; x.v[1] += dx[3]; x.th = H.wrap(x.th + dx[4]); if (p.est) { x.ba[0] += dx[5]; x.ba[1] += dx[6]; x.bg += dx[7]; }
      const KH = L.z(8); for (let i = 0; i < 8; i++) { KH[i][0] = K[i][0]; KH[i][1] = K[i][1]; } e.P = L.sym(L.mul(L.sub(L.eye(8), KH), e.P));
      e.gz.push({ x: z[0], y: z[1], t: e.t }); if (e.gz.length > 30) e.gz.shift();
    }
    e.tr.push({ x: s.p[0], y: s.p[1] }); e.es.push({ x: e.x.p[0], y: e.x.p[1] }); e.is.push({ x: e.ins.p[0], y: e.ins.p[1] }); if (e.tr.length > 700) { e.tr.shift(); e.es.shift(); e.is.shift(); }
    e.err.push(hypot(e.x.p[0] - s.p[0], e.x.p[1] - s.p[1])); e.bgS.push(e.bt.g / D); e.bgE.push(e.x.bg / D); const b = 2 * sqrt(e.P[7][7]) / D; e.bgB[0].push(e.x.bg / D - b); e.bgB[1].push(e.x.bg / D + b);
    if (e.t > 3000) this.init(e), e.t = 0;
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.34), v = H.view(m, -7, -4.5, 7, 4.5), c = g.ctx;
    c.strokeStyle = g.c.faint; c.lineWidth = 1; c.beginPath(); for (let i = -7; i <= 7; i++) { c.moveTo(v.X(i), v.Y(-4.5)); c.lineTo(v.X(i), v.Y(4.5)); } for (let j = -4; j <= 4; j++) { c.moveTo(v.X(-7), v.Y(j)); c.lineTo(v.X(7), v.Y(j)); } c.stroke();
    c.save(); c.beginPath(); c.rect(m.x, m.y, m.w, m.h); c.clip(); H.dPath(g, v, e.is, g.c.mut, 1.3, [4, 4]); c.restore();
    H.dPath(g, v, e.tr, g.c.ink, 1.4); H.dPath(g, v, e.es, g.c.acc, 2);
    for (const z of e.gz) { c.fillStyle = g.c.a('blue', 0.25 + 0.75 * max(0, 1 - (e.t - z.t) / 250)); c.beginPath(); c.arc(v.X(z.x), v.Y(z.y), 3, 0, H.TAU); c.fill(); }
    const x = e.x; H.dEll(g, v, x.p[0], x.p[1], e.P[0][0], e.P[0][1], e.P[1][1], g.c.acc, 2, g.c.a('acc', 0.12)); H.dRobot(g, v, { x: x.p[0], y: x.p[1], th: x.th }, g.c.acc, 0.2, { fill: 'transparent' });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.bgS.d, c: 'ink', w: 1.4 }, { d: e.bgE.d, c: 'acc', band: [e.bgB[0].d, e.bgB[1].d] }], { title: 'Gyro bias: true vs estimated (°/s)' });
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0 });
  },
  stats(e) { return [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(0) + ' cm'], ['RMSE', (e.err.rmse() * 100).toFixed(0) + ' cm'], ['Gyro bias true', (e.bt.g / D).toFixed(2) + '°/s'], ['Gyro bias est.', (e.x.bg / D).toFixed(2) + '°/s']]; },
  leg: [['ink', 'True path'], ['acc', 'ESKF estimate'], ['mut', 'IMU integration only', 'd'], ['blue', 'GPS fixes', 's']],
});

/* =============== invariant EKF vs EKF: uncertainty propagation =============== */
const se2exp = (X, xi) => { const [rx, ry, ph] = xi; let tx, ty; if (abs(ph) < 1e-6) { tx = rx; ty = ry; } else { const s = sin(ph) / ph, c = (1 - cos(ph)) / ph; tx = s * rx - c * ry; ty = c * rx + s * ry; } const cth = cos(X.th), sth = sin(X.th); return { x: X.x + cth * tx - sth * ty, y: X.y + sth * tx + cth * ty, th: H.wrap(X.th + ph) }; };
const se2log = (X, Y) => { const d = H.rel(X, Y), ph = d.th; if (abs(ph) < 1e-6) return [d.x, d.y, ph]; const s = sin(ph) / ph, c = (1 - cos(ph)) / ph, det = s * s + c * c; return [(s * d.x + c * d.y) / det, (-c * d.x + s * d.y) / det, ph]; };
H.eng('banana', {
  P: { sth: 25, v: 1, w: 0.15, T: 60, qn: 0.05, gps: true },
  init(e) {
    const p = e.p, r = e.r; e.k = 0; e.hold = 0; e.np = 600; e.pts = [];
    for (let i = 0; i < e.np; i++) e.pts.push({ x: r.n(0.04), y: r.n(0.04), th: r.n(p.sth * D), w: 1 });
    e.mu = { x: 0, y: 0, th: 0 }; e.S = L.eye(3, 0.0016); e.S[2][2] = (p.sth * D) ** 2; e.Pi = L.cp(e.S); e.X = { ...e.mu }; e.ne = H.series(); e.ni = H.series(); e.upd = false; e.zz = null;
  },
  step(e) {
    const p = e.p, r = e.r, dt = 0.1;
    if (e.k >= p.T) { if (++e.hold > 40) this.init(e); return; }
    e.k++; const v = p.v, w = p.w, q = p.qn;
    for (const s of e.pts) { const n = H.motion(s, v + r.n(q), w + r.n(q), dt); s.x = n.x; s.y = n.y; s.th = n.th; }
    const { G, V } = motJ([e.mu.x, e.mu.y, e.mu.th], { v, w, dt }), M = [[q * q, 0], [0, q * q]];
    e.S = L.sym(L.add(L.mul(L.mul(G, e.S), L.T(G)), L.mul(L.mul(V, M), L.T(V)))); const m2 = H.motion(e.mu, v, w, dt); e.mu = m2;
    // invariant: X <- X Exp(u dt); P <- Phi P Phi^T + Q, Phi = I - ad_u dt
    e.X = H.motion(e.X, v, w, dt); const Phi = [[1, w * dt, 0], [-w * dt, 1, v * dt], [0, 0, 1]];
    e.Pi = L.sym(L.add(L.mul(L.mul(Phi, e.Pi), L.T(Phi)), [[(q * dt) ** 2, 0, 0], [0, 0, 0], [0, 0, (q * dt) ** 2]]));
    if (p.gps && e.k === Math.round(p.T / 2)) this.gps(e);
    this.nees(e);
  },
  gps(e) {
    const r = e.r, sg = 0.25, k = e.r.int(e.np), tru = { x: 0, y: 0 }; let sx = 0, sy = 0; for (const s of e.pts) { sx += s.x; sy += s.y; } tru.x = sx / e.np; tru.y = sy / e.np;
    const ref = e.pts[k], z = [ref.x + r.n(sg), ref.y + r.n(sg)]; e.zz = z;
    // particles: weight and resample
    const ws = e.pts.map(s => exp(-((s.x - z[0]) ** 2 + (s.y - z[1]) ** 2) / (2 * sg * sg))), tot = ws.reduce((a, b) => a + b, 0), np = []; let c = ws[0] / tot, i = 0, u = r() / e.np;
    for (let j = 0; j < e.np; j++) { while (u > c && i < e.np - 1) { i++; c += ws[i] / tot; } const s = e.pts[i]; np.push({ x: s.x + r.n(0.005), y: s.y + r.n(0.005), th: s.th + r.n(0.002), w: 1 }); u += 1 / e.np; } e.pts = np;
    const Rm = [[sg * sg, 0], [0, sg * sg]];
    // EKF update
    { const Hm = [[1, 0, 0], [0, 1, 0]], Ht = L.T(Hm), S = L.add(L.mul(L.mul(Hm, e.S), Ht), Rm), K = L.mul(L.mul(e.S, Ht), L.inv(S)), nu = [z[0] - e.mu.x, z[1] - e.mu.y];
      e.mu = { x: e.mu.x + K[0][0] * nu[0] + K[0][1] * nu[1], y: e.mu.y + K[1][0] * nu[0] + K[1][1] * nu[1], th: H.wrap(e.mu.th + K[2][0] * nu[0] + K[2][1] * nu[1]) }; e.S = L.sym(L.mul(L.sub(L.eye(3), L.mul(K, Hm)), e.S)); }
    // invariant update (left-invariant error, body-frame innovation)
    { const c = cos(e.X.th), s = sin(e.X.th), dz = [c * (z[0] - e.X.x) + s * (z[1] - e.X.y), -s * (z[0] - e.X.x) + c * (z[1] - e.X.y)], Hm = [[1, 0, 0], [0, 1, 0]], Ht = L.T(Hm), S = L.add(L.mul(L.mul(Hm, e.Pi), Ht), Rm), K = L.mul(L.mul(e.Pi, Ht), L.inv(S));
      const xi = K.map(k2 => k2[0] * dz[0] + k2[1] * dz[1]); e.X = se2exp(e.X, xi); e.Pi = L.sym(L.mul(L.sub(L.eye(3), L.mul(K, Hm)), e.Pi)); }
  },
  nees(e) {
    const Si = L.inv(e.S), Pi = L.inv(e.Pi); let a = 0, b = 0;
    for (const s of e.pts) { const d = [s.x - e.mu.x, s.y - e.mu.y, H.wrap(s.th - e.mu.th)], x = se2log(e.X, s); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) { a += d[i] * Si[i][j] * d[j]; b += x[i] * Pi[i][j] * x[j]; } }
    e.ne.push(a / e.pts.length); e.ni.push(b / e.pts.length);
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3); let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; for (const p of e.pts) { x0 = min(x0, p.x); x1 = max(x1, p.x); y0 = min(y0, p.y); y1 = max(y1, p.y); }
    const span = max(x1 - x0, y1 - y0, 2) * 0.62, cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, v = H.view(m, cx - span, cy - span, cx + span, cy + span, 16), c = g.ctx;
    c.fillStyle = g.c.a('ink', 0.45); for (const p of e.pts) c.fillRect(v.X(p.x) - 1.3, v.Y(p.y) - 1.3, 2.6, 2.6);
    // invariant uncertainty: samples mapped through the exponential
    const Lm = chol3(e.Pi), r = H.rng(5); c.fillStyle = g.c.a('blue', 0.5);
    for (let i = 0; i < 500; i++) { const n = [r.n(), r.n(), r.n()], xi = [0, 1, 2].map(a => Lm[a][0] * n[0] + Lm[a][1] * n[1] + Lm[a][2] * n[2]), q = se2exp(e.X, xi); c.fillRect(v.X(q.x) - 1, v.Y(q.y) - 1, 2, 2); }
    // invariant 2σ outline in the (lateral, heading) plane
    c.strokeStyle = g.c.blue; c.lineWidth = 2; c.beginPath(); for (let k = 0; k <= 120; k++) { const a = k / 120 * H.TAU, n = [0, 2 * cos(a), 2 * sin(a)], xi = [0, 1, 2].map(q => Lm[q][1] * n[1] + Lm[q][2] * n[2]), q2 = se2exp(e.X, xi); k ? c.lineTo(v.X(q2.x), v.Y(q2.y)) : c.moveTo(v.X(q2.x), v.Y(q2.y)); } c.stroke();
    H.dEll(g, v, e.mu.x, e.mu.y, e.S[0][0], e.S[0][1], e.S[1][1], g.c.acc, 2, g.c.a('acc', 0.08), 2.2);
    if (e.zz) { c.strokeStyle = g.c.ink; c.lineWidth = 2; const X = v.X(e.zz[0]), Y = v.Y(e.zz[1]); c.beginPath(); c.moveTo(X - 7, Y - 7); c.lineTo(X + 7, Y + 7); c.moveTo(X + 7, Y - 7); c.lineTo(X - 7, Y + 7); c.stroke(); }
    H.text(g, `t = ${(e.k * 0.1).toFixed(1)} s`, m.x + 12, m.y + 22, { col: g.c.mut });
    H.plot(g, s, [{ d: e.ne.d, c: 'acc', l: 'EKF' }, { d: e.ni.d, c: 'blue', l: 'Invariant EKF' }, { d: e.ne.d.map(() => 3), c: 'mut', w: 1, dash: [4, 4] }], { title: 'Mean NEES of true samples (ideal 3)', lo: 0, lab: true });
  },
  stats(e) { return [['Time', (e.k * 0.1).toFixed(1) + ' s'], ['EKF NEES', (e.ne.d.at(-1) || 0).toFixed(1)], ['Invariant NEES', (e.ni.d.at(-1) || 0).toFixed(1)], ['Heading σ (start)', e.p.sth + '°']]; },
  leg: [['ink', 'True distribution (samples)', 's'], ['acc', 'EKF 2σ ellipse'], ['blue', 'Invariant EKF 2σ (mapped through Exp)']],
});

/* =============== multi-hypothesis tracking (1D corridor with doors) =============== */
H.eng('mht', {
  P: { kmax: 12, prune: 0.005, merge: 0.25, pf: 0.02, pd: 0.9, on: 0.03 },
  init(e) {
    const r = e.r; e.Lc = 24; e.doors = [2, 3.2, 9, 13.5, 14.7, 19.5]; e.x = r() * e.Lc; e.v = 0.35; e.hs = []; e.id = 0; e.hist = [];
    for (let k = 0; k < 12; k++) e.hs.push({ m: (k + 0.5) * e.Lc / 12, s2: (e.Lc / 24) ** 2, w: 1 / 12, id: e.id++, tr: [] });
    e.det = false; e.err = H.err(); e.cnt = H.series(); e.last = -9;
  },
  rd(a, b, Lc) { let d = (a - b) % Lc; if (d > Lc / 2) d -= Lc; if (d < -Lc / 2) d += Lc; return d; },
  step(e) {
    const p = e.p, r = e.r, dt = 0.1, Lc = e.Lc, mv = e.v * dt, od = mv + r.n(p.on * mv + 0.002);
    e.x = (e.x + mv + Lc) % Lc;
    for (const h of e.hs) { h.m = (h.m + od + Lc) % Lc; h.s2 += (p.on * mv) ** 2 + 1e-5; }
    const near = e.doors.some(d => abs(this.rd(e.x, d, Lc)) < 0.3); let det = near ? r() < p.pd * 0.35 : r() < p.pf * 0.1;
    if (det && e.t - e.last < 6) det = false; if (det) e.last = e.t; e.det = det;
    const sr = 0.25, out = [];
    if (det) {
      for (const h of e.hs) {
        for (const d of e.doors) { const nu = this.rd(d, h.m, Lc), S = h.s2 + sr * sr; if (nu * nu / S > 9) continue; const K = h.s2 / S; out.push({ m: (h.m + K * nu + Lc) % Lc, s2: (1 - K) * h.s2, w: h.w * p.pd * H.gpdf(nu, 0, sqrt(S)), id: e.id++, tr: h.tr.slice(-150), par: h.id }); }
        out.push({ ...h, w: h.w * max(p.pf, 1e-3) * 0.15, tr: h.tr.slice(-150) }); // clutter branch, floored so a 0 false-alarm rate cannot zero every weight
      }
      // if no branch keeps any weight (nothing gated and no clutter mass), treat the detection as clutter and keep the old hypotheses
      const wo = out.reduce((q, h) => q + h.w, 0); if (out.length && wo > 0 && isFinite(wo)) e.hs = out;
    } else {
      for (const h of e.hs) { let pa = 0; const s = sqrt(h.s2 + 0.01); for (const d of e.doors) { const z = this.rd(d, h.m, Lc); pa += 0.5 * (erf((z + 0.3) / (s * Math.SQRT2)) - erf((z - 0.3) / (s * Math.SQRT2))); } h.w *= max(0.02, 1 - p.pd * 0.35 * min(1, pa)); }
    }
    let tot = e.hs.reduce((a, h) => a + h.w, 0) || 1; e.hs.forEach(h => h.w /= tot);
    // merge close hypotheses (moment matching), prune, cap
    e.hs.sort((a, b) => b.w - a.w); const mg = [];
    for (const h of e.hs) { const o = mg.find(q => abs(this.rd(q.m, h.m, Lc)) < p.merge); if (o && o.w + h.w > 0) { const W = o.w + h.w, dm = this.rd(h.m, o.m, Lc), m = o.m + dm * h.w / W; o.s2 = (o.w * (o.s2 + (m - o.m) ** 2) + h.w * (h.s2 + (o.m + dm - m) ** 2)) / W; o.m = (m + Lc) % Lc; o.w = W; } else mg.push(h); }
    e.hs = mg.filter((h, i) => i === 0 || h.w > p.prune).slice(0, p.kmax); tot = e.hs.reduce((a, h) => a + h.w, 0); const uni = !(tot > 0); e.hs.forEach(h => { h.w = uni ? 1 / e.hs.length : h.w / tot; h.tr.push([e.t, h.m]); if (h.tr.length > 200) h.tr.shift(); });
    const b = e.hs[0]; e.err.push(abs(this.rd(b.m, e.x, Lc))); e.cnt.push(e.hs.length); e.hist.push([e.t, e.x]); if (e.hist.length > 200) e.hist.shift();
  },
  draw(e, g) {
    const c = g.ctx, W = g.W, Hh = g.H, pad = 30, Lc = e.Lc, X = x => pad + (W - 2 * pad) * x / Lc, top = 26, ch = 38;
    c.fillStyle = g.c.faint; c.fillRect(pad, top, W - 2 * pad, ch); c.fillStyle = g.c.a('ink', 0.85); for (const d of e.doors) c.fillRect(X(d - 0.3), top, X(0.6) - pad, ch);
    H.text(g, 'Ring corridor: doors look identical, so one detection fits many places', pad, top - 8, { col: g.c.mut, sz: 13 });
    c.fillStyle = g.c.acc; c.beginPath(); c.arc(X(e.x), top + ch / 2, 8, 0, H.TAU); c.fill(); if (e.det) { c.strokeStyle = g.c.blue; c.lineWidth = 3; c.beginPath(); c.arc(X(e.x), top + ch / 2, 14, 0, H.TAU); c.stroke(); }
    const y0 = top + ch + 16, gh = (Hh - y0) * 0.4, base = y0 + gh;
    c.strokeStyle = g.c.line; c.beginPath(); c.moveTo(pad, base); c.lineTo(W - pad, base); c.stroke();
    let mxh = 0; const pd = (h, x) => h.w * exp(-0.5 * this.rd(x, h.m, Lc) ** 2 / h.s2) / sqrt(h.s2); for (const h of e.hs) mxh = max(mxh, pd(h, h.m));
    e.hs.forEach((h, i) => { c.strokeStyle = i === 0 ? g.c.acc : g.c.a('blue', 0.35 + 0.65 * h.w); c.lineWidth = i === 0 ? 2.5 : 1.5; c.beginPath(); for (let k = 0; k <= 300; k++) { const x = k / 300 * Lc, y = base - (gh - 6) * pd(h, x) / mxh; k ? c.lineTo(X(x), y) : c.moveTo(X(x), y); } c.stroke(); });
    H.text(g, 'Hypotheses (height = weight × density)', pad, y0 + 4, { col: g.c.mut, sz: 13 });
    const ty = base + 26, th = Hh - ty - 14, T0 = e.t - 200, Tx = t => pad + (W - 2 * pad) * (t - T0) / 200; H.text(g, 'Hypothesis tracks over time (position vs time, newest at right)', pad, ty - 6, { col: g.c.mut, sz: 13 });
    const Y = x => ty + th * x / Lc; c.strokeStyle = g.c.line; c.strokeRect(pad, ty, W - 2 * pad, th);
    c.strokeStyle = g.c.a('ink', 0.5); c.lineWidth = 1.5; c.setLineDash([3, 3]); c.beginPath(); let pv = null; for (const [t, x] of e.hist) { if (pv && abs(x - pv) > Lc / 2) c.moveTo(Tx(t), Y(x)); else if (pv === null) c.moveTo(Tx(t), Y(x)); else c.lineTo(Tx(t), Y(x)); pv = x; } c.stroke(); c.setLineDash([]);
    e.hs.forEach((h, i) => { c.strokeStyle = i === 0 ? g.c.acc : g.c.a('blue', 0.3 + 0.7 * h.w); c.lineWidth = i === 0 ? 2.2 : 1.2; c.beginPath(); let q = null; for (const [t, x] of h.tr) { if (t < T0) continue; if (q === null || abs(x - q) > Lc / 2) c.moveTo(Tx(t), Y(x)); else c.lineTo(Tx(t), Y(x)); q = x; } c.stroke(); });
  },
  stats(e) { return [['Hypotheses', e.hs.length], ['Best weight', (e.hs[0].w * 100).toFixed(0) + '%'], ['Best error', (e.err.e.d.at(-1) || 0).toFixed(2) + ' m']]; },
  leg: [['acc', 'Robot and best hypothesis'], ['blue', 'Other hypotheses'], ['ink', 'Doors and true track', 'd']],
});
function erf(x) { const s = x < 0 ? -1 : 1; x = abs(x); const t = 1 / (1 + 0.3275911 * x), y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * exp(-x * x); return s * y; }
H.erf = erf;
})();
