/* eng-global.js: GNSS (SPP, DGPS, RTK), beacon ranging, fiducial markers, HMM map matching, wheel and inertial dead reckoning */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot, round } = Math;
const TAU = H.TAU, D = PI / 180, L = H.L;
const log10 = Math.log10;

// log-log plot: series [{x:[], y:[], c}], refs: [{p: exponent, l: label}]
H.loglog = (g, r, series, o = {}) => {
  const b = H.box(g, r, o.title), c = g.ctx; if (b.w < 40 || b.h < 30) return;
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const s of series) for (let i = 0; i < s.x.length; i++) { const x = s.x[i], y = s.y[i]; if (!(x > 0) || !(y > 0)) continue; x0 = min(x0, x); x1 = max(x1, x); y0 = min(y0, y); y1 = max(y1, y); }
  if (!isFinite(x0)) return; const lx0 = floor(log10(x0)), lx1 = max(lx0 + 1, ceil(log10(x1))), ly0 = floor(log10(max(y0, o.ymin || 1e-4))), ly1 = max(ly0 + 1, ceil(log10(y1)));
  const X = x => b.x + 34 + (b.w - 40) * (log10(x) - lx0) / (lx1 - lx0), Y = y => b.y + b.h - 14 - (b.h - 20) * (log10(y) - ly0) / (ly1 - ly0);
  c.save(); c.strokeStyle = g.c.faint; c.lineWidth = 1; c.beginPath(); for (let k = lx0; k <= lx1; k++) { c.moveTo(X(10 ** k), b.y + 4); c.lineTo(X(10 ** k), b.y + b.h - 14); } for (let k = ly0; k <= ly1; k++) { c.moveTo(b.x + 34, Y(10 ** k)); c.lineTo(b.x + b.w - 6, Y(10 ** k)); } c.stroke();
  const lab = v => v >= 1000 ? (v / 1000) + 'k' : v >= 1 ? String(v) : v >= 0.01 ? String(+v.toFixed(2)) : v.toExponential(0);
  for (let k = ly0; k <= ly1; k++) H.text(g, lab(10 ** k), b.x + 30, Y(10 ** k) + 4, { sz: 11, col: g.c.mut, al: 'right' });
  for (let k = lx0; k <= lx1; k++) H.text(g, lab(10 ** k), X(10 ** k), b.y + b.h - 2, { sz: 11, col: g.c.mut, al: 'center' });
  c.beginPath(); c.rect(b.x + 34, b.y + 2, b.w - 38, b.h - 14); c.clip();
  for (const rf of o.refs || []) { const xa = x0, ya = rf.y0 ?? y0 * 2, xb = 10 ** lx1, yb = ya * (xb / xa) ** rf.p; c.strokeStyle = g.c.a('mut', 0.7); c.setLineDash([4, 4]); c.beginPath(); c.moveTo(X(xa), Y(ya)); c.lineTo(X(xb), Y(yb)); c.stroke(); c.setLineDash([]); const xl = 10 ** (lx0 + (lx1 - lx0) * 0.82), yl = ya * (xl / xa) ** rf.p; H.text(g, rf.l, X(xl) + 3, Y(yl) - 3, { sz: 11, col: g.c.mut }); }
  for (const s of series) { c.strokeStyle = g.c[s.c] || s.c; c.lineWidth = s.w || 2; c.beginPath(); let st = false; for (let i = 0; i < s.x.length; i++) { if (!(s.x[i] > 0) || !(s.y[i] > 0)) continue; const px = X(s.x[i]), py = Y(max(s.y[i], 10 ** ly0)); st ? c.lineTo(px, py) : c.moveTo(px, py); st = true; } c.stroke(); }
  c.restore(); if (o.xl) H.text(g, o.xl, b.x + b.w - 4, b.y + 12, { sz: 11, col: g.c.mut, al: 'right' });
};

/* =============== GNSS: single point, differential, RTK float and fixed =============== */
const LAM = 0.1903; // GPS L1 wavelength (m)
const of = el => 1 / sqrt(1 - (0.95 * cos(el)) ** 2); // ionospheric thin-shell mapping
H.eng('gnss', {
  P: { mode: 'rtk', nsat: 9, mask: 10, mp: 1, base: 2, ratio: 3, iono: 5, sky: 'open' },
  init(e) {
    const r = e.r, N = 14; e.S = [];
    for (let i = 0; i < N; i++) e.S.push({ id: i + 1, az: (i / N) * 360 + r.u(-10, 10), el: 8 + 74 * r() ** 0.8, daz: r.n(0.08), del: r.n(0.05), orb: 0, atm: 0, mpc: 0, mpp: 0, mpb: 0, ia: r.int(4000) - 2000, nr: r.n(1), refl: r.u(4, 25) });
    e.hist = []; e.errS = H.series(); e.aux = H.series(); e.kf = null; e.fixT = null; e.status = '–'; e.ok = true; e.ratioV = 0; e.used = 0; e.hdop = 0; e.wrong = 0; e.fixes = 0;
  },
  vis(e, s) { const p = e.p; if (s.el < p.mask) return 0; if (p.sky === 'urban' && s.el < 50 && ((s.az % 180) > 50 && (s.az % 180) < 130)) return s.refl > 12 ? 2 : 0; return 1; },
  step(e) {
    const p = e.p, r = e.r, gm = (x, sd, tau) => x * (1 - 1 / tau) + r.n(sd * sqrt(2 / tau));
    for (const s of e.S) { s.az = (s.az + s.daz + 360) % 360; s.el = H.clamp(s.el + s.del, -5, 88); if (s.el < 0 || s.el > 87.5) s.del = -s.del; const sf = 0.2 + 1.5 * exp(-s.el / 15); s.orb = gm(s.orb, 1, 300); s.atm = gm(s.atm, 1, 200); s.mpc = gm(s.mpc, sf * 0.6, 20); s.mpp = gm(s.mpp, sf * 0.004, 20); s.mpb = gm(s.mpb, 0.3 * sf * 0.6, 20); }
    const vs = e.S.slice(0, p.nsat).filter(s => this.vis(e, s)); e.used = vs.length; e.vs = vs;
    if (vs.length < 4) { e.status = 'No fix (fewer than 4 satellites)'; e.ok = false; e.errS.push(NaN); return; }
    const u = s => { const a = s.az * D, el = s.el * D; return [cos(el) * sin(a), cos(el) * cos(a), sin(el)]; };
    const M = p.mode, el = s => s.el * D, wts = vs.map(s => 1 / (0.3 + 1.2 * exp(-s.el / 15)) ** 2);
    let err;
    if (M === 'spp' || M === 'dgps') {
      const eps = vs.map(s => { const nl = this.vis(e, s) === 2 ? s.refl : 0, mp = s.mpc * p.mp + r.n(0.3 * (1 + exp(-s.el / 15))) + nl;
        if (M === 'spp') return s.orb + 0.5 * p.iono * of(el(s)) * (1 + 0.3 * s.atm) + 0.1 * 2.4 / sin(el(s)) * (1 + 0.3 * s.atm) + mp;
        return mp - s.mpb * p.mp - r.n(0.2) + (p.iono * of(el(s)) + 2.4 / sin(el(s))) * s.atm * 0.0005 * p.base; });
      const G = vs.map(s => { const q = u(s); return [-q[0], -q[1], -q[2], 1]; }), W = wts;
      const N2 = L.z(4), b = new Float64Array(4); for (let i = 0; i < vs.length; i++) for (let a = 0; a < 4; a++) { b[a] += G[i][a] * W[i] * eps[i]; for (let c = 0; c < 4; c++) N2[a][c] += G[i][a] * W[i] * G[i][c]; }
      const Ni = L.inv(N2), dx = L.mv(Ni, Array.from(b)); err = [dx[0], dx[1]];
      const Nu = L.z(4); for (const g2 of G) for (let a = 0; a < 4; a++) for (let c = 0; c < 4; c++) Nu[a][c] += g2[a] * g2[c]; const Q = L.inv(Nu); e.hdop = sqrt(max(0, Q[0][0] + Q[1][1]));
      e.status = M === 'spp' ? 'Single point (SPP)' : 'Differential (DGPS)'; e.kind = M;
    } else err = this.rtk(e, vs, u);
    e.ok = true; const he = hypot(err[0], err[1]); e.errS.push(log10(max(he, 1e-3))); e.hist.push({ dx: err[0], dy: err[1], k: e.kind }); if (e.hist.length > 400) e.hist.shift(); e.he = he;
  },
  rtk(e, vs, u) {
    const p = e.p, r = e.r, keep = e.kf && vs.find(s => s.id === e.kf.ref && s.el > 25), ref = keep || vs.reduce((a, b) => (b.el > a.el ? b : a)), oth = vs.filter(s => s !== ref), n = oth.length, key = ref.id + ':' + oth.map(s => s.id).join(',');
    // rebuild the filter when the reference satellite changes; add new ambiguity states for rising satellites
    // double-difference code and phase; the true rover position is the origin, so the state holds errors
    const uR = u(ref), dd = (s, k) => { const q = u(s); return [-(q[0] - uR[0]), -(q[1] - uR[1]), -(q[2] - uR[2])]; };
    const sdC = s => { const nl = this.vis(e, s) === 2 ? s.refl : 0, sf = 1 + exp(-s.el / 15); return s.mpc * p.mp + r.n(0.6 * sf) - s.mpb * p.mp - r.n(0.3) + nl + (p.iono * of(s.el * D) + 2.4 / sin(s.el * D)) * s.atm * 0.0005 * p.base; };
    const sdP = s => { const nl = this.vis(e, s) === 2 ? 0.03 * s.refl / 25 : 0, sf = 1 + exp(-s.el / 15); return s.mpp * p.mp + r.n(0.002 * sf) - r.n(0.0015) + nl - (p.iono * of(s.el * D)) * s.atm * 0.0005 * p.base; };
    const cR = sdC(ref), pR = sdP(ref), z = [], Hm = [], vC = [], vP = [], amb = [];
    for (const s of oth) { z.push(sdC(s) - cR); const g2 = dd(s); Hm.push([...g2, ...new Array(n).fill(0)]); }
    oth.forEach((s, i) => { z.push(sdP(s) - pR + LAM * (s.ia - ref.ia)); const g2 = dd(s), row = [...g2, ...new Array(n).fill(0)]; row[3 + i] = LAM; Hm.push(row); amb.push(s.ia - ref.ia); });
    // (re)build the state: a new reference resets everything; a rising satellite gets a geometry-free ambiguity guess
    if (!e.kf || e.kf.ref !== ref.id) e.kf = { ref: ref.id, ids: [], x: [0, 0, 0], P: L.eye(3, 100) };
    const kf = e.kf; if (kf.ids.join(',') !== oth.map(s => s.id).join(',')) {
      const nx = [kf.x[0], kf.x[1], kf.x[2]], idx = [0, 1, 2]; oth.forEach((s, i) => { const j = kf.ids.indexOf(s.id); nx.push(j >= 0 ? kf.x[3 + j] : (z[n + i] - z[i]) / LAM); idx.push(j >= 0 ? 3 + j : -1); });
      const NP = L.z(3 + n); for (let a = 0; a < 3 + n; a++) for (let c = 0; c < 3 + n; c++) NP[a][c] = idx[a] >= 0 && idx[c] >= 0 ? kf.P[idx[a]][idx[c]] : (a === c ? (2 / LAM) ** 2 : 0);
      kf.ids = oth.map(s => s.id); kf.x = nx; kf.P = NP;
    }
    const m = 3 + n; for (let a = 0; a < 3; a++) kf.P[a][a] += 4; // kinematic rover: position re-estimated every epoch
    const sc = s => (0.6 + 1.2 * exp(-s.el / 15)) ** 2, sp = s => (0.003 * (1 + exp(-s.el / 15))) ** 2, R = L.z(2 * n);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { R[i][j] = (i === j ? sc(oth[i]) : 0) + sc(ref); R[n + i][n + j] = (i === j ? sp(oth[i]) : 0) + sp(ref); }
    // the filter state is the error of the estimate relative to the truth, so the innovation is z - H x
    const Hx = Hm.map(row => row.reduce((s2, v, k) => s2 + v * kf.x[k], 0)), y = z.map((v, i) => v - Hx[i]);
    const PHt = L.mul(kf.P, L.T(Hm)), S = L.add(L.mul(Hm, PHt), R), K = L.mul(PHt, L.inv(S)), dx = L.mv(K, y);
    kf.x = kf.x.map((v, i) => v + dx[i]); kf.P = L.sym(L.mul(L.sub(L.eye(m), L.mul(K, Hm)), kf.P));
    // integer ambiguity resolution: rounding + ratio test against the best single-ambiguity alternative
    const ah = kf.x.slice(3), Qa = kf.P.slice(3).map(rw => Array.from(rw).slice(3)), Qi = L.inv(Qa), om = zz => { const d = ah.map((v, i) => v - zz[i]); let s2 = 0; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) s2 += d[i] * Qi[i][j] * d[j]; return s2; };
    // integer bootstrapping (sequential conditional rounding, most precise first); alternatives branch at each step
    const ord = [...Array(n).keys()].sort((i, j) => Qa[i][i] - Qa[j][j]), boot = flip => { const zz = new Array(n).fill(0), done = [];
      for (let q = 0; q < n; q++) { const i = ord[q]; let c = ah[i]; if (done.length) { const QI = done.map(a2 => done.map(b2 => Qa[a2][b2])), qi = done.map(a2 => Qa[i][a2]), w2 = L.mv(L.inv(QI), done.map(a2 => ah[a2] - zz[a2])); c -= qi.reduce((s2, v, k2) => s2 + v * w2[k2], 0); } const rr = round(c); zz[i] = q === flip ? rr + (c > rr ? 1 : -1) : rr; done.push(i); }
      return zz; };
    const zb = boot(-1), o1 = om(zb); let o2 = Infinity; for (let q = 0; q < n; q++) o2 = min(o2, om(boot(q)));
    e.ratioV = o2 / max(o1, 1e-9); e.aux.push(min(e.ratioV, 20)); const pe = [kf.x[0], kf.x[1]];
    if (n >= 3 && e.ratioV > p.ratio) {
      const Qra = kf.P.slice(0, 3).map(rw => Array.from(rw).slice(3)), corr = L.mv(L.mul(Qra, Qi), ah.map((v, i) => v - zb[i])), fx = [kf.x[0] - corr[0], kf.x[1] - corr[1]];
      const right = zb.every((v, i) => v === amb[i]); e.status = right ? 'RTK fixed' : 'RTK fixed, wrong integers'; e.kind = right ? 'fix' : 'bad'; if (!right) e.wrong++; if (e.fixT === null) e.fixT = e.t; e.fixes++; return fx;
    }
    e.status = 'RTK float'; e.kind = 'float'; return pe;
  },
  draw(e, g) {
    const p = e.p, c = g.ctx, { m, s } = H.lay(g, 0.34), half = m.w > m.h * 1.25, A = half ? { x: m.x, y: m.y, w: m.w * 0.58, h: m.h } : { x: m.x, y: m.y, w: m.w, h: m.h * 0.6 }, B = half ? { x: m.x + m.w * 0.58, y: m.y, w: m.w * 0.42, h: m.h } : { x: m.x, y: m.y + m.h * 0.6, w: m.w, h: m.h * 0.4 };
    // log-radius error scatter: rings at 1 cm, 10 cm, 1 m, 10 m
    const cx = A.x + A.w / 2, cy = A.y + A.h / 2 + 6, R = min(A.w, A.h) / 2 - 20, rad = d => R * H.clamp((log10(max(d, 0.001)) + 3) / 5, 0, 1);
    H.text(g, 'Horizontal error (log scale)', A.x + 12, A.y + 18, { sz: 12.5, col: g.c.mut, w: 600 });
    c.strokeStyle = g.c.line; c.lineWidth = 1; [[0.01, '1 cm'], [0.1, '10 cm'], [1, '1 m'], [10, '10 m'], [100, '100 m']].forEach(([d, l]) => { c.beginPath(); c.arc(cx, cy, rad(d), 0, TAU); c.stroke(); H.text(g, l, cx + rad(d) * 0.71 + 3, cy - rad(d) * 0.71 - 2, { sz: 11, col: g.c.mut }); });
    c.beginPath(); c.moveTo(cx - R, cy); c.lineTo(cx + R, cy); c.moveTo(cx, cy - R); c.lineTo(cx, cy + R); c.stroke();
    const kc = { spp: 'red', dgps: 'blue', float: 'gold', fix: 'teal', bad: 'plum' };
    e.hist.forEach((q, i) => { const d = hypot(q.dx, q.dy), a = atan2(-q.dy, q.dx), rr = rad(d); c.globalAlpha = 0.25 + 0.75 * i / e.hist.length; c.fillStyle = g.c[kc[q.k]]; c.fillRect(cx + rr * cos(a) - 2, cy + rr * sin(a) - 2, 4, 4); }); c.globalAlpha = 1;
    // sky plot
    const sx = B.x + B.w / 2, sy = B.y + B.h / 2 + 8, SR = min(B.w, B.h) / 2 - 22; H.text(g, 'Sky plot', B.x + 8, B.y + 18, { sz: 12.5, col: g.c.mut, w: 600 });
    c.strokeStyle = g.c.line; [0, 30, 60].forEach(el => { c.beginPath(); c.arc(sx, sy, SR * (90 - el) / 90, 0, TAU); c.stroke(); });
    c.fillStyle = g.c.a('red', 0.08); c.beginPath(); c.arc(sx, sy, SR, 0, TAU); c.arc(sx, sy, SR * (90 - p.mask) / 90, 0, TAU, true); c.fill();
    if (p.sky === 'urban') { c.fillStyle = g.c.a('ink', 0.12); for (const a0 of [50, 230]) { c.beginPath(); c.moveTo(sx, sy); c.arc(sx, sy, SR, (a0 - 90) * D, (a0 + 80 - 90) * D); c.arc(sx, sy, SR * 40 / 90, (a0 + 80 - 90) * D, (a0 - 90) * D, true); c.fill(); } }
    H.text(g, 'N', sx, sy - SR - 4, { sz: 11, col: g.c.mut, al: 'center' });
    e.S.slice(0, p.nsat).forEach(q => { if (q.el < 0) return; const rr = SR * (90 - q.el) / 90, a = (q.az - 90) * D, X = sx + rr * cos(a), Y = sy + rr * sin(a), v = this.vis(e, q), isRef = e.kf && e.kf.ref === q.id && p.mode === 'rtk'; c.fillStyle = v === 1 ? g.c.blue : v === 2 ? g.c.red : g.c.a('mut', 0.5); c.beginPath(); c.arc(X, Y, isRef ? 8 : 6, 0, TAU); c.fill(); H.text(g, String(q.id), X, Y + 4, { sz: 10, col: g.c.panel, al: 'center', w: 700 }); });
    const rr = H.rows(s, 2); H.plot(g, rr[0], [{ d: e.errS.d, c: 'acc' }], { title: 'log₁₀ horizontal error (m)', lo: -3, hi: 2 });
    if (p.mode === 'rtk') H.plot(g, rr[1], [{ d: e.aux.d, c: 'teal' }, { d: e.aux.d.map(() => p.ratio), c: 'mut', dash: [4, 4] }], { title: 'Ratio test (second best ÷ best)', lo: 0 });
    else H.plot(g, rr[1], [{ d: e.errS.d.map(x => 10 ** x), c: 'blue' }], { title: 'Horizontal error (m)', lo: 0 });
  },
  stats(e) { const he = e.hist.slice(-100).map(q => hypot(q.dx, q.dy)).sort((a, b) => a - b), p95 = he.length ? he[floor(0.95 * (he.length - 1))] : 0, f = x => x < 1 ? (x * 100).toFixed(1) + ' cm' : x.toFixed(2) + ' m';
    const o = [['Solution', e.status], ['Error now', e.ok ? f(e.he || 0) : '–'], ['95% error (last 100)', f(p95)], ['Satellites used', e.used]];
    if (e.p.mode === 'rtk') o.push(['Time to first fix', e.fixT === null ? 'not yet' : e.fixT + ' s']); else o.push(['HDOP', e.hdop.toFixed(2)]); return o; },
  leg: [['red', 'Single point', 's'], ['blue', 'DGPS', 's'], ['gold', 'RTK float', 's'], ['teal', 'RTK fixed', 's'], ['plum', 'Fixed to wrong integers', 's']],
});

/* =============== beacons: UWB ranging and Wi-Fi / BLE signal strength =============== */
const crosses = (w, ax, ay, bx, by) => { let n = 0; for (const s of w.segs) { const d1 = (s.x2 - s.x1) * (ay - s.y1) - (s.y2 - s.y1) * (ax - s.x1), d2 = (s.x2 - s.x1) * (by - s.y1) - (s.y2 - s.y1) * (bx - s.x1), d3 = (bx - ax) * (s.y1 - ay) - (by - ay) * (s.x1 - ax), d4 = (bx - ax) * (s.y2 - ay) - (by - ay) * (s.x2 - ax); if (d1 * d2 < 0 && d3 * d4 < 0) n++; } return n; };
H.crosses = crosses;
H.eng('trilat', {
  sim: true, P: { cols: 7, rows: 5, braid: 0.4, tech: 'uwb', na: 5, sr: 0.1, nlos: 0.3, shadow: 6, est: 'ekf', gate: true, nlosid: true, an: 1, speed: 0.6 },
  init(e) {
    const w = e.w, p = e.p, C = [[0, 0], [w.w, 0], [w.w, w.h], [0, w.h]], cand = w.lms.map(l => [l.x, l.y]).concat(C), A = [];
    A.push([0.05, 0.05]); while (A.length < p.na) { let best = null, bd = -1; for (const q of cand) { const d = min(...A.map(a => hypot(a[0] - q[0], a[1] - q[1]))); if (d > bd) { bd = d; best = q; } } A.push([H.clamp(best[0], 0.05, w.w - 0.05), H.clamp(best[1], 0.05, w.h - 0.05)]); }
    e.A = A; const s = e.sim.p; e.x = [s.x + 0.5, s.y - 0.4, s.th]; e.P = L.eye(3, 0.3); e.P[2][2] = 0.01; e.err = H.err(); e.z = []; e.ls = null; e.rej = 0; e.nl = 0;
    // horizontal dilution of precision over the maze for this anchor layout (all anchors, ignoring walls)
    const G = e.G = new H.Grid(w.w, w.h, 0.2); let mx = 0; for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) { const x = (i + 0.5) * 0.2, y = (j + 0.5) * 0.2, N2 = [[0, 0], [0, 0]]; for (const a of A) { const d = hypot(x - a[0], y - a[1]) || 1e-3, ux = (x - a[0]) / d, uy = (y - a[1]) / d; N2[0][0] += ux * ux; N2[0][1] += ux * uy; N2[1][1] += uy * uy; } const det = N2[0][0] * N2[1][1] - N2[0][1] ** 2, hd = det > 1e-6 ? sqrt((N2[0][0] + N2[1][1]) / det) : 10; G.d[j * G.nx + i] = hd; mx = max(mx, hd); }
    e.hmx = min(mx, 5);
  },
  meas(e) {
    const p = e.p, r = e.r, s = e.sim.p, w = e.w, out = [];
    for (let k = 0; k < e.A.length; k++) {
      const a = e.A[k], d = hypot(s.x - a[0], s.y - a[1]), nw = crosses(w, s.x, s.y, a[0], a[1]);
      if (p.tech === 'uwb') { if (nw > 3 || d > 30) continue; const flag = p.nlosid && (nw > 0 ? r() < 0.85 : r() < 0.05); out.push({ k, z: d + nw * p.nlos * (0.6 + 0.8 * r()) + r.n(p.sr * (1 + 0.5 * nw)), sd: p.sr + (flag ? 1.5 * p.nlos : 0), nw, d, flag }); }
      else { const P0 = -40, n = p.tech === 'wifi' ? 2.2 : 2.0, sh = p.shadow, rssi = P0 - 10 * n * log10(max(d, 0.1)) - 5 * nw * (p.nlos / 0.3) + r.n(sh); if (rssi < -95) continue; const z = 10 ** ((P0 - rssi) / (10 * n)); out.push({ k, z, sd: max(0.15, z * Math.LN10 / (10 * n) * sh), nw, d, rssi }); }
    }
    return out;
  },
  step(e) {
    const p = e.p, r = e.r, u = e.sim.step(), k = 0.02 * p.an, A2 = [k, k * 0.2, k * 0.4, k * 1.2], o = e.sim.odo(u, A2);
    // EKF prediction with odometry
    const [x, y, th] = e.x, h = th + o.w * o.dt / 2, vd = o.v * o.dt; e.x = [x + vd * cos(h), y + vd * sin(h), H.wrap(th + o.w * o.dt)];
    const G = [[1, 0, -vd * sin(h)], [0, 1, vd * cos(h)], [0, 0, 1]], V = [[o.dt * cos(h), -vd * o.dt * sin(h) / 2], [o.dt * sin(h), vd * o.dt * cos(h) / 2], [0, o.dt]], M = [[A2[0] * o.v * o.v + A2[1] * o.w * o.w + 1e-4, 0], [0, A2[2] * o.v * o.v + A2[3] * o.w * o.w + 1e-4]];
    e.P = L.add(L.mul(L.mul(G, e.P), L.T(G)), L.mul(L.mul(V, M), L.T(V)));
    if (e.t % 2) return;
    const Z = e.z = this.meas(e); e.nl = Z.filter(q => q.nw > 0).length;
    // per-epoch least squares fix (Gauss-Newton from the last fix)
    if (Z.length >= 3) { let q = e.ls ? [...e.ls] : [e.x[0], e.x[1]]; for (let it = 0; it < 8; it++) { const N2 = [[1e-6, 0], [0, 1e-6]], b = [0, 0]; for (const m of Z) { const a = e.A[m.k], d = hypot(q[0] - a[0], q[1] - a[1]) || 1e-3, jx = (q[0] - a[0]) / d, jy = (q[1] - a[1]) / d, rr = m.z - d, wv = 1 / (m.sd * m.sd); N2[0][0] += wv * jx * jx; N2[0][1] += wv * jx * jy; N2[1][1] += wv * jy * jy; b[0] += wv * jx * rr; b[1] += wv * jy * rr; } N2[1][0] = N2[0][1]; const det = N2[0][0] * N2[1][1] - N2[0][1] ** 2; q = [q[0] + (N2[1][1] * b[0] - N2[0][1] * b[1]) / det, q[1] + (N2[0][0] * b[1] - N2[1][0] * b[0]) / det]; } e.ls = q; }
    if (p.est === 'ekf') for (const m of Z) {
      const a = e.A[m.k], dx = e.x[0] - a[0], dy = e.x[1] - a[1], d = hypot(dx, dy) || 1e-3, Hm = [[dx / d, dy / d, 0]], S = L.mul(L.mul(Hm, e.P), L.T(Hm))[0][0] + m.sd * m.sd, nu = m.z - d;
      if (p.gate && nu * nu / S > 16) { e.rej++; continue; }
      const K = L.mul(e.P, L.T(Hm)).map(rw => rw[0] / S); e.x = e.x.map((v, i) => v + K[i] * nu); e.x[2] = H.wrap(e.x[2]); e.P = L.sym(L.mul(L.sub(L.eye(3), L.mul(K.map(v => [v]), Hm)), e.P));
    }
    const est = p.est === 'ekf' ? e.x : (e.ls || e.x); e.err.push(hypot(est[0] - e.sim.p.x, est[1] - e.sim.p.y));
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.32), w = e.w, v = e.v = H.view(m, -0.3, -0.3, w.w + 0.3, w.h + 0.3), c = g.ctx, sp = e.sim.p;
    H.dMaze(g, v, w);
    for (const q of e.z) { const a = e.A[q.k]; c.strokeStyle = q.nw ? g.c.a('red', 0.55) : g.c.a('blue', 0.5); c.lineWidth = 1.3; c.setLineDash(q.nw ? [5, 4] : []); c.beginPath(); c.arc(v.X(a[0]), v.Y(a[1]), q.z * v.s, 0, TAU); c.stroke(); } c.setLineDash([]);
    e.A.forEach((a, i) => { const X = v.X(a[0]), Y = v.Y(a[1]); c.fillStyle = g.c.blue; c.beginPath(); c.moveTo(X, Y - 8); c.lineTo(X + 7, Y + 5); c.lineTo(X - 7, Y + 5); c.closePath(); c.fill(); H.text(g, 'A' + (i + 1), X + 8, Y - 6, { sz: 12, col: g.c.blue, w: 600 }); });
    H.dPath(g, v, e.sim.traj.slice(-200), g.c.a('ink', 0.35), 1.2); H.dRobot(g, v, sp, g.c.ink, 0.14);
    if (p.est === 'ekf') { H.dEll(g, v, e.x[0], e.x[1], e.P[0][0], e.P[0][1], e.P[1][1], g.c.acc, 2, g.c.a('acc', 0.12)); H.dRobot(g, v, { x: e.x[0], y: e.x[1], th: e.x[2] }, g.c.acc, 0.1, { fill: 'transparent' }); }
    if (e.ls) { const X = v.X(e.ls[0]), Y = v.Y(e.ls[1]); c.strokeStyle = g.c.acc; c.lineWidth = 2; c.beginPath(); c.moveTo(X - 6, Y - 6); c.lineTo(X + 6, Y + 6); c.moveTo(X + 6, Y - 6); c.lineTo(X - 6, Y + 6); c.stroke(); }
    const rr = H.rows(s, 2), A = g.c.rgb.acc, P = g.c.rgb.panel, b = H.box(g, rr[0], 'Geometry: HDOP map (darker = worse)'), vv = H.view(b, 0, 0, w.w, w.h, 2);
    H.dGrid(g, vv, e.G, x => { const t = H.clamp((x - 1) / (e.hmx - 1 || 1), 0, 1); return [P[0] + (A[0] - P[0]) * t, P[1] + (A[1] - P[1]) * t, P[2] + (A[2] - P[2]) * t, 255]; });
    H.dMaze(g, vv, w, { a: 0.4, lw: 1 }); e.A.forEach(a => { c.fillStyle = g.c.blue; c.fillRect(vv.X(a[0]) - 3, vv.Y(a[1]) - 3, 6, 6); });
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0 });
  },
  stats(e) { return [['Anchors heard', `${e.z.length} of ${e.A.length}`], ['Through walls (NLOS)', e.nl], ['Error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm'], ['RMS error', (e.err.rmse() * 100).toFixed(0) + ' cm'], ['Rejected ranges', e.rej]]; },
  leg: e => [['blue', 'Anchors and line-of-sight ranges'], ['red', 'Ranges through walls (biased)', 'd'], ['acc', e && e.p.est === 'ekf' ? 'EKF estimate (×: least-squares fix)' : 'Least-squares fix'], ['ink', 'True robot']],
});

/* =============== fiducial markers seen by a 1D camera =============== */
const TAGN = 8; // cells across a tag: border, 6 data bits, border
H.eng('fiducial', {
  sim: true, P: { cols: 7, rows: 5, braid: 0.4, ts: 0.3, px: 0.5, npx: 320, dec: 1, amax: 70, fuse: 'ekf', an: 1, ntag: 16, speed: 0.5, fov: 90 },
  init(e) {
    const w = e.w, p = e.p, r = H.rng(e.seed * 7 + 1), faces = [];
    for (const s of w.segs) for (const side of [0, 1]) { const nx = s.k === 0 ? (side ? 1 : -1) : 0, ny = s.k === 1 ? (side ? 1 : -1) : 0, mx = (s.x1 + s.x2) / 2 + nx * 0.3, my = (s.y1 + s.y2) / 2 + ny * 0.3; if (w.inside(mx, my)) faces.push({ s, side, nx, ny }); }
    e.tags = []; const used = new Set(); for (let k = 0; k < p.ntag * 3 && e.tags.length < p.ntag; k++) { const f = faces[r.int(faces.length)], key = w.key(f.s.k, f.s.i, f.s.j, f.side); if (used.has(key)) continue; used.add(key); const off = r.u(-0.25, 0.25), tx = f.s.k === 0 ? 0 : 1, ty = f.s.k === 0 ? 1 : 0, cx = (f.s.x1 + f.s.x2) / 2 + tx * off, cy = (f.s.y1 + f.s.y2) / 2 + ty * off, bits = []; const rb = H.rng(e.tags.length * 31 + 5); for (let b = 0; b < 6; b++) bits.push(rb() < 0.5 ? 1 : 0); e.tags.push({ id: e.tags.length, key, cx, cy, tx, ty, nx: f.nx, ny: f.ny, bits }); }
    const s = e.sim.p; e.x = [s.x, s.y, s.th]; e.P = L.eye(3, 1e-4); e.err = H.err(); e.det = []; e.raw = []; e.flips = 0; e.img = null; e.nd = 0;
  },
  pts(tag, ts) { return [[tag.cx - tag.tx * ts / 2, tag.cy - tag.ty * ts / 2], [tag.cx + tag.tx * ts / 2, tag.cy + tag.ty * ts / 2]]; },
  // the camera sees the tag's four corners: left and right edges, each with a top and bottom corner (u, v in pixels)
  obs(P, X, ts, f, n) { const c = cos(P[2]), s = sin(P[2]), o = []; for (const q of X) { const dx = q[0] - P[0], dy = q[1] - P[1], xc = c * dx + s * dy, yc = -s * dx + c * dy; if (xc < 0.05) return null; const u = f * yc / xc + n / 2 - 0.5, v = f * ts / 2 / xc; o.push(u, v, u, -v); } return o; },
  solve(e, tag, Z, f, n, P0) { // Gauss-Newton on (x, y, theta) minimising the reprojection error of the four corners
    const X = this.pts(tag, e.p.ts), ts = e.p.ts; let P = P0.slice(), res = Infinity, N2 = null;
    for (let it = 0; it < 15; it++) {
      const m0 = this.obs(P, X, ts, f, n); if (!m0) return null; const r0 = Z.map((z, i) => z - m0[i]); res = r0.reduce((a, b) => a + b * b, 0);
      const J = Z.map(() => [0, 0, 0]); for (let k = 0; k < 3; k++) { const Pp = P.slice(); Pp[k] += 1e-6; const m1 = this.obs(Pp, X, ts, f, n); if (!m1) return null; for (let i = 0; i < Z.length; i++) J[i][k] = (m1[i] - m0[i]) / 1e-6; }
      N2 = L.z(3); const b = [0, 0, 0]; for (let i = 0; i < Z.length; i++) for (let a = 0; a < 3; a++) { b[a] += J[i][a] * r0[i]; for (let c = 0; c < 3; c++) N2[a][c] += J[i][a] * J[i][c]; } for (let a = 0; a < 3; a++) N2[a][a] = N2[a][a] * 1.0001 + 1e-9;
      const dx = L.mv(L.inv(N2), b); P = [P[0] + dx[0], P[1] + dx[1], H.wrap(P[2] + dx[2])]; if (hypot(dx[0], dx[1]) < 1e-7 && abs(dx[2]) < 1e-7) break;
    }
    return { P, res, N: N2 };
  },
  step(e) {
    const p = e.p, r = e.r, u = e.sim.step(), k = 0.02 * p.an, A2 = [k, k * 0.2, k * 0.4, k * 1.2], o = e.sim.odo(u, A2);
    const [x, y, th] = e.x, h = th + o.w * o.dt / 2, vd = o.v * o.dt; e.x = [x + vd * cos(h), y + vd * sin(h), H.wrap(th + o.w * o.dt)];
    const G = [[1, 0, -vd * sin(h)], [0, 1, vd * cos(h)], [0, 0, 1]], V = [[o.dt * cos(h), 0], [o.dt * sin(h), 0], [0, o.dt]], M = [[A2[0] * o.v * o.v + A2[1] * o.w * o.w + 1e-4, 0], [0, A2[2] * o.v * o.v + A2[3] * o.w * o.w + 1e-4]];
    e.P = L.add(L.mul(L.mul(G, e.P), L.T(G)), L.mul(L.mul(V, M), L.T(V)));
    if (e.t % 2 === 0) this.sense(e);
    e.err.push(hypot(e.x[0] - e.sim.p.x, e.x[1] - e.sim.p.y));
  },
  sense(e) {
    const p = e.p, r = e.r, s = e.sim.p, n = p.npx, fv = p.fov * D, f = (n / 2) / Math.tan(fv / 2), w = e.w, I = new Float32Array(n), S = [s.x, s.y, s.th];
    for (let u = 0; u < n; u++) { const b = atan2(u + 0.5 - n / 2, f), hh = w.ray(s.x, s.y, s.th + b, 12); if (!(hh.d < Infinity)) { I[u] = 0.92; continue; } let v = w.tex(hh.key, hh.s); for (const t of e.tags) { if (t.key !== hh.key) continue; const along = (hh.x - t.cx) * t.tx + (hh.y - t.cy) * t.ty, q = along / p.ts + 0.5; if (q >= -0.12 && q < 1.12) { const cell = floor(q * TAGN); v = q < 0 || q >= 1 ? 0.97 : (cell === 0 || cell === TAGN - 1) ? 0.04 : t.bits[cell - 1] ? 0.95 : 0.05; } } I[u] = v; }
    e.img = I; e.det = []; e.raw = e.raw.filter(q => e.t - q.t < 30);
    for (const t of e.tags) {
      const X = this.pts(t, p.ts), Z0 = this.obs(S, X, p.ts, f, n); if (!Z0 || Z0[0] < 1 || Z0[4] > n - 1 || Z0[0] > n - 1 || Z0[4] < 1) continue;
      const dx = t.cx - s.x, dy = t.cy - s.y, dist = hypot(dx, dy), view = acos2((-dx * t.nx - dy * t.ny) / dist); if (view > p.amax * D || !w.sees(s.x, s.y, t.cx - t.nx * 0.01, t.cy - t.ny * 0.01, 0.03)) continue;
      if (min(abs(Z0[4] - Z0[0]), 2 * Z0[1], 2 * Z0[5]) / p.dec < 10) continue; // too small after decimation to decode
      const Um = Z0.map(v => v + r.n(p.px)), U = [Um[0], Um[4]];
      // two initial guesses mirror the viewing angle; keep the lower reprojection error (as AprilTag does)
      const sol = [-1, 1].map(sg => { const a = sg * 30 * D, nn = [t.nx * cos(a) - t.ny * sin(a), t.nx * sin(a) + t.ny * cos(a)], d0 = f * p.ts / max(1, abs(Um[1] - Um[3]) / 2 + abs(Um[5] - Um[7]) / 2), px = t.cx + nn[0] * d0, py = t.cy + nn[1] * d0, bc = atan2(Um[0] + Um[4] + 1 - n, 2 * f); return this.solve(e, t, Um, f, n, [px, py, H.wrap(atan2(t.cy - py, t.cx - px) - bc)]); }).filter(Boolean).sort((a, b) => a.res - b.res);
      if (!sol.length) continue; const best = sol[0], distinct = sol.length > 1 && (hypot(sol[1].P[0] - best.P[0], sol[1].P[1] - best.P[1]) > 0.05 || abs(H.wrap(sol[1].P[2] - best.P[2])) > 2 * D), amb = distinct ? sol[1].res / max(best.res, 1e-9) : 99, Rz = L.sc(L.inv(best.N), 2 * p.px * p.px + 0.01);
      const flip = hypot(best.P[0] - s.x, best.P[1] - s.y) > 0.3; if (flip) e.flips++; e.nd++;
      e.det.push({ t, U, P: best.P, amb, dist, view }); e.raw.push({ P: best.P, t: e.t, flip });
      if (p.fuse === 'ekf') { const nu = [best.P[0] - e.x[0], best.P[1] - e.x[1], H.wrap(best.P[2] - e.x[2])], Sm = L.add(e.P, Rz), Si = L.inv(Sm), d2 = nu.reduce((a2, v, i) => a2 + v * nu.reduce((b2, w2, j) => b2 + Si[i][j] * w2, 0), 0); if (d2 > 16) continue; const K = L.mul(e.P, Si), dx2 = L.mv(K, nu); e.x = [e.x[0] + dx2[0], e.x[1] + dx2[1], H.wrap(e.x[2] + dx2[2])]; e.P = L.sym(L.mul(L.sub(L.eye(3), K), e.P)); }
      else { e.x = best.P.slice(); e.P = Rz; }
    }
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), w = e.w, v = e.v = H.view(m, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx, sp = e.sim.p;
    H.dMaze(g, v, w, { a: 0.6 }); H.fov(g, v, sp, p.fov * D, 1.2, 'blue');
    for (const t of e.tags) { const X = this.pts(t, p.ts), on = e.det.some(d => d.t === t); c.strokeStyle = on ? g.c.acc : g.c.ink; c.lineWidth = on ? 6 : 4; c.beginPath(); c.moveTo(v.X(X[0][0] + t.nx * 0.03), v.Y(X[0][1] + t.ny * 0.03)); c.lineTo(v.X(X[1][0] + t.nx * 0.03), v.Y(X[1][1] + t.ny * 0.03)); c.stroke(); H.text(g, String(t.id), v.X(t.cx + t.nx * 0.16), v.Y(t.cy + t.ny * 0.16) + 4, { sz: 11, col: on ? g.c.acc : g.c.mut, al: 'center', w: 700 }); }
    for (const q of e.raw) { c.globalAlpha = max(0.15, 1 - (e.t - q.t) / 30); H.dRobot(g, v, { x: q.P[0], y: q.P[1], th: q.P[2] }, q.flip ? g.c.red : g.c.gold, 0.06, { lw: 1.5, fill: 'transparent' }); } c.globalAlpha = 1;
    H.dPath(g, v, e.sim.traj.slice(-200), g.c.a('ink', 0.35), 1.2); H.dRobot(g, v, sp, g.c.ink, 0.13);
    H.dEll(g, v, e.x[0], e.x[1], e.P[0][0], e.P[0][1], e.P[1][1], g.c.acc, 2, g.c.a('acc', 0.1)); H.dRobot(g, v, { x: e.x[0], y: e.x[1], th: e.x[2] }, g.c.acc, 0.1, { fill: 'transparent', lw: 2.5 });
    const rr = H.rows(s, 2), b = H.box(g, rr[0], 'Camera image and detections');
    if (e.img) { const hh = min(36, b.h * 0.3); H.strip(g, { x: b.x, y: b.y, w: b.w, h: hh }, e.img); let yy = b.y + hh + 16;
      for (const d of e.det) { c.strokeStyle = g.c.acc; c.lineWidth = 2; for (const u of d.U) { const X = b.x + b.w * u / p.npx; c.beginPath(); c.moveTo(X, b.y - 2); c.lineTo(X, b.y + hh + 3); c.stroke(); } if (yy < b.y + b.h - 2) { H.text(g, `tag ${d.t.id}: ${d.dist.toFixed(1)} m, ${(d.view / D).toFixed(0)}° off-axis${d.amb < 1.5 ? ', ambiguous' : ''}`, b.x, yy, { sz: 12, col: d.amb < 1.5 ? g.c.red : g.c.ink }); yy += 16; } }
      if (!e.det.length) H.text(g, 'no tag decoded', b.x, yy, { sz: 12, col: g.c.mut }); }
    H.plot(g, rr[1], [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0 });
  },
  stats(e) { return [['Tags in view', e.det.length], ['Detections', e.nd], ['Flipped solutions', e.flips], ['Error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(1) + ' cm'], ['RMS error', (e.err.rmse() * 100).toFixed(1) + ' cm']]; },
  leg: [['ink', 'Tags on walls (orange when decoded)', 's'], ['gold', 'Single-tag pose estimates (red: flipped)'], ['acc', 'Fused estimate with 2σ ellipse'], ['blue', 'Camera field of view']],
});
const acos2 = x => Math.acos(H.clamp(x, -1, 1));

/* =============== map matching on a road network with an HMM =============== */
H.eng('mapmatch', {
  P: { sg: 6, bias: 5, dt: 1, meth: 'hmm', sz: 8, beta: 6, rad: 40, speed: 12 },
  build(e) {
    const r = H.rng(e.seed * 3 + 1), nx = 5, ny = 4, sx = 70, sy = 60, N = [], E = [], id = (i, j) => j * nx + i;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) N.push({ x: 20 + i * sx + r.u(-8, 8), y: 20 + j * sy + r.u(-8, 8) });
    const add = (a, b) => { if (!E.some(q => (q.a === a && q.b === b) || (q.a === b && q.b === a))) E.push({ a, b }); };
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { if (i < nx - 1 && r() < 0.88) add(id(i, j), id(i + 1, j)); if (j < ny - 1 && r() < 0.88) add(id(i, j), id(i, j + 1)); }
    for (let k = 0; k < 3; k++) { const i = r.int(nx - 1), j = r.int(ny - 1); add(id(i, j), id(i + 1, j + 1)); }
    // a service road running parallel to a main road, 10 m away: hard for nearest-road matching
    const j0 = 1 + r.int(ny - 2), a = N.length; N.push({ x: N[id(0, j0)].x + 15, y: N[id(0, j0)].y + 11 }); N.push({ x: N[id(nx - 1, j0)].x - 15, y: N[id(nx - 1, j0)].y + 11 }); add(a, a + 1); add(a, id(0, j0)); add(a + 1, id(nx - 1, j0));
    for (const q of E) { q.l = hypot(N[q.b].x - N[q.a].x, N[q.b].y - N[q.a].y); }
    const n = N.length, Dm = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => i === j ? 0 : Infinity)); for (const q of E) { Dm[q.a][q.b] = Dm[q.b][q.a] = q.l; }
    for (let k = 0; k < n; k++) for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) if (Dm[i][k] + Dm[k][j] < Dm[i][j]) Dm[i][j] = Dm[i][k] + Dm[k][j];
    e.N = N; e.E = E; e.Dm = Dm; e.W = 20 + (nx - 1) * sx + 30; e.Ht = 20 + (ny - 1) * sy + 30;
    // keep only the connected component of node 0
    const deg = N.map((_, i) => E.filter(q => q.a === i || q.b === i).length); e.deg = deg;
  },
  init(e) { this.build(e); e.car = { e: 0, s: 0, dir: 1 }; e.prevNode = -1; e.bias = [0, 0]; e.fix = []; e.lat = []; e.ok = 0; e.tot = 0; e.errG = H.series(); e.errM = H.series(); e.acc = H.series(); e.trail = []; },
  pos(e, c) { const q = e.E[c.e], A = e.N[q.a], B = e.N[q.b], t = c.s / q.l; return { x: A.x + (B.x - A.x) * t, y: A.y + (B.y - A.y) * t }; },
  step(e) {
    const p = e.p, r = e.r, c = e.car; c.s += c.dir * p.speed;
    while (c.s > e.E[c.e].l || c.s < 0) { // reached a node: pick a random onward road, avoiding U-turns
      const q = e.E[c.e], node = c.s > q.l ? q.b : q.a, over = c.s > q.l ? c.s - q.l : -c.s, opts = e.E.map((x, i) => i).filter(i => i !== c.e && (e.E[i].a === node || e.E[i].b === node)), nxt = opts.length ? opts[r.int(opts.length)] : c.e, E2 = e.E[nxt];
      c.e = nxt; if (E2.a === node) { c.dir = 1; c.s = over; } else { c.dir = -1; c.s = E2.l - over; }
    }
    const tp = this.pos(e, c); e.trail.push(tp); if (e.trail.length > 120) e.trail.shift();
    e.bias = e.bias.map(b => b * (1 - 1 / 30) + r.n(p.bias * sqrt(2 / 30)));
    if (e.t % p.dt) return;
    const z = { x: tp.x + e.bias[0] + r.n(p.sg), y: tp.y + e.bias[1] + r.n(p.sg), tp, te: c.e };
    // candidates: projection onto every road within the search radius
    const cand = []; e.E.forEach((q, i) => { const A = e.N[q.a], B = e.N[q.b], dx = B.x - A.x, dy = B.y - A.y, t = H.clamp(((z.x - A.x) * dx + (z.y - A.y) * dy) / (q.l * q.l), 0, 1), px = A.x + dx * t, py = A.y + dy * t, d = hypot(z.x - px, z.y - py); if (d < p.rad) cand.push({ e: i, s: t * q.l, x: px, y: py, d }); });
    if (!cand.length) { z.m = null; e.fix.push(z); return; }
    if (p.meth === 'nearest') { z.m = cand.reduce((a, b) => (b.d < a.d ? b : a)); }
    else { // online Viterbi: emission by distance, transition by route distance vs straight-line distance
      const prev = e.fix.length ? e.fix[e.fix.length - 1] : null;
      for (const k of cand) { const em = -0.5 * (k.d / p.sz) ** 2; let best = -Infinity, bp = null; if (prev && prev.cand) { const gc = hypot(z.x - prev.x, z.y - prev.y); for (const j of prev.cand) { const rd = this.route(e, j, k), tr = -abs(rd - gc) / p.beta, v = j.lp + tr; if (v > best) { best = v; bp = j; } } } k.lp = (isFinite(best) ? best : 0) + em; k.bp = bp; }
      const mx = max(...cand.map(k => k.lp)); for (const k of cand) k.lp -= mx; z.cand = cand; z.m = cand.reduce((a, b) => (b.lp > a.lp ? b : a));
    }
    e.fix.push(z); if (e.fix.length > 60) e.fix.shift();
    const good = z.m.e === z.te || this.same(e, z.m, z.te); e.tot++; if (good) e.ok++; z.good = good;
    e.errG.push(hypot(z.x - tp.x, z.y - tp.y)); e.errM.push(hypot(z.m.x - tp.x, z.m.y - tp.y)); e.acc.push(100 * e.ok / e.tot);
  },
  same(e, m, te) { const a = e.E[m.e], b = e.E[te]; return (m.s < 2 && (a.a === b.a || a.a === b.b)) || (m.s > a.l - 2 && (a.b === b.a || a.b === b.b)); },
  route(e, j, k) { const A = e.E[j.e], B = e.E[k.e]; if (j.e === k.e) return abs(k.s - j.s); let best = Infinity; for (const [na, da] of [[A.a, j.s], [A.b, A.l - j.s]]) for (const [nb, db] of [[B.a, k.s], [B.b, B.l - k.s]]) best = min(best, da + e.Dm[na][nb] + db); return best; },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.32), v = H.view(m, 0, 0, e.W, e.Ht), c = g.ctx;
    c.lineCap = 'round'; c.strokeStyle = g.c.faint; c.lineWidth = max(6, 8 * v.s); c.beginPath(); for (const q of e.E) { c.moveTo(v.X(e.N[q.a].x), v.Y(e.N[q.a].y)); c.lineTo(v.X(e.N[q.b].x), v.Y(e.N[q.b].y)); } c.stroke();
    c.strokeStyle = g.c.line; c.lineWidth = 1; c.setLineDash([6, 6]); c.stroke(); c.setLineDash([]);
    H.dPath(g, v, e.trail, g.c.a('ink', 0.6), 2);
    for (const z of e.fix) { if (z.m) { c.strokeStyle = g.c.a('ink', 0.15); c.lineWidth = 1; c.beginPath(); c.moveTo(v.X(z.x), v.Y(z.y)); c.lineTo(v.X(z.m.x), v.Y(z.m.y)); c.stroke(); } c.fillStyle = g.c.a('blue', 0.7); c.beginPath(); c.arc(v.X(z.x), v.Y(z.y), 3, 0, TAU); c.fill(); if (z.m) { c.fillStyle = z.good ? g.c.acc : g.c.red; c.beginPath(); c.arc(v.X(z.m.x), v.Y(z.m.y), 4, 0, TAU); c.fill(); } }
    const cp = this.pos(e, e.car), q = e.E[e.car.e], th = atan2(e.N[q.b].y - e.N[q.a].y, e.N[q.b].x - e.N[q.a].x) + (e.car.dir < 0 ? PI : 0); H.dRobot(g, v, { x: cp.x, y: cp.y, th }, g.c.ink, 2.5);
    const rr = H.rows(s, 2); H.plot(g, rr[0], [{ d: e.errG.d, c: 'blue', l: 'GNSS' }, { d: e.errM.d, c: 'acc', l: 'Matched' }], { title: 'Position error (m)', lo: 0, lab: true }); H.plot(g, rr[1], [{ d: e.acc.d, c: 'teal' }], { title: 'Fixes matched to the right road (%)', lo: 0, hi: 100 });
  },
  stats(e) { return [['Right road', e.tot ? (100 * e.ok / e.tot).toFixed(1) + '%' : '–'], ['GNSS error', (H.mean(e.errG.d.slice(-30)) || 0).toFixed(1) + ' m'], ['Matched error', (H.mean(e.errM.d.slice(-30)) || 0).toFixed(1) + ' m'], ['Fixes', e.tot]]; },
  leg: [['blue', 'GNSS fixes', 's'], ['acc', 'Matched to the right road', 's'], ['red', 'Matched to a wrong road', 's'], ['ink', 'True route']],
});

/* =============== dead reckoning: wheel encoders and strapdown inertial navigation =============== */
H.eng('deadreck', {
  sim: true, P: { cols: 7, rows: 5, braid: 0.4, mode: 'wheel', tpr: 512, er: 0.5, eb: 1, slip: 0.5, ab: 0.01, gb: 0.02, vrw: 0.002, arw: 0.01, tilt: true, zupt: false, speed: 0.6 },
  init(e) {
    const s = e.sim.p; e.est = { ...s }; e.P = L.z(3); e.err = H.err(); e.lt = []; e.le = []; e.path = [{ ...s }]; e.dist = 0; e.vel = [0, 0]; e.tl = 0; e.vp = 0; e.ba = [0, 0]; e.lastZ = 0; e.zc = 0; e.acc = [0, 0]; e.tiltE = 0; e.prevP = { ...s }; e.prevV = [0, 0];
    e.r0 = 0.05; e.b0 = 0.3; e.ticks = [0, 0]; e.tf = [0, 0]; e.sig = H.series();
  },
  step(e) {
    const p = e.p, r = e.r, u = e.sim.step(), dt = u.dt, s = e.sim.p; e.dist += abs(u.v) * dt;
    if (p.mode === 'wheel') {
      const R0 = e.r0, B0 = e.b0, vl = u.v - u.w * B0 / 2, vr = u.v + u.w * B0 / 2, sl = p.slip / 100;
      // true wheel rotations (with random slip), then quantised encoder ticks
      const al = vl * dt / R0 * (1 + r.n(sl)), ar = vr * dt / R0 * (1 + r.n(sl)), k = p.tpr / TAU;
      e.tf[0] += al * k; e.tf[1] += ar * k; const tl = floor(e.tf[0]) - e.ticks[0], tr = floor(e.tf[1]) - e.ticks[1]; e.ticks = [floor(e.tf[0]), floor(e.tf[1])];
      // estimator uses slightly wrong wheel radii and wheelbase
      const rl = R0 * (1 + p.er / 200), rr2 = R0 * (1 - p.er / 200), bb = B0 * (1 + p.eb / 100), dl = tl / k * rl, dr = tr / k * rr2, ds = (dl + dr) / 2, dth = (dr - dl) / bb, h = e.est.th + dth / 2;
      e.est = { x: e.est.x + ds * cos(h), y: e.est.y + ds * sin(h), th: H.wrap(e.est.th + dth) };
      const kl = (sl * dl) ** 2 + 1e-12, kr = (sl * dr) ** 2 + 1e-12, G = [[1, 0, -ds * sin(h)], [0, 1, ds * cos(h)], [0, 0, 1]], V = [[cos(h) / 2 - ds * sin(h) / (2 * bb), cos(h) / 2 + ds * sin(h) / (2 * bb)], [sin(h) / 2 + ds * cos(h) / (2 * bb), sin(h) / 2 - ds * cos(h) / (2 * bb)], [-1 / bb, 1 / bb]];
      e.P = L.add(L.mul(L.mul(G, e.P), L.T(G)), L.mul(L.mul(V, [[kl, 0], [0, kr]]), L.T(V))); e.sig.push(2 * sqrt(max(0, e.P[0][0] + e.P[1][1])));
    } else {
      // strapdown INS at 100 Hz: integrate gyro to heading, rotate accelerometer to world, integrate twice
      // The simulator moves along a straight chord each step, so its world velocity is (p_k - p_{k-1})/dt. An ideal accelerometer
      // measures the world acceleration that turns the previous velocity into this one, rotated into the body frame at each substep.
      const n = 10, h = dt / n, ab = p.ab, gb = p.gb * D, g0 = 9.81, Vk = [(s.x - e.prevP.x) / dt, (s.y - e.prevP.y) / dt], aw = [(Vk[0] - e.prevV[0]) / dt, (Vk[1] - e.prevV[1]) / dt], th0 = e.prevP.th; e.prevP = { ...s }; e.prevV = Vk;
      for (let i = 0; i < n; i++) {
        const tt = th0 + u.w * (i + 0.5) * h, a_x = cos(tt) * aw[0] + sin(tt) * aw[1], a_y = -sin(tt) * aw[0] + cos(tt) * aw[1], wm = u.w + gb + r.n(p.arw * D / sqrt(h)), axm = a_x + ab + r.n(p.vrw / sqrt(h)) + (p.tilt ? g0 * sin(e.tiltE) : 0), aym = a_y + ab * 0.5 + r.n(p.vrw / sqrt(h));
        if (p.tilt) e.tiltE += gb * 0.5 * h; // an unobserved tilt error leaks gravity into the horizontal
        const th = e.est.th + wm * h / 2, ax = axm - e.ba[0], ay = aym - e.ba[1], wx = cos(th) * ax - sin(th) * ay, wy = sin(th) * ax + cos(th) * ay;
        e.est = { x: e.est.x + e.vel[0] * h + 0.5 * wx * h * h, y: e.est.y + e.vel[1] * h + 0.5 * wy * h * h, th: H.wrap(e.est.th + wm * h) }; e.vel = [e.vel[0] + wx * h, e.vel[1] + wy * h];
      }
      // zero-velocity update: when the robot is not translating, velocity must be zero
      if (p.zupt && abs(u.v) < 1e-3) { const T = max(0.5, (e.t - e.lastZ) * dt), c = cos(e.est.th), sn = sin(e.est.th), bx = c * e.vel[0] + sn * e.vel[1], by = -sn * e.vel[0] + c * e.vel[1]; e.ba[0] += 0.5 * bx / T; e.ba[1] += 0.5 * by / T; e.vel = [0, 0]; e.lastZ = e.t; e.zc++; e.tiltE *= 0.5; }
    }
    if (e.t % 3 === 0) { e.path.push({ ...e.est }); if (e.path.length > 1500) e.path.shift(); }
    const er = hypot(e.est.x - s.x, e.est.y - s.y); e.err.push(er); if (e.t % 5 === 0) { e.lt.push((e.t + 1) * dt); e.le.push(er); }
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.36), w = e.w, v = e.v = H.view(m, -0.5, -0.5, w.w + 0.5, w.h + 0.5), c = g.ctx;
    H.dMaze(g, v, w, { a: 0.5 }); c.save(); c.beginPath(); c.rect(m.x, m.y, m.w, m.h); c.clip();
    H.dPath(g, v, e.sim.traj, g.c.a('ink', 0.45), 1.5); H.dPath(g, v, e.path, g.c.acc, 2);
    if (p.mode === 'wheel') H.dEll(g, v, e.est.x, e.est.y, e.P[0][0], e.P[0][1], e.P[1][1], g.c.acc, 2, g.c.a('acc', 0.1));
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.14); H.dRobot(g, v, e.est, g.c.acc, 0.1, { fill: 'transparent', lw: 2.5 }); c.restore();
    const out = !w.inside(e.est.x, e.est.y); if (out) H.text(g, `Estimate is ${e.err.e.d.at(-1).toFixed(1)} m away, off the map`, m.x + 12, m.y + 22, { col: g.c.red, w: 600 });
    const rr = H.rows(s, 2), refs = p.mode === 'wheel' ? [{ p: 1, l: '∝ t' }, { p: 0.5, l: '∝ √t' }] : [{ p: 1, l: '∝ t' }, { p: 2, l: '∝ t²' }, { p: 3, l: '∝ t³' }];
    H.loglog(g, rr[0], [{ x: e.lt, y: e.le, c: 'acc' }], { title: 'Position error vs time (log–log)', refs: refs.map(q => ({ ...q, y0: e.le.find(x => x > 0) || 1e-3 })), xl: 'seconds', ymin: 1e-4 });
    H.plot(g, rr[1], p.mode === 'wheel' ? [{ d: e.err.e.d, c: 'acc', l: 'Actual error' }, { d: e.sig.d, c: 'blue', dash: [5, 4], l: 'Predicted 2σ' }] : [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0, lab: p.mode === 'wheel' });
  },
  stats(e) { const er = e.err.e.d.at(-1) ?? 0, f = x => x < 1 ? (x * 100).toFixed(1) + ' cm' : x.toFixed(2) + ' m'; const o = [['Time', (e.t / 10).toFixed(0) + ' s'], ['Distance driven', e.dist.toFixed(1) + ' m'], ['Position error', f(er)], ['Error / distance', e.dist > 0.5 ? (100 * er / e.dist).toFixed(1) + '%' : '–']]; if (e.p.mode === 'imu' && e.p.zupt) o.push(['Zero-velocity updates', e.zc]); if (e.p.mode === 'wheel') o.push(['2σ predicted', f(2 * sqrt(max(0, e.P[0][0] + e.P[1][1])))]); return o; },
  leg: e => [['ink', 'True path'], ['acc', e && e.p.mode === 'wheel' ? 'Wheel odometry with 2σ ellipse' : 'Inertial estimate']],
});
})();
