/* eng-rgbd.js: dense RGB-D SLAM with a 1D depth + intensity camera.
   Surfel map with confidence and active/inactive windows (ElasticFusion), frame-to-model point-to-plane ICP plus a photometric term,
   loop closure by registering the live frame against the inactive model, corrected either by deforming the map along a pose graph (ElasticFusion)
   or by optimising the poses and re-integrating every stored frame (BundleFusion). */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, PI, hypot } = Math, D = PI / 180, wrap = H.wrap;
const at = (I, u) => { const n = I.length, i = floor(u - 0.5), t = u - 0.5 - i, i0 = i < 0 ? 0 : i >= n ? n - 1 : i, i1 = i + 1 < 0 ? 0 : i + 1 >= n ? n - 1 : i + 1; return I[i0] + (I[i1] - I[i0]) * t; };
const tw = (x, P) => { const c = cos(x[2]), s = sin(x[2]); return [x[0] + c * P[0] - s * P[1], x[1] + s * P[0] + c * P[1]]; };
const rw = (x, N) => { const c = cos(x[2]), s = sin(x[2]); return [c * N[0] - s * N[1], s * N[0] + c * N[1]]; };
const inC = (x, X) => { const c = cos(x[2]), s = sin(x[2]), dx = X[0] - x[0], dy = X[1] - x[1]; return [c * dx + s * dy, -s * dx + c * dy]; };
const sig = (p, d) => p.dn * (0.5 + d * d);

H.eng('rgbd', {
  sim: true,
  P: { cols: 7, rows: 6, braid: 0.4, feat: 24, fov: 80, npx: 120, maxR: 4, dn: 0.004, conf: 3, win: 240, rgb: 0.3, lc: true, corr: 'def', its: 8, fps: 3, speed: 0.5, wmax: 1 },
  init(e) {
    const p = e.p; e.f = (p.npx / 2) / Math.tan(p.fov * D / 2); e.sim.wmax = p.wmax; e.err = H.err(); e.icpS = H.series(); e.nS = H.series();
    e.S = []; e.nodes = []; e.frames = []; e.fr = 0; e.lc = 0; e.lcFlash = 0; e.lcPair = null; e.pathT = []; e.ms = 0; e.icpRms = 0; e.icpN = 0; e.lcMs = 0;
    const c = H.camOf(e.sim.p); e.x = [c.x, c.y, c.th]; e.xp = e.x.slice(); this.node(e);
    const z = this.sense(e, c); e.z = z; this.fuse(e, z, e.x, false); this.store(e, z); for (const S of e.S) S.w = p.conf; // the first frame defines the map
  },
  sense(e, c) { // depth along each ray (noise grows with distance squared, as for structured light) and intensity
    const p = e.p, n = p.npx, f = e.f, P = new Array(n).fill(null), N = new Array(n).fill(null), I = new Float32Array(n), Dd = new Float32Array(n);
    for (let i = 0; i < n; i++) { const b = atan2(i + 0.5 - n / 2, f), h = e.w.ray(c.x, c.y, c.th + b, p.maxR); if (h.d < p.maxR && h.d > 0.2) { const d = h.d + e.r.n(sig(p, h.d)); P[i] = [d * cos(b), d * sin(b)]; Dd[i] = d; I[i] = min(1, max(0, e.w.tex(h.key, h.s) + e.r.n(0.01))); } else I[i] = 0.92; }
    for (let i = 1; i < n - 1; i++) if (P[i] && P[i - 1] && P[i + 1]) { const tx = P[i + 1][0] - P[i - 1][0], ty = P[i + 1][1] - P[i - 1][1], l = hypot(tx, ty); if (l > 1e-4 && l < 0.04 + 0.06 * Dd[i]) { let nx = -ty / l, ny = tx / l; if (nx * P[i][0] + ny * P[i][1] > 0) { nx = -nx; ny = -ny; } N[i] = [nx, ny]; } }
    return { P, N, I, n };
  },
  node(e) { e.nodes.push({ x: e.x.slice(), t: e.fr }); },
  store(e, z) { if (e.fr % 6 === 0) { e.frames.push({ z, k: e.nodes.length - 1, rel: H.rel(this.np(e.nodes.at(-1)), this.np({ x: e.x })) }); if (e.frames.length > 1500) e.frames.shift(); } },
  np: o => ({ x: o.x[0], y: o.x[1], th: o.x[2] }),
  render(e, x, keep) { // project surfels into a virtual camera at x: index map of the nearest surfel per pixel
    const p = e.p, n = p.npx, f = e.f, M = new Array(n).fill(null), Z = new Float32Array(n).fill(1e9);
    for (const s of e.S) { if (!keep(s)) continue; const q = inC(x, s.p); if (q[0] < 0.15 || q[0] > p.maxR + 0.5) continue; const vx = s.p[0] - x[0], vy = s.p[1] - x[1]; if (s.n[0] * vx + s.n[1] * vy > 0) continue;
      const u = f * q[1] / q[0] + n / 2, rp = max(0.5, s.r * f / q[0]); for (let i = floor(u - rp + 0.5); i <= floor(u + rp - 0.5); i++) { if (i < 0 || i >= n) continue; if (q[0] < Z[i] - 0.02 || (abs(q[0] - Z[i]) <= 0.02 && M[i] && s.w > M[i].w)) { Z[i] = min(Z[i], q[0]); M[i] = s; } } }
    return M;
  },
  icp(e, z, x0, M, xM, its) { // point-to-plane ICP with projective association, plus a photometric term on the model's colours
    const p = e.p, n = p.npx, f = e.f; let x = x0.slice(), rms = 0, cnt = 0;
    for (let it = 0; it < its; it++) {
      const A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], g = [0, 0, 0], c = cos(x[2]), s = sin(x[2]); let ss = 0; cnt = 0;
      for (let i = 0; i < n; i++) { const P = z.P[i]; if (!P || !z.N[i]) continue; const W = tw(x, P), q = inC(xM, W); if (q[0] < 0.1) continue; const u = floor(f * q[1] / q[0] + n / 2); if (u < 0 || u >= n) continue; const S = M[u]; if (!S || S.w < p.conf) continue;
        const d = [W[0] - S.p[0], W[1] - S.p[1]]; if (hypot(d[0], d[1]) > 0.12) continue; const Nw = rw(x, z.N[i]); if (Nw[0] * S.n[0] + Nw[1] * S.n[1] < 0.85) continue;
        const r = S.n[0] * d[0] + S.n[1] * d[1], sg = sig(p, hypot(P[0], P[1])), k = 2.5 * sg, w = (abs(r) <= k ? 1 : k / abs(r)) / (sg * sg), J = [S.n[0], S.n[1], S.n[0] * (-s * P[0] - c * P[1]) + S.n[1] * (c * P[0] - s * P[1])];
        for (let a = 0; a < 3; a++) { g[a] += w * J[a] * r; for (let b = 0; b < 3; b++) A[a][b] += w * J[a] * J[b]; } ss += r * r; cnt++; }
      if (p.rgb > 0) for (let i = 0; i < n; i += 1) { const S = M[i]; if (!S || S.w < p.conf) continue; const q = inC(x, S.p); if (q[0] < 0.15) continue; const u = f * q[1] / q[0] + n / 2; if (u < 2 || u > n - 2) continue;
        const r = at(z.I, u) - S.c, gx = 0.5 * (at(z.I, u + 1) - at(z.I, u - 1)), i2 = 1 / (q[0] * q[0]), sI = 0.03, k = 2 * sI, w = p.rgb * (abs(r) <= k ? 1 : k / abs(r)) / (sI * sI), J = [gx * f * (s * q[0] + c * q[1]) * i2, gx * f * (-c * q[0] + s * q[1]) * i2, -gx * f * (q[0] * q[0] + q[1] * q[1]) * i2];
        for (let a = 0; a < 3; a++) { g[a] += w * J[a] * r; for (let b = 0; b < 3; b++) A[a][b] += w * J[a] * J[b]; } }
      if (cnt < 8) break; for (let a = 0; a < 3; a++) A[a][a] += 1e-6 * (1 + A[a][a]); const dx = H.L.mv(H.L.inv(A), g.map(v => -v)); x = [x[0] + dx[0], x[1] + dx[1], x[2] + dx[2]]; rms = sqrt(ss / cnt);
      if (hypot(dx[0], dx[1]) < 1e-5 && abs(dx[2]) < 1e-5) break; }
    return { x, rms, n: cnt };
  },
  fuse(e, z, x, all, kk) { // confidence-weighted surfel fusion; unmatched pixels start new (unstable) surfels
    const p = e.p, n = p.npx, f = e.f, now = e.fr, M = this.render(e, x, s => all || now - s.t <= p.win), k = kk ?? e.nodes.length - 1;
    for (let i = 0; i < n; i++) { const P = z.P[i]; if (!P || !z.N[i]) continue; const W = tw(x, P), Nw = rw(x, z.N[i]), d = hypot(P[0], P[1]), sg = sig(p, d), S = M[i];
      if (S && hypot(W[0] - S.p[0], W[1] - S.p[1]) < max(3 * sg, 0.03) && S.n[0] * Nw[0] + S.n[1] * Nw[1] > 0.7) { const w2 = S.w + 1; S.p = [(S.w * S.p[0] + W[0]) / w2, (S.w * S.p[1] + W[1]) / w2]; const nx = S.w * S.n[0] + Nw[0], ny = S.w * S.n[1] + Nw[1], l = hypot(nx, ny); S.n = [nx / l, ny / l]; S.c = (S.w * S.c + z.I[i]) / w2; S.r = min(S.r, 0.7 * d / f); S.w = min(40, w2); S.t = now; S.k = k; }
      else if (!S || inC(x, S.p)[0] > P[0] + 3 * sg) e.S.push({ p: W, n: Nw, c: z.I[i], r: 0.7 * d / f, w: 1, t: now, born: now, k }); }
    // unstable surfels that were never confirmed are removed
    if (now % 5 === 0) e.S = e.S.filter(s => s.w >= p.conf || now - s.born < 15); if (now % 300 === 0) this.thin(e); if (e.S.length > 9000) e.S.splice(0, e.S.length - 9000);
  },
  thin(e) { // merge duplicates: repeated passes lay new surfels over old ones, so of the inactive surfels in one 2 cm cell facing the same way only the most confident stays
    const p = e.p, B = new Map(), key = s => floor(s.p[0] / 0.02) + ',' + floor(s.p[1] / 0.02) + ',' + floor((atan2(s.n[1], s.n[0]) + PI / 4 + 2 * PI) / (PI / 2)) % 4, old = s => s.w >= p.conf && e.fr - s.t > p.win;
    for (const s of e.S) if (old(s)) { const k = key(s), b = B.get(k); if (!b || s.w > b.w) B.set(k, s); } e.S = e.S.filter(s => !old(s) || B.get(key(s)) === s);
  },
  step(e) { // the depth camera runs at fps frames per simulation step (30 Hz by default): ICP with projective association needs small motions
    const p = e.p, t0 = performance.now(), p0 = { ...e.sim.p }; e.sim.step(); const p1 = e.sim.p, nf = max(1, p.fps | 0);
    for (let k = 1; k <= nf; k++) { const t = k / nf; this.frame(e, H.camOf({ x: p0.x + (p1.x - p0.x) * t, y: p0.y + (p1.y - p0.y) * t, th: p0.th + wrap(p1.th - p0.th) * t })); }
    const c = H.camOf(p1); e.err.push(hypot(e.x[0] - c.x, e.x[1] - c.y), abs(wrap(e.x[2] - c.th)) / D); e.pathT.push({ x: e.x[0], y: e.x[1] }); if (e.pathT.length > 1500) e.pathT.shift();
    e.icpS.push(e.icpRms * 1000); e.nS.push(e.S.length); if (e.lcFlash) e.lcFlash--; e.ms = 0.85 * e.ms + 0.15 * (performance.now() - t0);
  },
  frame(e, c) {
    const p = e.p; e.fr++; const z = this.sense(e, c); e.z = z;
    // frame-to-model tracking from the constant-velocity prediction
    const dl = H.rel(this.np({ x: e.xp }), this.np({ x: e.x })), pr = H.oplus(this.np({ x: e.x }), dl), pred = [pr.x, pr.y, pr.th];
    const M = this.render(e, pred, s => e.fr - s.t <= p.win), T = this.icp(e, z, pred, M, pred, p.its); e.icpRms = T.rms; e.icpN = T.n;
    e.xp = e.x; e.x = T.n >= 8 ? T.x : pred;
    if (e.fr % 6 === 0) this.node(e);
    if (p.lc && e.fr % 9 === 0 && e.fr > p.win + 20) this.loop(e, z);
    this.fuse(e, z, e.x, false); this.store(e, z);
  },
  loop(e, z) { // register the live frame against the inactive part of the map; if it fits better somewhere else, close the loop
    const p = e.p, now = e.fr, Mi = this.render(e, e.x, s => now - s.t > p.win && s.w >= p.conf); let cov = 0, valid = 0, tsum = 0; const seen = [];
    for (let i = 0; i < p.npx; i++) { if (z.P[i]) valid++; if (Mi[i]) { cov++; tsum += Mi[i].t; seen.push(Mi[i]); } }
    if (cov < 0.35 * valid || cov < 20) return; const t0 = performance.now();
    const R = this.icp(e, z, e.x, Mi, e.x, 15); if (R.n < 0.3 * valid || R.rms > 0.02) return;
    const d = H.rel(this.np({ x: e.x }), this.np({ x: R.x })); if (hypot(d.x, d.y) < 0.004 && abs(d.th) < 0.2 * D) { for (const s of seen) s.t = now; return; } if (hypot(d.x, d.y) > 0.6 || abs(d.th) > 20 * D) return;
    // pose graph over the trajectory nodes: odometry chain, old part fixed, plus the loop constraint
    const tOld = tsum / cov, kOld = e.nodes.reduce((b, nd, i) => abs(nd.t - tOld) < abs(e.nodes[b].t - tOld) ? i : b, 0), kNow = e.nodes.length - 1; if (kNow - kOld < 5) return;
    const G = new H.PG(); e.nodes.forEach(nd => G.add(this.np(nd))); G.fix = new Set(); for (let i = 0; i <= kOld; i++) G.fix.add(i);
    for (let i = 1; i < e.nodes.length; i++) G.edge(i - 1, i, H.rel(this.np(e.nodes[i - 1]), this.np(e.nodes[i])), [40, 40, 80]);
    const xr = this.np({ x: R.x }), xn = this.np(e.nodes[kNow]), zNow = H.oplus(xr, H.rel(this.np({ x: e.x }), xn)); G.edge(kOld, kNow, H.rel(this.np(e.nodes[kOld]), zNow), [100, 100, 200], { lc: true }); G.solve(10);
    const old = e.nodes.map(nd => nd.x.slice()); e.nodes.forEach((nd, i) => { const q = G.p[i]; nd.x = [q.x, q.y, q.th]; });
    const corr = i => { const a = this.np({ x: old[i] }), b = this.np(e.nodes[i]); return [a, b]; };
    if (p.corr === 'reint') { // BundleFusion-style: optimised poses, then the whole model is rebuilt from the stored frames
      e.S = []; const keepFr = e.fr; for (const F of e.frames.slice(-900)) { const k = min(F.k, e.nodes.length - 1), P = H.oplus(this.np(e.nodes[k]), F.rel); e.fr = e.nodes[k].t; this.fuse(e, F.z, [P.x, P.y, P.th], true, k); } e.fr = keepFr; for (const s of e.S) s.t = keepFr;
    } else { // ElasticFusion-style: every surfel moves with the node it was last fused under (a deformation graph with one node per surfel)
      for (const s of e.S) { const k = min(s.k, e.nodes.length - 1), [a, b] = corr(k), q = H.rel(a, { x: s.p[0], y: s.p[1], th: 0 }), w = H.oplus(b, q), dth = b.th - a.th; s.p = [w.x, w.y]; s.n = [cos(dth) * s.n[0] - sin(dth) * s.n[1], sin(dth) * s.n[0] + cos(dth) * s.n[1]]; }
      for (const s of seen) s.t = now; }
    // the live pose and its velocity follow the corrected current node
    const [a, b] = corr(kNow), fix = x2 => { const q = H.oplus(b, H.rel(a, this.np({ x: x2 }))); return [q.x, q.y, q.th]; }; e.x = fix(e.x); e.xp = fix(e.xp);
    e.lc++; e.lcFlash = 30; e.lcPair = [kOld, kNow]; e.lcMs = performance.now() - t0;
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, p = e.p, v = e.v = H.view(m, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx, now = e.fr;
    H.dMaze(g, v, w, { a: 0.14 });
    c.save(); c.lineCap = 'round';
    for (const S of e.S) { const act = now - S.t <= p.win, st = S.w >= p.conf, tx = -S.n[1], ty = S.n[0], L2 = max(0.012, S.r * 1.2); c.strokeStyle = !st ? g.c.a('mut', 0.25) : act ? g.c.a('acc', 0.35 + 0.6 * min(1, S.w / 15)) : g.c.a('ink', 0.4); c.lineWidth = st ? 2 : 1; c.beginPath(); c.moveTo(v.X(S.p[0] - tx * L2), v.Y(S.p[1] - ty * L2)); c.lineTo(v.X(S.p[0] + tx * L2), v.Y(S.p[1] + ty * L2)); c.stroke(); }
    c.restore();
    H.dPath(g, v, e.sim.traj.slice(-800).map(q => H.camOf(q)), g.c.a('ink', 0.3), 1.2); H.dPath(g, v, e.pathT, g.c.a('blue', 0.8), 1.4);
    if (e.lcFlash && e.lcPair) { const A = e.nodes[e.lcPair[0]], B = e.nodes[e.lcPair[1]]; if (A && B) { c.save(); c.strokeStyle = g.c.a('plum', min(1, e.lcFlash / 20)); c.lineWidth = 3; c.setLineDash([5, 4]); c.beginPath(); c.moveTo(v.X(A.x[0]), v.Y(A.x[1])); c.lineTo(v.X(B.x[0]), v.Y(B.x[1])); c.stroke(); c.restore(); } }
    const est = { x: e.x[0], y: e.x[1], th: e.x[2] }; H.fov(g, v, est, p.fov * D, p.maxR * 0.5, 'blue');
    if (e.z) H.dPts(g, v, e.z.P.filter(Boolean).map(P => tw(e.x, P)), g.c.blue, 1.3);
    H.dRobot(g, v, H.camOf(e.sim.p), g.c.ink, 0.1); H.dRobot(g, v, est, g.c.blue, 0.09, { fill: 'transparent' });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Position error (cm)', lo: 0 });
    H.plot(g, rr[1], [{ d: e.icpS.d, c: 'blue' }], { title: 'ICP residual (mm, rms)', lo: 0 });
  },
  stats(e) { const p = e.p, st = e.S.filter(s => s.w >= p.conf).length, act = e.S.filter(s => e.fr - s.t <= p.win && s.w >= p.conf).length;
    return [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Heading error', (e.err.th.d.at(-1) || 0).toFixed(2) + '°'], ['Stable surfels', st], ['Active surfels', act], ['Loop closures', e.lc + (e.lc ? ` (last ${e.lcMs.toFixed(0)} ms)` : '')], ['Frame time', e.ms.toFixed(1) + ' ms']]; },
  leg: () => [['ink', 'True camera path'], ['blue', 'Estimate and live depth'], ['acc', 'Active surfels (darker = more confident)'], ['mut', 'Inactive or unstable surfels', 's']],
  click(e, x, y) { e.sim.goal(x, y); },
});
})();
