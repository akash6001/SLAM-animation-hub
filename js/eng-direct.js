/* eng-direct.js: direct (photometric) visual odometry on the 1D camera image. No feature descriptors: pixels are compared by intensity.
   LSD-SLAM: semi-dense inverse depth on every high-gradient keyframe pixel, refined by small-baseline stereo (a Kalman depth filter); frames are tracked against the keyframe.
   DSO: sparse points with a sliding-window photometric bundle adjustment over poses, inverse depths and affine brightness (exposure).
   SVO: sparse image alignment frame to frame, feature alignment against keyframe patches, motion-only refinement, and a Gaussian × uniform depth filter for new points. */
(() => {
'use strict';
const { sin, cos, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot } = Math, D = PI / 180, wrap = H.wrap, NPX = 320, LV = 4, L = H.L;
const at = (I, u) => { const n = I.length, i = floor(u - 0.5), t = u - 0.5 - i, i0 = i < 0 ? 0 : i >= n ? n - 1 : i, i1 = i + 1 < 0 ? 0 : i + 1 >= n ? n - 1 : i + 1; return I[i0] + (I[i1] - I[i0]) * t; };
const gr = (I, u) => 0.5 * (at(I, u + 1) - at(I, u - 1));
const pyr = I => { const P = [I]; for (let l = 1; l < LV; l++) { const A = P[l - 1], o = new Float32Array(A.length >> 1); for (let i = 0; i < o.length; i++) o[i] = 0.5 * (A[2 * i] + A[2 * i + 1]); P.push(o); } return P; };
const toW = (K, u, r, f) => { const xc = 1 / r, yc = (u - NPX / 2) * xc / f, c = cos(K[2]), s = sin(K[2]); return [K[0] + c * xc - s * yc, K[1] + s * xc + c * yc]; };
const uOf = (x, X, f) => { const c = cos(x[2]), s = sin(x[2]), dx = X[0] - x[0], dy = X[1] - x[1], xc = c * dx + s * dy; return xc < 0.08 ? null : [f * (-s * dx + c * dy) / xc + NPX / 2, xc]; };
const hub = (rn, k) => abs(rn) <= k ? 1 : k / abs(rn);
const Rl = (P, u) => P.map((I, l) => at(I, u / (1 << l)));

/* photometric alignment, coarse to fine. Points q = { X (world), R: reference intensity per pyramid level, du: pixel spread from depth uncertainty }.
   Model: I(u) = a·R + b. Levenberg–Marquardt on (x, y, θ) and, with aff, on (a, b). */
const track = (e, Q, Pc, x0, ab, aff, its = 6, alt) => {
  const p = e.p, f = e.f, np = aff ? 5 : 3, k = p.hub, s0 = p.ns * p.ns + 4e-4; let x = x0.slice(), a = ab[0], b = ab[1];
  const ev = (x, a, b, l, A, g) => { const I = Pc[l], sc = 1 / (1 << l), fl = f * sc, c = cos(x[2]), s = sin(x[2]), st = l ? 1 << (l - 1) : 1; let E = 0, cnt = 0, nin = 0, ss = 0;
    for (let i = 0; i < Q.length; i += st) { const q = Q[i], dx = q.X[0] - x[0], dy = q.X[1] - x[1], xc = c * dx + s * dy, yc = -s * dx + c * dy; if (xc < 0.1) continue; const u = (f * yc / xc + NPX / 2) * sc; if (u < 1.5 || u > I.length - 1.5) continue;
      const gx = gr(I, u), sv = s0 + (gx * max(0.5, q.du * sc)) ** 2, r = at(I, u) - (a * q.R[l] + b), rn = r / sqrt(sv), w = hub(rn, k) / sv; cnt++; ss += r * r; if (abs(rn) < k) nin++;
      E += abs(rn) <= k ? 0.5 * rn * rn : k * (abs(rn) - 0.5 * k);
      if (A) { const i2 = 1 / (xc * xc), J = [gx * fl * (s * xc + c * yc) * i2, gx * fl * (-c * xc + s * yc) * i2, -gx * fl * (xc * xc + yc * yc) * i2, -q.R[l], -1];
        for (let m = 0; m < np; m++) { g[m] += w * J[m] * r; for (let m2 = 0; m2 < np; m2++) A[m][m2] += w * J[m] * J[m2]; } } }
    if (aff) { const sa = max(0.006, 1.5 * p.ex / sqrt(max(1, p.fps))), sb = 0.4 * sa, pa = (a - ab[0]) / sa, pb = (b - ab[1]) / sb, s2 = max(1, cnt) / 50; E += 0.5 * (pa * pa + pb * pb) * s2; if (A) { A[3][3] += s2 / sa ** 2; g[3] += s2 * (a - ab[0]) / sa ** 2; A[4][4] += s2 / sb ** 2; g[4] += s2 * (b - ab[1]) / sb ** 2; } }
    return { E, cnt, nin, rms: cnt ? sqrt(ss / cnt) : 1 }; };
  const solveL = (x, a, b, l, its) => { let lam = 1e-4;
    for (let it = 0; it < its; it++) { const A = Array.from({ length: np }, () => new Array(np).fill(0)), g = new Array(np).fill(0), r0 = ev(x, a, b, l, A, g); if (r0.cnt < 6) break; let ok = false;
      for (let t = 0; t < 4 && !ok; t++) { const M = A.map((row, i) => row.map((v, j) => i === j ? v * (1 + lam) + 1e-9 : v)), d = L.mv(L.inv(M), g.map(v => -v)), x2 = [x[0] + d[0], x[1] + d[1], x[2] + d[2]], a2 = aff ? a + d[3] : a, b2 = aff ? b + d[4] : b, r1 = ev(x2, a2, b2, l);
        if (r1.cnt >= 6 && r1.E / r1.cnt <= r0.E / r0.cnt) { x = x2; a = a2; b = b2; lam = max(1e-6, lam / 3); ok = true; if (hypot(d[0], d[1]) < 1e-6 && abs(d[2]) < 1e-7) it = its; } else lam *= 10; }
      if (!ok) break; }
    return { x, a, b }; };
  // the photometric cost has a narrow basin, so on the coarsest level try a fan of start poses (the motion prior, no motion, and rotations of it), optimise each, and keep the best, as DSO does
  { const s0l = solveL(x0, a, b, LV - 1, 5), r0 = ev(s0l.x, s0l.a, s0l.b, LV - 1), c0 = r0.cnt >= 6 ? r0.E / r0.cnt : Infinity; let best = { c: c0, sol: s0l };
    if (!e.p.nofan && c0 > max(0.6, 2 * (e.lastC || 0.5))) { const xs = [x0, ...(alt || [])]; for (const xb of xs) for (let k2 = -3; k2 <= 3; k2++) { if (!k2 && xb === x0) continue; const sol = solveL([xb[0], xb[1], xb[2] + k2 * 1.5 * D], a, b, LV - 1, 4), r = ev(sol.x, sol.a, sol.b, LV - 1); if (r.cnt >= max(6, 0.6 * r0.cnt) && r.E / r.cnt < 0.6 * best.c) best = { c: r.E / r.cnt, sol }; } }
    ({ x, a, b } = best.sol); e.lastC = best.c; }
  for (let l = LV - 1; l >= 0; l--) { ({ x, a, b } = solveL(x, a, b, l, its)); if (e.p.dbgT) { const r2 = ev(x, a, b, l); (e.tdbg || (e.tdbg = [])).push(`l${l} x ${x.map(v => v.toFixed(3))} E/n ${(r2.E / r2.cnt).toFixed(3)} n ${r2.cnt} nin ${r2.nin}`); } }
  const r = ev(x, a, b, 0); return { x, a, b, n: r.cnt, nin: r.nin, rms: r.rms };
};

/* small-baseline stereo: search the current image along the epipolar segment of host pixel u (inverse depth r ± 2σ).
   Returns the matched inverse depth and its variance (geometric + photometric pixel error mapped through dr/du). */
const epi = (e, Kx, KI, u, r, s2, x, I, ka = 1, kb = 0) => {
  const f = e.f, sd = sqrt(s2), lo = max(0.04, r - 2 * sd), hi = min(12, r + 2 * sd), A = uOf(x, toW(Kx, u, lo, f), f), B = uOf(x, toW(Kx, u, hi, f), f); if (!A || !B) return null;
  const len = abs(B[0] - A[0]); if (len < 0.5) return { par: false };
  const N = min(160, ceil(len / 0.4) + 2), C = [], ref = [], sp = len / (N - 1); for (let j = -2; j <= 2; j++) ref.push(ka * at(KI, u + j) + kb);
  let bi = -1, bc = Infinity;
  for (let i = 0; i < N; i++) { const q = uOf(x, toW(Kx, u, lo + (hi - lo) * i / (N - 1), f), f); if (!q || q[0] < 3 || q[0] > NPX - 3) { C.push(Infinity); continue; } let ssd = 0; for (let j = -2; j <= 2; j++) ssd += (at(I, q[0] + j) - ref[j + 2]) ** 2; C.push(ssd); if (ssd < bc) { bc = ssd; bi = i; } }
  if (bi < 0 || bc > e.p.ssd * 5) return { bad: true };
  let c2 = Infinity; for (let i = 0; i < N; i++) if (abs(i - bi) * sp > 2.5 && C[i] < c2) c2 = C[i];
  if (c2 < 1.6 * bc + 1e-4) return { bad: true, amb: true };
  let di = 0; if (bi > 0 && bi < N - 1 && isFinite(C[bi - 1]) && isFinite(C[bi + 1])) { const den = C[bi - 1] - 2 * bc + C[bi + 1]; if (den > 1e-12) di = max(-0.5, min(0.5, 0.5 * (C[bi - 1] - C[bi + 1]) / den)); }
  const rm = lo + (hi - lo) * (bi + di) / (N - 1), q = uOf(x, toW(Kx, u, rm, f), f), g = q ? abs(gr(I, q[0])) : 0, spx = 0.08 + 2 * (e.p.ns ** 2 + 1e-4) / max(1e-4, g * g), drdu = (hi - lo) / len;
  return { r: rm, s2: spx * drdu * drdu, u: q ? q[0] : 0 };
};

H.__track = track;
const pick = (I, n, g, skip) => { const B = max(4, floor(NPX / n)), out = []; for (let s = 3; s < NPX - 3 - B / 2; s += B) { let bi = -1, bg = g; for (let i = s; i < min(NPX - 3, s + B); i++) { const v = abs(gr(I, i + 0.5)); if (v > bg && !(skip && skip(i + 0.5))) { bg = v; bi = i; } } if (bi >= 0) out.push(bi + 0.5); } return out; };

H.eng('direct', {
  sim: true,
  P: { cols: 7, rows: 6, braid: 0.4, feat: 24, fov: 100, ns: 0.01, ex: 0, hub: 1.5, ssd: 0.004, gth: 0.03, kfd: 0.15, kfa: 12, npt: 100, win: 5, aff: true, its: 3, act: 0.1, conv: 200, seedN: 40, stereo: true, fps: 3, speed: 0.5, wmax: 1, mode: 'lsd' },
  init(e) {
    const p = e.p; e.f = (NPX / 2) / Math.tan(p.fov * D / 2); e.sim.wmax = p.wmax; e.err = H.err(); e.scale = H.series(); e.expo = H.series(); e.expoT = H.series(); e.res = H.series();
    e.ea = 1; e.eb = 0; e.kfs = []; e.mps = []; e.seeds = []; e.old = []; e.pathT = []; e.ms = 0; e.fr = 0; e.lost = 0; e.nUsed = 0; e.trueP = []; e.estP = [];
    const c = H.camOf(e.sim.p), fr = this.render(e, c); e.x = [c.x, c.y, c.th]; e.xp = e.x.slice(); e.ab = [1, 0]; e.last = { x: e.x.slice(), P: fr.P, I: fr.I };
    this.newKF(e, fr, true);
  },
  render(e, c) { // camera exposure drifts slowly (gain a, offset b); DSO estimates it, the others assume it is constant
    const p = e.p; if (p.ex > 0) { const q = 1 / sqrt(max(1, p.fps)); e.ea = exp(0.985 * log(e.ea) + e.r.n(p.ex * q)); e.eb = 0.985 * e.eb + e.r.n(p.ex * 0.3 * q); }
    // each pixel integrates light over its width (4 rays per pixel), so edges fall between pixels smoothly as in a real sensor
    const w = e.w, f = e.f, I = new Float32Array(NPX), Dd = new Float32Array(NPX), SS = 4;
    for (let u = 0; u < NPX; u++) { let acc = 0; for (let j = 0; j < SS; j++) { const b = Math.atan2(u + (j + 0.5) / SS - NPX / 2, f), h = w.ray(c.x, c.y, c.th + b, 14); acc += h.d < Infinity ? w.tex(h.key, h.s) : 0.92; if (j === SS >> 1) Dd[u] = h.d < Infinity ? h.d * cos(b) : 0; } I[u] = min(1, max(0, e.ea * acc / SS + e.eb + e.r.n(p.ns))); }
    return { I, P: pyr(I), D: Dd };
  },
  newKF(e, fr, first) {
    const p = e.p, f = e.f, x = p.dbgTrue && e.curC ? [e.curC.x, e.curC.y, e.curC.th] : e.x.slice(), K = { x, I: fr.I, P: fr.P, a: e.ab[0], b: e.ab[1], i: e.kfs.length, pts: [], imm: [], tc: e.curC || H.camOf(e.sim.p) }, prev = e.kfs.at(-1);
    const trueR = u => { const d = fr.D[min(NPX - 1, max(0, floor(u)))]; return d > 0 ? 1 / d : 0; }, known = first || p.stereo;
    // stereo: inverse depth from disparity, σ_r = σ_d / (f·b) with σ_d = 0.5 px and b = 12 cm (the first keyframe is initialised with known scale in both cases)
    const sR = 0.5 / (f * 0.12), initR = u => { const r = trueR(u); return r > 0 ? max(0.03, r + e.r.n(first ? 0.2 * sR : sR)) : 0; }, initS = () => (first ? 0.2 * sR : sR) ** 2;
    const meanR = () => e.kf ? this.meanDepthR(e) : 0.6;
    if (p.mode === 'lsd') {
      if (prev) { for (let i = 0; i < NPX; i += 2) if (prev.ok[i] && sqrt(prev.s2[i]) < 0.1 * prev.r[i]) e.old.push(toW(prev.x, i + 0.5, prev.r[i], f)); if (e.old.length > 4000) e.old.splice(0, e.old.length - 4000); }
      K.r = new Float32Array(NPX); K.s2 = new Float32Array(NPX); K.ok = new Uint8Array(NPX); K.fail = new Uint8Array(NPX);
      // propagate the previous keyframe's depth map into the new keyframe (variance grows with the change in depth)
      if (prev && !known) for (let i = 0; i < NPX; i++) if (prev.ok[i]) { const X = toW(prev.x, i + 0.5, prev.r[i], f), q = uOf(x, X, f); if (!q) continue; const j = floor(q[0]); if (j < 2 || j >= NPX - 2) continue; const r2 = 1 / q[1], s2 = prev.s2[i] * (r2 / prev.r[i]) ** 4 + (0.01 * r2) ** 2; if (!K.ok[j] || r2 > K.r[j] + 2 * sqrt(K.s2[j])) { K.r[j] = r2; K.s2[j] = s2; K.ok[j] = 1; } }
      const mr = meanR();
      for (let i = 2; i < NPX - 2; i++) { if (abs(gr(fr.I, i + 0.5)) < p.gth) { K.ok[i] = 0; continue; } if (K.ok[i]) continue;
        if (known) { const r = initR(i + 0.5); if (r > 0) { K.r[i] = r; K.s2[i] = initS(); K.ok[i] = 1; } continue; }
        let s = 0, n = 0; for (let j = -4; j <= 4; j++) if (K.ok[i + j] && K.s2[i + j] < (0.2 * K.r[i + j]) ** 2) { s += K.r[i + j]; n++; } K.r[i] = n ? s / n : mr; K.s2[i] = (n ? 0.3 : 0.8) ** 2 * K.r[i] ** 2; K.ok[i] = 1; }
    } else if (p.mode === 'dso') {
      const sel = pick(fr.I, p.npt, p.gth);
      if (known) for (const u of sel) { const r = initR(u); if (r > 0) K.pts.push({ u, r, R0: [at(fr.I, u - 1), at(fr.I, u), at(fr.I, u + 1)], h: K, r0: r, s0: sqrt(initS()) }); }
      else { const mr = meanR(); for (const u of sel) K.imm.push({ u, r: mr, s2: (0.8 * mr) ** 2, fail: 0 }); }
      // activate the converged immature points of earlier keyframes, then optimise the window
      for (const Kh of e.kfs) { if (Kh.out) continue; for (const q of Kh.imm) if (q.s2 < (p.act * q.r) ** 2 && q.fail <= 3) Kh.pts.push({ u: q.u, r: q.r, R0: [at(Kh.I, q.u - 1), at(Kh.I, q.u), at(Kh.I, q.u + 1)], h: Kh }); Kh.imm = Kh.imm.filter(q => !(q.s2 < (p.act * q.r) ** 2) && q.fail <= 3); }
    } else {
      const taken = e.mps.map(q => { const o = uOf(x, q.X, f); return o ? o[0] : -99; }), sel = pick(fr.I, p.seedN, p.gth, u => taken.some(t => abs(t - u) < 4));
      if (first) { for (const u of sel) { const r = initR(u); if (r > 0) e.mps.push(this.mp(e, K, u, r)); } }
      else if (known) { for (const u of sel) { const r = initR(u); if (r > 0) e.seeds.push({ h: K, u, mu: r, s2: 4 * initS(), a: 10, b: 10, zr: 10, born: e.fr }); } }
      else { const mr = meanR(); for (const u of sel) e.seeds.push({ h: K, u, mu: mr, s2: (10 / 6) ** 2, a: 10, b: 10, zr: 10, born: e.fr }); }
    }
    e.kfs.push(K); e.kf = K; e.kfRms = 0;
    if (p.mode === 'dso') { const W = e.kfs.filter(k2 => !k2.out); while (W.length > p.win) { const o = W.shift(); o.out = true; for (const q of o.pts) e.old.push(toW(o.x, q.u, q.r, f)); o.pts = []; o.imm = []; } if (e.old.length > 4000) e.old.splice(0, e.old.length - 4000); if (!first) this.ba(e); }
  },
  mp(e, K, u, r) { const pat = []; for (let j = -3; j <= 3; j++) pat.push(at(K.I, u + j)); return { X: toW(K.x, u, r, e.f), h: K, u, r, pat, miss: 0 }; },
  refs(e, pred) { // reference points for tracking
    const p = e.p, f = e.f, Q = [];
    if (p.mode === 'lsd') { const K = e.kf; for (let i = 0; i < NPX; i++) if (K.ok[i]) { const u = i + 0.5, r = K.r[i], s = sqrt(K.s2[i]); if (s > 0.6 * r) continue; const X = toW(K.x, u, r, f), q0 = uOf(pred, X, f), q1 = uOf(pred, toW(K.x, u, r + s, f), f); Q.push({ X, R: Rl(K.P, u), du: q0 && q1 ? min(20, abs(q1[0] - q0[0])) : 5 }); } }
    else if (p.mode === 'dso') { for (const K of e.kfs) if (!K.out) for (const q of K.pts) { const X = toW(K.x, q.u, q.r, f); Q.push({ X, R: Rl(K.P, q.u).map(v => (v - K.b) / K.a), du: 0.3 }); if (p.pat !== false) for (const j of [-1, 1]) Q.push({ X: toW(K.x, q.u + j, q.r, f), R: Rl(K.P, q.u + j).map(v => (v - K.b) / K.a), du: 0.3 }); } }
    else { const lx = e.last.x; for (const m of e.mps) { const o = uOf(lx, m.X, f); if (!o || o[0] < 4 || o[0] > NPX - 4) continue; for (let j = -2; j <= 2; j++) Q.push({ X: toW(lx, o[0] + j, 1 / o[1], f), R: Rl(e.last.P, o[0] + j), du: 0.2 }); } }
    return Q;
  },
  step(e) { // the camera runs at fps frames per simulation step (30 Hz by default), so each frame sees a small motion
    const p = e.p, t0 = performance.now(), p0 = { ...e.sim.p }; e.sim.step(); const p1 = e.sim.p, nf = max(1, p.fps | 0);
    for (let k = 1; k <= nf; k++) { const t = k / nf; this.frame(e, H.camOf({ x: p0.x + (p1.x - p0.x) * t, y: p0.y + (p1.y - p0.y) * t, th: p0.th + wrap(p1.th - p0.th) * t })); }
    const c = H.camOf(p1), x = e.x;
    e.err.push(hypot(x[0] - c.x, x[1] - c.y), abs(wrap(x[2] - c.th)) / D); e.pathT.push({ x: x[0], y: x[1] }); if (e.pathT.length > 1500) e.pathT.shift();
    e.trueP.push([c.x, c.y]); e.estP.push([x[0], x[1]]); if (e.trueP.length > 41) { e.trueP.shift(); e.estP.shift(); }
    if (e.trueP.length > 40) { let dt2 = 0, de = 0; for (let i = 1; i < e.trueP.length; i++) { dt2 += hypot(e.trueP[i][0] - e.trueP[i - 1][0], e.trueP[i][1] - e.trueP[i - 1][1]); de += hypot(e.estP[i][0] - e.estP[i - 1][0], e.estP[i][1] - e.estP[i - 1][1]); } if (dt2 > 0.5) e.scale.push(de / dt2); }
    e.expo.push(e.ab[0]); e.expoT.push(e.ea); e.res.push(e.rms || 0); e.ms = 0.85 * e.ms + 0.15 * (performance.now() - t0);
  },
  frame(e, c) {
    const p = e.p, f = e.f; e.fr++; e.curC = c; const fr = this.render(e, c);
    // constant-velocity prediction, then direct image alignment
    const dl = H.rel({ x: e.xp[0], y: e.xp[1], th: e.xp[2] }, { x: e.x[0], y: e.x[1], th: e.x[2] }), pr = H.oplus({ x: e.x[0], y: e.x[1], th: e.x[2] }, dl), pred = [pr.x, pr.y, pr.th];
    const Q = this.refs(e, pred), aff = p.mode === 'dso' && p.aff, T = track(e, Q, fr.P, pred, aff ? e.ab : [1, 0], aff, p.mode === 'svo' ? 5 : 7, [e.x]);
    let x = T.x; e.nUsed = T.nin; e.rms = T.rms;
    // motion gate: a frame lasts 1/30 s, so a solution far from the motion prior is a wrong minimum (typically a bare wall filling the view)
    const jump = hypot(T.x[0] - pred[0], T.x[1] - pred[1]) > 0.08 || abs(wrap(T.x[2] - pred[2])) > 6 * D;
    if (T.n < 8 || T.nin < 0.25 * T.n || jump) { e.lost++; if (T.n < 8 || jump) x = e.lost > 2 ? e.x.slice() : pred; } else e.lost = 0;
    if (p.mode === 'svo' && !e.lost) x = this.svoRefine(e, fr, x);
    e.xp = e.x; e.x = x; if (aff && !e.lost) e.ab = [T.a, T.b];
    // depth filters
    if (p.mode === 'lsd') this.lsdUpd(e, fr); else if (p.mode === 'dso') this.dsoUpd(e, fr); else this.svoUpd(e, fr);
    // keyframe decision: moved far relative to the scene depth, turned, exposure changed, or too little of the map is visible
    const K = e.kf, d = H.rel({ x: K.x[0], y: K.x[1], th: K.x[2] }, { x: x[0], y: x[1], th: x[2] }), mr = this.meanDepthR(e);
    if (!e.kfRms) e.kfRms = T.rms;
    if (hypot(d.x, d.y) * mr > p.kfd || abs(d.th) > p.kfa * D || (aff && abs(log(e.ab[0] / K.a)) > 0.25) || (p.mode === 'svo' && e.vis < 20) || T.rms > 2.5 * e.kfRms + 0.02 || e.lost > 2) this.newKF(e, fr, false);
    e.last = { x: e.x.slice(), P: fr.P, I: fr.I };
  },
  meanDepthR(e) { const p = e.p; let s = 0, n = 0; if (p.mode === 'lsd') { if (!e.kf) return 0.6; const K = e.kf; for (let i = 0; i < NPX; i++) if (K.ok[i]) { s += K.r[i]; n++; } } else if (p.mode === 'dso') { for (const K of e.kfs) if (!K.out) for (const q of K.pts) { s += q.r; n++; } } else for (const m of e.mps.slice(-80)) { const o = uOf(e.x, m.X, e.f); if (o) { s += 1 / o[1]; n++; } } return n ? s / n : 0.6; },
  lsdUpd(e, fr) { // Kalman depth filter on every semi-dense pixel of the current keyframe
    const K = e.kf, x = e.x; if (e.lost) return; let n = 0;
    for (let i = 0; i < NPX; i++) if (K.ok[i]) { const m = epi(e, K.x, K.I, i + 0.5, K.r[i], K.s2[i], x, fr.I); if (!m || m.par === false) continue; if (m.bad) { if (!m.amb && ++K.fail[i] > 5) K.ok[i] = 0; continue; }
      const d = m.r - K.r[i]; if (d * d > 9 * (m.s2 + K.s2[i])) { if (++K.fail[i] > 5) K.ok[i] = 0; continue; }
      K.r[i] = (K.r[i] * m.s2 + m.r * K.s2[i]) / (m.s2 + K.s2[i]); K.s2[i] = K.s2[i] * m.s2 / (K.s2[i] + m.s2); if (K.fail[i]) K.fail[i]--; n++; }
    e.upd = n;
  },
  dsoUpd(e, fr) { // immature points: depth by epipolar search (with the affine brightness transfer), activated at the next keyframe
    const x = e.x; if (e.lost) return;
    for (const K of e.kfs) if (!K.out) for (const q of K.imm) { if (q.fail > 3) continue; const ka = e.ab[0] / K.a, kb = e.ab[1] - ka * K.b, m = epi(e, K.x, K.I, q.u, q.r, q.s2, x, fr.I, ka, kb); if (!m || m.par === false) continue; if (m.bad) { if (!m.amb) q.fail++; continue; }
      const d = m.r - q.r; if (d * d > 9 * (m.s2 + q.s2)) { q.fail++; continue; } q.r = (q.r * m.s2 + m.r * q.s2) / (m.s2 + q.s2); q.s2 = q.s2 * m.s2 / (q.s2 + m.s2); }
  },
  ba(e) { // sliding-window photometric bundle adjustment: poses, affine (a, b) per keyframe, inverse depth per point. Schur complement on the points.
    const p = e.p, f = e.f, W = e.kfs.filter(K => !K.out), nk = W.length; if (nk < 2) return; const t0 = performance.now();
    const C = 5 * nk, idx = new Map(W.map((K, i) => [K, i])), pts = []; for (const K of W) for (const q of K.pts) pts.push(q);
    const fixed = i => p.baFix ? [0, 1, 2, 3, 4] : i === 0 ? [0, 1, 2, 3, 4] : i === 1 ? [0, 1, 2] : [];
    // residuals are normalised by the expected error (image noise plus a 0.3 px position error through the gradient), like DSO's gradient-dependent weights
    const par = W.map(K => [K.x[0], K.x[1], K.x[2], K.a, K.b]), k = p.hub, s0 = p.ns * p.ns + 4e-5;
    const PT = p.pat !== false ? [-1, 0, 1] : [0], resid = (q, hP, tP, r, It) => { const o = []; for (const j of PT) { const X = toW(hP, q.u + j, r, f), u = uOf(tP, X, f); if (!u || u[0] < 2 || u[0] > NPX - 2) return null; const g = gr(It, u[0]); o.push((at(It, u[0]) - ((tP[3] / hP[3]) * (q.R0[j + 1] - hP[4]) + tP[4])) / sqrt(s0 + 0.09 * g * g)); } return o; };
    const par0 = par.map(v => v.slice()), npt = max(1, pts.length);
    const PS = [0.02, 0.02, 1 * D, 0.03, 0.01], pw = npt / 20;
    // the set of observations is fixed for the whole optimisation: an observation pushed out of the image costs as much as a gross outlier,
    // otherwise the optimiser could lower the cost by moving points out of view
    const pairs = []; pts.forEach((q, pi) => { const h = idx.get(q.h); W.forEach((Kt, t) => { if (t !== h && resid(q, par[h], par[t], q.r, Kt.I)) pairs.push([pi, h, t]); }); });
    const outPen = PT.length * k * (4 - 0.5 * k);
    const cost = (P2, R2) => { let E = 0; pts.forEach((q, pi) => { if (q.s0) E += 0.5 * ((R2[pi] - q.r0) / q.s0) ** 2; }); for (let i = 1; i < nk; i++) for (let m = 0; m < 5; m++) E += 0.5 * ((P2[i][m] - par0[i][m]) / PS[m]) ** 2 * pw; for (const [pi, h, t] of pairs) { const o = resid(pts[pi], P2[h], P2[t], R2[pi], W[t].I); if (o) for (const v of o) E += abs(v) <= k ? 0.5 * v * v : k * (abs(v) - 0.5 * k); else E += outPen; } return E; };
    let R = pts.map(q => q.r), lam = 1e-3, E0 = cost(par, R); if (p.dbgBA) { const pt = W.map(K => [K.tc.x, K.tc.y, K.tc.th, K.a, K.b]); e.baT = (e.baT || []); e.baT.push(`E est ${E0.toFixed(1)} E true-pose ${cost(pt, R).toFixed(1)}`); } const E00 = E0, errB = W.map(K => (hypot(K.x[0] - K.tc.x, K.x[1] - K.tc.y) * 100).toFixed(1)).join(',');
    for (let it = 0; it < p.its; it++) {
      const Hcc = new Float64Array(C * C), bc = new Float64Array(C), Hcp = pts.map(() => new Float64Array(C)), Hpp = new Float64Array(pts.length), bp = new Float64Array(pts.length), J = new Float64Array(10), ids = new Int32Array(10);
      for (const [pi, h, t] of pairs) { const q = pts[pi], Kt = W[t]; { const r0 = resid(q, par[h], par[t], R[pi], Kt.I); if (!r0) continue;
        const P0 = par[h], P1 = par[t], c = cos(P1[2]), s = sin(P1[2]), Hq = Hcp[pi]; for (let m = 0; m < 5; m++) { ids[2 * m] = 5 * h + m; ids[2 * m + 1] = 5 * t + m; }
        for (let n = 0; n < PT.length; n++) { // chain rule: residual → image position u → world point → poses and inverse depth; the brightness terms are direct
          const j = PT[n], X = toW(P0, q.u + j, R[pi], f), dx = X[0] - P1[0], dy = X[1] - P1[1], xc = c * dx + s * dy, yc = -s * dx + c * dy, fi = f / (xc * xc), u = f * yc / xc + NPX / 2, gx = fi * (-s * xc - c * yc), gy = fi * (c * xc - s * yc);
          const bright = q.R0[j + 1] - P0[4], ar = P1[3] / P0[3], md = ar * bright + P1[4], g = gr(Kt.I, u), g2 = gr(Kt.I, u + 1e-4), si = 1 / sqrt(s0 + 0.09 * g * g), ru = ((at(Kt.I, u + 1e-4) - md) / sqrt(s0 + 0.09 * g2 * g2) - (at(Kt.I, u) - md) * si) / 1e-4;
          J[0] = ru * gx; J[1] = -J[0]; J[2] = ru * gy; J[3] = -J[2]; J[4] = ru * (gy * (X[0] - P0[0]) - gx * (X[1] - P0[1])); J[5] = -ru * fi * (xc * xc + yc * yc); J[6] = ar * bright / P0[3] * si; J[7] = -bright / P0[3] * si; J[8] = ar * si; J[9] = -si;
          const Jr = -ru * (gx * (X[0] - P0[0]) + gy * (X[1] - P0[1])) / R[pi], rj = r0[n], w = hub(rj, k);
          for (let a = 0; a < 10; a++) { const wa = w * J[a], ia = ids[a]; bc[ia] += wa * rj; Hq[ia] += wa * Jr; for (let b = 0; b < 10; b++) Hcc[ia * C + ids[b]] += wa * J[b]; } Hpp[pi] += w * Jr * Jr; bp[pi] += w * Jr * rj; } } }
      // stereo DSO: each point also keeps its static stereo (left–right) constraint on inverse depth
      pts.forEach((q, pi) => { if (q.s0) { Hpp[pi] += 1 / q.s0 ** 2; bp[pi] += (R[pi] - q.r0) / q.s0 ** 2; } });
      for (let i = 0; i < nk; i++) { for (const m of fixed(i)) Hcc[(5 * i + m) * (C + 1)] += 1e12; if (!p.aff) { Hcc[(5 * i + 3) * (C + 1)] += 1e12; Hcc[(5 * i + 4) * (C + 1)] += 1e12; } if (i) for (let m = 0; m < 5; m++) { const wm = pw / PS[m] ** 2; Hcc[(5 * i + m) * (C + 1)] += wm; bc[5 * i + m] += wm * (par[i][m] - par0[i][m]); } }
      let ok = false;
      for (let tr = 0; tr < 4 && !ok; tr++) {
        const S = Float64Array.from(Hcc), g = Array.from(bc); for (let i = 0; i < C; i++) S[i * (C + 1)] = S[i * (C + 1)] * (1 + lam) + 1e-9;
        pts.forEach((q, pi) => { const hp = Hpp[pi] * (1 + lam) + 1e-6, v = Hcp[pi]; for (let i = 0; i < C; i++) { if (!v[i]) continue; const vi = v[i] / hp; g[i] -= vi * bp[pi]; for (let j = 0; j < C; j++) S[i * C + j] -= vi * v[j]; } });
        const dc = L.mv(L.inv(Array.from({ length: C }, (_, i) => Array.from(S.subarray(i * C, i * C + C)))), g.map(v => -v)), P2 = par.map((v, i) => v.map((y, m) => y + dc[5 * i + m])), R2 = R.map((r, pi) => { let s = bp[pi]; for (let i = 0; i < C; i++) s += Hcp[pi][i] * dc[i]; return max(0.03, min(10, r - s / (Hpp[pi] * (1 + lam) + 1e-6))); });
        const E1 = cost(P2, R2); if (E1 < E0) { for (let i = 0; i < nk; i++) par[i] = P2[i]; R = R2; E0 = E1; lam = max(1e-6, lam / 4); ok = true; } else lam *= 10; }
      if (!ok) break; }
    if (p.dbgD) { const tr = q => { const K = q.h, b = Math.atan2(q.u - NPX / 2, f), hh = e.w.ray(K.tc.x, K.tc.y, K.tc.th + b, 14); return hh.d < Infinity ? 1 / (hh.d * cos(b)) : 0; }; const a0 = [], a1 = []; pts.forEach((q, pi) => { const t = tr(q); if (!t) return; a0.push(abs(q.r - t)); a1.push(abs(R[pi] - t)); }); a0.sort((x, y) => x - y); a1.sort((x, y) => x - y); const md = a => a[a.length >> 1].toFixed(4), p9 = a => a[floor(a.length * 0.9)].toFixed(4); (e.dLog || (e.dLog = [])).push(`depth err median ${md(a0)} -> ${md(a1)}  p90 ${p9(a0)} -> ${p9(a1)} n ${a0.length}`); }
    W.forEach((K, i) => { K.x = par[i].slice(0, 3); K.a = par[i][3]; K.b = par[i][4]; }); pts.forEach((q, pi) => { q.r = R[pi]; });
    // drop points with large residuals in every other keyframe (occluded or mismatched)
    for (const K of W) K.pts = K.pts.filter(q => { const h = idx.get(K); let s = 0, n = 0; W.forEach((Kt, t) => { if (t === h) return; const o = resid(q, par[h], par[t], q.r, Kt.I); if (o) for (const v of o) { s += abs(v); n++; } }); return !n || s / n < 2.5 * k; });
    // the newest keyframe's pose moved: carry the current frame with it
    const Kn = W.at(-1), dv = H.rel({ x: e.x[0], y: e.x[1], th: e.x[2] }, { x: e.xp[0], y: e.xp[1], th: e.xp[2] }), xp = H.oplus({ x: Kn.x[0], y: Kn.x[1], th: Kn.x[2] }, dv); e.x = Kn.x.slice(); e.xp = [xp.x, xp.y, xp.th]; e.ab = [Kn.a, Kn.b]; e.baMs = performance.now() - t0;
    if (p.dbgBA) (e.baLog || (e.baLog = [])).push(`BA nk ${nk} pts ${pts.length} E ${E00.toFixed(1)}->${E0.toFixed(1)} kf err before ${errB} after ${W.map(K => (hypot(K.x[0] - K.tc.x, K.x[1] - K.tc.y) * 100).toFixed(1)).join(',')}`);
  },
  svoRefine(e, fr, x0) { // feature alignment (each map point's keyframe patch, warped by depth, aligned in 1D) then motion-only bundle adjustment
    const p = e.p, f = e.f, M = []; let vis = 0;
    for (const m of e.mps) { const o = uOf(x0, m.X, f); if (!o || o[0] < 6 || o[0] > NPX - 6) continue; vis++;
      const a1 = uOf(x0, toW(m.h.x, m.u + 1, m.r, f), f), a0 = uOf(x0, toW(m.h.x, m.u - 1, m.r, f), f), sc = a1 && a0 ? (a1[0] - a0[0]) / 2 : 1; if (!(sc > 0.3 && sc < 3)) { m.miss++; continue; }
      const cost = u => { let s = 0; for (let j = -3; j <= 3; j++) s += (at(fr.I, u + j * sc) - m.pat[j + 3]) ** 2; return s; };
      let bu = o[0], bc = Infinity; for (let du = -2.5; du <= 2.5; du += 0.25) { const c2 = cost(o[0] + du); if (c2 < bc) { bc = c2; bu = o[0] + du; } }
      if (bc > p.ssd * 7) { m.miss++; continue; } const cm = cost(bu - 0.25), cp = cost(bu + 0.25), den = cm - 2 * bc + cp; if (den > 1e-12) bu += max(-0.25, min(0.25, 0.125 * (cm - cp) / den));
      m.miss = 0; M.push({ l: m.X, z: bu, m }); }
    e.vis = vis; e.aligned = M.length;
    e.mps = e.mps.filter(m => m.miss < 6);
    if (M.length < 6) return x0;
    const r = H.__poseOnly(x0, M, f, NPX, 0, 1.5, 6); return r.ok && hypot(r.x[0] - x0[0], r.x[1] - x0[1]) < 0.3 ? r.x : x0;
  },
  svoUpd(e, fr) { // Gaussian × uniform inverse-depth filter (Vogiatzis and Hernández), as in SVO
    const p = e.p, x = e.x; if (e.lost) return; const keep = [];
    for (const s of e.seeds) {
      const m = epi(e, s.h.x, s.h.I, s.u, s.mu, s.s2, x, fr.I);
      if (m && !m.bad && m.par !== false) { const t2 = m.s2, ns = sqrt(s.s2 + t2), s2n = 1 / (1 / s.s2 + 1 / t2), mn = s2n * (s.mu / s.s2 + m.r / t2);
        let C1 = s.a / (s.a + s.b) * exp(-0.5 * ((m.r - s.mu) / ns) ** 2) / (ns * sqrt(2 * PI)), C2 = s.b / (s.a + s.b) / s.zr; const nz = C1 + C2; C1 /= nz; C2 /= nz;
        const ab = s.a + s.b, ff = C1 * (s.a + 1) / (ab + 1) + C2 * s.a / (ab + 1), ee = C1 * (s.a + 1) * (s.a + 2) / ((ab + 1) * (ab + 2)) + C2 * s.a * (s.a + 1) / ((ab + 1) * (ab + 2)), mu = C1 * mn + C2 * s.mu;
        s.s2 = max(1e-8, C1 * (s2n + mn * mn) + C2 * (s.s2 + s.mu * s.mu) - mu * mu); s.mu = max(0.03, mu); s.a = (ee - ff) / (ff - ee / ff); s.b = s.a * (1 - ff) / ff; }
      else if (m && m.bad && !m.amb) s.b += 1;
      if (s.a / (s.a + s.b) < 0.15 || e.fr - s.born > 80) continue;
      if (sqrt(s.s2) < s.zr / p.conv) { e.mps.push(this.mp(e, s.h, s.u, s.mu)); continue; }
      keep.push(s); }
    e.seeds = keep; if (e.mps.length > 400) e.mps.splice(0, e.mps.length - 400);
  },
  draw(e, g) {
    const { m, s } = H.lay(g, 0.3), w = e.w, p = e.p, f = e.f, ih = min(46, m.h * 0.12), mm = { x: m.x, y: m.y, w: m.w, h: m.h - ih - 10 }, v = e.v = H.view(mm, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx;
    H.dMaze(g, v, w, { a: 0.18 });
    H.dPath(g, v, e.sim.traj.slice(-800).map(q => H.camOf(q)), g.c.a('ink', 0.3), 1.2); H.dPath(g, v, e.pathT, g.c.a('acc', 0.6), 1.4);
    if (p.mode === 'lsd') { H.dPts(g, v, e.old.slice(-2500), g.c.a('ink', 0.28), 1.1); const K = e.kf; for (let i = 0; i < NPX; i++) if (K.ok[i]) { const sd = sqrt(K.s2[i]) / K.r[i], X = toW(K.x, i + 0.5, K.r[i], f); c.fillStyle = sd < 0.08 ? g.c.acc : sd < 0.25 ? g.c.a('acc', 0.45) : g.c.a('blue', 0.35); c.fillRect(v.X(X[0]) - 1.3, v.Y(X[1]) - 1.3, 2.6, 2.6); } }
    if (p.mode === 'dso') { H.dPts(g, v, e.old.slice(-1500), g.c.a('ink', 0.3), 1.2); for (const K of e.kfs) if (!K.out) { H.dPts(g, v, K.pts.map(q => toW(K.x, q.u, q.r, f)), g.c.acc, 1.9); c.strokeStyle = g.c.a('blue', 0.4); c.lineWidth = 1.5; for (const q of K.imm) { if (q.fail > 3) continue; const sd = sqrt(q.s2), A = toW(K.x, q.u, q.r + 2 * sd, f), B = toW(K.x, q.u, max(0.08, q.r - 2 * sd), f); c.beginPath(); c.moveTo(v.X(A[0]), v.Y(A[1])); c.lineTo(v.X(B[0]), v.Y(B[1])); c.stroke(); } } }
    if (p.mode === 'svo') { H.dPts(g, v, e.mps.map(q => q.X), g.c.acc, 1.9); c.strokeStyle = g.c.a('blue', 0.35); c.lineWidth = 1.5; for (const sd of e.seeds) { const s2 = sqrt(sd.s2), A = toW(sd.h.x, sd.u, sd.mu + 2 * s2, f), B = toW(sd.h.x, sd.u, max(0.12, sd.mu - 2 * s2), f); c.beginPath(); c.moveTo(v.X(A[0]), v.Y(A[1])); c.lineTo(v.X(B[0]), v.Y(B[1])); c.stroke(); } }
    for (const K of e.kfs.slice(-120)) { if (K !== e.kf && !(p.mode === 'dso' && !K.out)) continue; c.fillStyle = g.c.blue; c.fillRect(v.X(K.x[0]) - 2.5, v.Y(K.x[1]) - 2.5, 5, 5); }
    const est = { x: e.x[0], y: e.x[1], th: e.x[2] }; H.fov(g, v, est, p.fov * D, 1.2, 'acc');
    H.dRobot(g, v, H.camOf(e.sim.p), g.c.ink, 0.1); H.dRobot(g, v, est, g.c.acc, 0.09, { fill: 'transparent' });
    const ir = { x: m.x + 10, y: m.y + m.h - ih - 4, w: m.w - 20, h: ih * 0.55 }; H.strip(g, ir, e.last.I);
    const ticks = p.mode === 'lsd' ? (() => { const K = e.kf, o = []; for (let i = 0; i < NPX; i += 2) if (K.ok[i]) { const q = uOf(e.x, toW(K.x, i + 0.5, K.r[i], f), f); if (q) o.push([q[0], sqrt(K.s2[i]) / K.r[i] < 0.1]); } return o; })() : p.mode === 'dso' ? e.kfs.filter(K => !K.out).flatMap(K => K.pts.map(q => { const o = uOf(e.x, toW(K.x, q.u, q.r, f), f); return o ? [o[0], true] : null; })).filter(Boolean) : e.mps.map(q => { const o = uOf(e.x, q.X, f); return o ? [o[0], !q.miss] : null; }).filter(Boolean);
    for (const [u, good] of ticks) { if (u < 0 || u > NPX) continue; c.fillStyle = good ? g.c.acc : g.c.a('blue', 0.6); c.fillRect(ir.x + ir.w * u / NPX - 1, ir.y + ir.h + 2, 2, ih * 0.3); }
    H.text(g, p.mode === 'lsd' ? 'Camera image and semi-dense pixels in use' : 'Camera image and tracked points', ir.x, ir.y - 4, { sz: 12, col: g.c.mut });
    const rr = H.rows(s, 2);
    H.plot(g, rr[0], [{ d: e.err.e.d.map(x => x * 100), c: 'acc' }], { title: 'Position error (cm)', lo: 0 });
    if (p.ex > 0) H.plot(g, rr[1], [{ d: e.expo.d, c: 'acc', l: p.mode === 'dso' && p.aff ? 'estimated gain' : 'assumed gain' }, { d: e.expoT.d, c: 'mut', l: 'true gain', dash: [4, 3] }], { title: 'Camera exposure (gain a)', lab: true });
    else H.plot(g, rr[1], [{ d: e.scale.d, c: 'blue' }, { d: e.scale.d.map(() => 1), c: 'mut', dash: [4, 3] }], { title: 'Scale (estimated / true distance)' });
  },
  stats(e) { const p = e.p, n = p.mode === 'lsd' ? (() => { let k = 0; for (let i = 0; i < NPX; i++) if (e.kf.ok[i]) k++; return k; })() : p.mode === 'dso' ? e.kfs.filter(K => !K.out).reduce((a, K) => a + K.pts.length, 0) : e.mps.length;
    return [['Position error', ((e.err.e.d.at(-1) || 0) * 100).toFixed(1) + ' cm'], ['Heading error', (e.err.th.d.at(-1) || 0).toFixed(2) + '°'], [p.mode === 'lsd' ? 'Semi-dense pixels' : p.mode === 'dso' ? 'Active points' : 'Map points / seeds', p.mode === 'svo' ? `${n} / ${e.seeds.length}` : n], ['Keyframes', e.kfs.length + (e.lost ? ' (lost)' : '')], ['Photometric error (rms)', H.fmt(e.rms || 0)], ['Frame time', e.ms.toFixed(1) + ' ms']]; },
  leg: e => [['ink', 'True camera path'], ['acc', 'Estimate and confident depth'], ['blue', e && e.p.mode === 'lsd' ? 'Uncertain depth' : 'Depth filter (±2σ along the ray)', 's']],
  click(e, x, y) { e.sim.goal(x, y); },
});
})();
