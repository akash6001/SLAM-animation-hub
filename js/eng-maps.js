/* eng-maps.js: map representations: occupancy grid, landmarks, topological graph, quadtree (2D OctoMap), point cloud, TSDF, semantic labels, ESDF, elevation map, radiance field, scene graph */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, ceil, exp, log, PI, hypot, round } = Math;
const TAU = H.TAU, D = PI / 180;
const lg = p => log(p / (1 - p));
const WT = 0.12; // wall thickness used by the TSDF demo
const wd = H.wdist = (w, x, y) => { const cx = H.clamp(x, 0.001, w.w - 0.001), cy = H.clamp(y, 0.001, w.h - 0.001); return w.dist(cx, cy) + hypot(x - cx, y - cy); };
const CLS = [['Plain wall', 'mut'], ['Door', 'gold'], ['Shelf', 'teal'], ['Screen', 'plum']];
const segCls = key => { const r = H.rng(((key >> 1) >>> 0) * 2654435761 + 17)(); return r < 0.5 ? 0 : r < 0.67 ? 1 : r < 0.84 ? 2 : 3; };
H.segCls = segCls; H.CLS = CLS;
const kb = b => b >= 1048576 ? (b / 1048576).toFixed(2) + ' MB' : b >= 1024 ? (b / 1024).toFixed(1) + ' KB' : round(b) + ' B';
H.kb = kb;

// binary min-heap keyed by number
class Heap { constructor() { this.k = []; this.v = []; } get size() { return this.k.length; }
  push(v, k) { const K = this.k, V = this.v; let i = K.length; K.push(k); V.push(v); while (i > 0) { const p = (i - 1) >> 1; if (K[p] <= k) break; K[i] = K[p]; V[i] = V[p]; i = p; } K[i] = k; V[i] = v; }
  pop() { const K = this.k, V = this.v, top = V[0], lk = K.pop(), lv = V.pop(); const n = K.length; if (n) { let i = 0; for (;;) { let c = 2 * i + 1; if (c >= n) break; if (c + 1 < n && K[c + 1] < K[c]) c++; if (K[c] >= lk) break; K[i] = K[c]; V[i] = V[c]; i = c; } K[i] = lk; V[i] = lv; } return top; } }
H.Heap = Heap;

// Euclidean distance transform by nearest-obstacle propagation (brushfire)
H.edt = (nx, ny, res, isSrc, dmax) => {
  const N = nx * ny, d = new Float64Array(N).fill(dmax), ob = new Int32Array(N).fill(-1), q = new Heap();
  for (let k = 0; k < N; k++) if (isSrc(k)) { d[k] = 0; ob[k] = k; q.push(k, 0); }
  while (q.size) {
    const u = q.pop(), o = ob[u], ui = u % nx, uj = (u / nx) | 0, oi = o % nx, oj = (o / nx) | 0;
    for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
      if (!di && !dj) continue; const i = ui + di, j = uj + dj; if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
      const v = j * nx + i, dd = hypot(i - oi, j - oj) * res; if (dd < d[v] - 1e-9 && dd <= dmax) { d[v] = dd; ob[v] = o; q.push(v, dd); }
    }
  }
  return d;
};

// marching squares on cell-centred values; ok(k) says whether a cell has data
H.march = (nx, ny, val, ok, iso = 0) => {
  const segs = [];
  for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
    const k0 = j * nx + i, k1 = k0 + 1, k2 = k0 + nx + 1, k3 = k0 + nx; if (!ok(k0) || !ok(k1) || !ok(k2) || !ok(k3)) continue;
    const a = val[k0] - iso, b = val[k1] - iso, c = val[k2] - iso, d = val[k3] - iso, idx = (a > 0) | ((b > 0) << 1) | ((c > 0) << 2) | ((d > 0) << 3);
    if (idx === 0 || idx === 15) continue;
    const E = [[i + a / (a - b), j], [i + 1, j + b / (b - c)], [i + d / (d - c), j + 1], [i, j + a / (a - d)]];
    const T = { 1: [[0, 3]], 2: [[0, 1]], 3: [[1, 3]], 4: [[1, 2]], 5: [[0, 1], [2, 3]], 6: [[0, 2]], 7: [[2, 3]], 8: [[2, 3]], 9: [[0, 2]], 10: [[0, 3], [1, 2]], 11: [[1, 2]], 12: [[1, 3]], 13: [[0, 1]], 14: [[0, 3]] }[idx];
    for (const [p, q] of T) segs.push([E[p][0], E[p][1], E[q][0], E[q][1]]);
  }
  return segs; // in cell-centre index units
};

/* =============== mapping with known poses: eight representations =============== */
H.eng('mapping', {
  sim: true,
  P: { cols: 7, rows: 5, braid: 0.3, lm: 0.45, mode: 'occ', res: 0.1, beams: 120, maxR: 3.5, sd: 0.02, pn: 0, lo: 0.85, lf: 0.4, lmax: 4, every: 2,
    sr: 0.05, sb: 2, fov: 360, gate: 3, da: 'nn', sp: 0.8, place: 'junc', mr: 0.45,
    ph: 0.7, pm: 0.4, cmin: 0.12, cmax: 0.97, prune: true, qd: 0, vox: 0.05, keep: 1, tr: 3, wmax: 50, wt: 'quad', carve: true, drop: true,
    acc: 0.7, fuse: 'bayes', dmax: 1, rad: 0.2, unk: true, speed: 0.6 },
  init(e) {
    const p = e.p, w = e.w, M = p.mode; e.pe = { x: 0, y: 0, th: 0 }; e.A = H.series(); e.B = H.series(); e.ms = 0; e.scan = null; e.sp = null;
    // the grid is offset by half a cell so the maze walls (on whole metres) fall on cell centres, not on cell boundaries
    if (['occ', 'octo', 'esdf', 'tsdf', 'sem'].includes(M)) { e.G = new H.Grid(w.w + p.res, w.h + p.res, p.res, -p.res / 2, -p.res / 2); e.nC = e.G.nx * e.G.ny; }
    if (M === 'octo') { e.qt = { leaves: [], nodes: 0, inner: 0 }; }
    if (M === 'tsdf') { e.W = new Float32Array(e.nC); e.surf = []; }
    if (M === 'sem') { e.L = new Float32Array(e.nC * 4); e.tc = new Int8Array(e.nC).fill(-1); e.nl = new Uint16Array(e.nC); }
    if (M === 'esdf') { e.E = null; e.path = null; const N = w.C * w.R, a = w.cell(e.sim.p.x, e.sim.p.y); let far = a, bd = 0; for (let k = 0; k < N; k++) { const l = w.bfs(a, k).length; if (l > bd) { bd = l; far = k; } } e.goal = w.ctr(far); }
    if (M === 'feat') { e.L = []; e.obs = []; e.wrong = 0; e.amb = 0; }
    if (M === 'topo') { e.N = []; e.Ed = new Map(); e.cur = -1; e.trav = 0; e.lastP = { ...e.sim.p }; e.plan = null; e.bad = 0; this.place(e, true); }
    if (M === 'cloud') { e.raw = 0; e.pts = []; e.vg = new Map(); e.ns = 0; }
  },
  pose(e) { // mapping pose: truth plus a slowly varying error of size pn
    const p = e.p, s = e.sim.p, r = e.r, n = p.pn; if (n > 0) { e.pe.x = 0.95 * e.pe.x + r.n(n * 0.31); e.pe.y = 0.95 * e.pe.y + r.n(n * 0.31); e.pe.th = 0.95 * e.pe.th + r.n(n * 0.19); }
    return { x: s.x + e.pe.x, y: s.y + e.pe.y, th: s.th + e.pe.th };
  },
  step(e) {
    const p = e.p, M = p.mode; e.sim.step();
    if (M === 'topo') { this.topo(e); return; }
    if (e.t % p.every) return;
    const t0 = performance.now(), mp = this.pose(e), w = e.w;
    if (M === 'feat') { this.feat(e, mp); e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0); return; }
    const sc = e.scan = e.sim.scan(e.sim.p, p.beams, TAU, p.maxR, p.sd); e.sp = mp;
    if (M === 'occ' || M === 'esdf') e.G.insert(mp, sc, -p.lf, p.lo, -p.lmax, p.lmax);
    else if (M === 'octo') e.G.insert(mp, sc, lg(p.pm), lg(p.ph), lg(p.cmin), lg(p.cmax));
    else if (M === 'cloud') this.cloud(e, mp, sc);
    else if (M === 'tsdf') this.tsdf(e, mp, sc);
    else if (M === 'sem') this.sem(e, mp, sc);
    if (M === 'octo' && e.t % (p.every * 3) === 0) this.quad(e);
    if (M === 'esdf' && e.t % (p.every * 4) === 0) this.esdf(e);
    if (M === 'tsdf' && e.t % (p.every * 3) === 0) this.surf(e);
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
    if (e.t % (p.every * 5) === 0) this.metrics(e);
  },
  metrics(e) {
    const p = e.p, M = p.mode, G = e.G, w = e.w;
    if (M === 'occ') { let ok = 0, kn = 0; for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) { const l = G.d[j * G.nx + i]; if (abs(l) < 0.05) continue; kn++; const t = w.dist(G.x0 + (i + 0.5) * G.res, G.y0 + (j + 0.5) * G.res) <= G.res * 0.55; if ((l > 0) === t) ok++; } e.A.push(kn ? 100 * ok / kn : 100); e.B.push(100 * kn / e.nC); }
    else if (M === 'octo') { e.A.push(e.qt.nodes); e.B.push((e.qt.nodes * 12 + e.qt.inner * 32) / 1024); }
    else if (M === 'cloud') { const n = e.pts.length, st = max(1, floor(n / 1500)); let s = 0, c = 0; for (let i = 0; i < n; i += st) { s += wd(w, e.pts[i][0], e.pts[i][1]); c++; } e.A.push(e.pts.length); e.B.push(c ? 100 * s / c : 0); }
    else if (M === 'tsdf') { let s = 0; for (const q of e.surfPts || []) s += abs(wd(w, q[0], q[1]) - WT / 2); e.A.push(e.surfPts && e.surfPts.length ? 100 * s / e.surfPts.length : 0); e.B.push(e.blocks || 0); }
    else if (M === 'sem') { let ok = 0, n = 0, ent = 0; for (let k = 0; k < e.nC; k++) { if (e.tc[k] < 0) continue; n++; const [c, pr] = this.post(e, k); if (c === e.tc[k]) ok++; for (const q of pr) if (q > 1e-9) ent -= q * Math.log2(q); } e.A.push(n ? 100 * ok / n : 0); e.B.push(n ? ent / n : 0); }
    else if (M === 'esdf' && e.E) { let s = 0, n = 0; for (let k = 0; k < e.nC; k += 3) { if (e.G.d[k] > -0.4) continue; const x = G.x0 + (k % G.nx + 0.5) * G.res, y = G.y0 + (floor(k / G.nx) + 0.5) * G.res, t = min(w.dist(x, y), p.dmax); s += abs(e.E[k] - t); n++; } e.A.push(n ? 100 * s / n : 0); e.B.push(e.ems || 0); }
  },
  /* ---- landmark map: one small EKF per landmark, robot pose taken as known ---- */
  feat(e, mp) {
    const p = e.p, R = [[p.sr * p.sr, 0], [0, (p.sb * D) ** 2]], obs = e.sim.lms(e.sim.p, p.maxR, p.fov * D, p.sr, p.sb * D); e.obs = obs; e.sp = mp;
    for (const o of obs) {
      let best = null, bd = Infinity;
      for (const l of e.L) {
        if (p.da === 'known' && l.tid !== o.id) continue;
        const dx = l.m[0] - mp.x, dy = l.m[1] - mp.y, q = dx * dx + dy * dy, r = sqrt(q); if (r > p.maxR + 1) continue;
        const Hm = [[dx / r, dy / r], [-dy / q, dx / q]], S = H.L.add(H.L.mul(H.L.mul(Hm, l.S), H.L.T(Hm)), R), Si = H.L.inv(S), nu = [o.r - r, H.wrap(o.b - (atan2(dy, dx) - mp.th))];
        const d2 = nu[0] * (Si[0][0] * nu[0] + Si[0][1] * nu[1]) + nu[1] * (Si[1][0] * nu[0] + Si[1][1] * nu[1]);
        if (d2 < bd) { bd = d2; best = { l, Hm, Si, nu }; }
      }
      if (best && p.da !== 'known' && bd >= p.gate * p.gate && bd < 4 * p.gate * p.gate) { e.amb++; continue; } // ambiguous: neither match nor new
      if (best && (p.da === 'known' || bd < p.gate * p.gate)) {
        const { l, Hm, Si, nu } = best, K = H.L.mul(H.L.mul(l.S, H.L.T(Hm)), Si);
        l.m[0] += K[0][0] * nu[0] + K[0][1] * nu[1]; l.m[1] += K[1][0] * nu[0] + K[1][1] * nu[1];
        l.S = H.L.sym(H.L.mul(H.L.sub(H.L.eye(2), H.L.mul(K, Hm)), l.S)); l.n++; if (l.tid !== o.id) e.wrong++;
      } else {
        const a = mp.th + o.b, c = cos(a), s = sin(a), J = [[c, -o.r * s], [s, o.r * c]];
        e.L.push({ m: [mp.x + o.r * c, mp.y + o.r * s], S: H.L.mul(H.L.mul(J, R), H.L.T(J)), n: 1, tid: o.id });
      }
    }
    if (e.t % 10 === 0) { let s = 0; for (const l of e.L) { const t = e.w.lms[l.tid]; s += hypot(l.m[0] - t.x, l.m[1] - t.y); } e.A.push(e.L.length ? 100 * s / e.L.length : 0); e.B.push(e.L.length * 20); }
  },
  /* ---- topological map: places as nodes, traversals as edges ---- */
  kind(e) { const w = e.w, s = e.sim.p, c = w.cell(s.x, s.y), cc = w.ctr(c); if (hypot(cc.x - s.x, cc.y - s.y) > 0.16) return null; const nb = w.nb(c); if (nb.length !== 2) return nb.length === 1 ? 'dead' : 'junc'; return abs(nb[0] - nb[1]) === 2 || abs(nb[0] - nb[1]) === 2 * w.C ? null : 'corner'; },
  place(e, first) {
    const s = e.sim.p, id = e.N.length; e.N.push({ x: s.x, y: s.y, kind: first ? 'start' : (this.kind(e) || 'corr') });
    if (e.cur >= 0) this.link(e, e.cur, id); e.cur = id; e.trav = 0;
  },
  link(e, a, b) {
    if (a === b) return; const k = a < b ? a + '-' + b : b + '-' + a; if (e.Ed.has(k)) return;
    const A = e.N[a], B = e.N[b], bad = !e.w.sees(A.x, A.y, B.x, B.y, 0.02) && e.trav < hypot(A.x - B.x, A.y - B.y) * 0.9;
    e.Ed.set(k, { a, b, len: max(e.trav, hypot(A.x - B.x, A.y - B.y)), bad }); if (bad) e.bad++;
  },
  topo(e) {
    const p = e.p, s = e.sim.p; e.trav += hypot(s.x - e.lastP.x, s.y - e.lastP.y); e.lastP = { ...s };
    let nn = -1, nd = Infinity; for (let i = 0; i < e.N.length; i++) { const d = hypot(e.N[i].x - s.x, e.N[i].y - s.y); if (d < nd) { nd = d; nn = i; } }
    if (nd < p.mr) { if (nn !== e.cur) { this.link(e, e.cur, nn); e.cur = nn; e.trav = 0; } }
    else if (p.place === 'dist' ? e.trav >= p.sp : (this.kind(e) && nd > 0.5) || e.trav > 3.5) this.place(e);
    if (e.t % 40 === 0 && e.N.length > 3) { // plan on the graph to a random place
      const g = e.r.int(e.N.length), n = e.N.length, dist = new Float64Array(n).fill(Infinity), prev = new Int32Array(n).fill(-1), adj = Array.from({ length: n }, () => []);
      for (const ed of e.Ed.values()) { adj[ed.a].push([ed.b, ed.len]); adj[ed.b].push([ed.a, ed.len]); }
      const q = new Heap(); dist[e.cur] = 0; q.push(e.cur, 0);
      while (q.size) { const u = q.pop(); for (const [v, l] of adj[u]) if (dist[u] + l < dist[v]) { dist[v] = dist[u] + l; prev[v] = u; q.push(v, dist[v]); } }
      if (dist[g] < Infinity && g !== e.cur) { const path = [g]; while (path[0] !== e.cur) path.unshift(prev[path[0]]); const w = e.w, A = e.N[e.cur], B = e.N[g], tl = (w.bfs(w.cell(A.x, A.y), w.cell(B.x, B.y)).length - 1) * w.cs; e.plan = { path, len: dist[g], tl }; if (tl >= 2) e.B.push(dist[g] / tl); }
    }
    if (e.t % 10 === 0) e.A.push(e.N.length);
  },
  /* ---- quadtree (2D OctoMap): prune children that agree ---- */
  quad(e) {
    const G = e.G, nx = G.nx, ny = G.ny, prune = e.p.prune; let S = 1; while (S < max(nx, ny)) S *= 2;
    const leaves = []; let nodes = 0, inner = 0;
    const rec = (i, j, s) => {
      if (s === 1) { if (i >= nx || j >= ny) return null; const v = G.d[j * nx + i]; if (v === 0) return null; nodes++; leaves.push([i, j, 1, v]); return { leaf: true, v }; }
      const h = s / 2, c = [rec(i, j, h), rec(i + h, j, h), rec(i, j + h, h), rec(i + h, j + h, h)];
      if (!c[0] && !c[1] && !c[2] && !c[3]) return null;
      if (prune && c.every(x => x && x.leaf && x.v === c[0].v)) { leaves.length -= 4; leaves.push([i, j, s, c[0].v]); nodes -= 3; return { leaf: true, v: c[0].v }; }
      nodes++; inner++; return { leaf: false };
    };
    rec(0, 0, S); e.qt = { leaves, nodes, inner, S };
  },
  /* ---- point cloud with optional voxel-grid filter ---- */
  cloud(e, mp, sc) {
    const p = e.p; e.ns++; if ((e.ns - 1) % p.keep) return;
    for (let i = 0; i < sc.z.length; i++) {
      const z = sc.z[i]; if (!(z < p.maxR)) continue; const a = mp.th + sc.a[i], x = mp.x + z * cos(a), y = mp.y + z * sin(a); e.raw++;
      if (p.vox > 0) { const k = floor(x / p.vox) * 100003 + floor(y / p.vox), v = e.vg.get(k); if (v) { v.n++; v.p[0] += (x - v.p[0]) / v.n; v.p[1] += (y - v.p[1]) / v.n; } else { const q = { p: [x, y], n: 1 }; e.vg.set(k, q); e.pts.push(q.p); } }
      else if (e.pts.length < 120000) e.pts.push([x, y]);
    }
  },
  /* ---- truncated signed distance field ---- */
  tsdf(e, mp, sc) { // walls are given a real thickness (12 cm) so that both faces can be represented
    const p = e.p, G = e.G, res = G.res, mu = p.tr * res, Dd = G.d, W = e.W, s = e.sim.p;
    for (let i = 0; i < sc.z.length; i++) {
      const h = e.w.ray(s.x, s.y, s.th + sc.a[i], p.maxR); if (!(h.d < Infinity)) continue;
      const cf = (h.key >> 13) === 0 ? abs(cos(s.th + sc.a[i])) : abs(sin(s.th + sc.a[i])), z = h.d - WT / 2 / max(0.25, cf) + e.r.n(p.sd);
      const a = mp.th + sc.a[i], dx = cos(a), dy = sin(a), t0 = p.carve ? 0 : max(0, z - mu), t1 = z + mu;
      const wb = p.wt === 'quad' ? 1 / max(0.25, z * z) : 1;
      G.trace(mp.x + dx * t0, mp.y + dy * t0, mp.x + dx * t1, mp.y + dy * t1, k => {
        const cx = G.x0 + (k % G.nx + 0.5) * res, cy = G.y0 + (floor(k / G.nx) + 0.5) * res, t = (cx - mp.x) * dx + (cy - mp.y) * dy, sdf = z - t;
        if (sdf < -mu) return; const f = min(1, sdf / mu), wv = sdf < -res && p.drop ? wb * max(0.02, (mu + sdf) / (mu - res)) : wb;
        Dd[k] = (W[k] * Dd[k] + wv * f) / (W[k] + wv); W[k] = min(W[k] + wv, p.wmax);
      });
    }
    G.ver++;
  },
  surf(e) {
    const G = e.G, W = e.W, segs = H.march(G.nx, G.ny, G.d, k => W[k] > 0.05), res = G.res, pts = [];
    e.surf = segs.map(s => { const a = [G.x0 + (s[0] + 0.5) * res, G.y0 + (s[1] + 0.5) * res], b = [G.x0 + (s[2] + 0.5) * res, G.y0 + (s[3] + 0.5) * res]; pts.push([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]); return [a, b]; });
    e.surfPts = pts; const bl = new Set(); for (let k = 0; k < e.nC; k++) if (W[k] > 0) bl.add(floor((k % G.nx) / 8) * 1000 + floor(floor(k / G.nx) / 8)); e.blocks = bl.size;
  },
  /* ---- semantic labels fused per cell ---- */
  sem(e, mp, sc) {
    const p = e.p, G = e.G, w = e.w, s = e.sim.p, K = CLS.length, la = log(p.acc), lb = log((1 - p.acc) / (K - 1));
    G.insert(mp, sc, -0.4, 0.85, -4, 4);
    for (let i = 0; i < sc.z.length; i += 2) {
      const z = sc.z[i]; if (!(z < p.maxR)) continue; const h = w.ray(s.x, s.y, s.th + sc.a[i], p.maxR); if (!(h.d < Infinity)) continue;
      const a = mp.th + sc.a[i], k = G.idx(mp.x + z * cos(a), mp.y + z * sin(a)); if (k < 0) continue;
      const tc = segCls(h.key); let o = tc; if (e.r() > p.acc) { o = (tc + 1 + e.r.int(K - 1)) % K; }
      e.tc[k] = tc; e.nl[k]++;
      if (p.fuse === 'bayes') for (let c = 0; c < K; c++) { e.L[k * K + c] += c === o ? la : lb; }
      else for (let c = 0; c < K; c++) e.L[k * K + c] = c === o ? 1 : 0;
    }
    G.ver++;
  },
  post(e, k) { const K = CLS.length, L = e.L; let m = -Infinity, c = 0; for (let q = 0; q < K; q++) if (L[k * K + q] > m) { m = L[k * K + q]; c = q; } if (e.p.fuse !== 'bayes') { const pr = [0, 0, 0, 0]; pr[c] = 1; return [c, pr]; } let s = 0; const pr = []; for (let q = 0; q < K; q++) { pr.push(exp(L[k * K + q] - m)); s += pr[q]; } return [c, pr.map(x => x / s)]; },
  /* ---- Euclidean signed distance field + clearance-aware planning ---- */
  esdf(e) {
    const t0 = performance.now(), p = e.p, G = e.G, d = G.d, nx = G.nx, ny = G.ny;
    e.E = H.edt(nx, ny, G.res, k => d[k] > 0.4 || (p.unk && abs(d[k]) < 0.05), p.dmax); e.ems = performance.now() - t0; e.ver = (e.ver || 0) + 1;
    // A* from the robot to the far goal through cells with clearance > robot radius
    const E = e.E, s = G.idx(e.sim.p.x, e.sim.p.y), gk = G.idx(e.goal.x, e.goal.y), gi = gk % nx, gj = floor(gk / nx), N = nx * ny, cost = new Float32Array(N).fill(Infinity), prev = new Int32Array(N).fill(-1), q = new Heap();
    const free = k => E[k] > p.rad && (d[k] < -0.05 || (!p.unk && abs(d[k]) < 0.05));
    if (s < 0) return; cost[s] = 0; q.push(s, 0); let it = 0;
    while (q.size && it++ < 60000) {
      const u = q.pop(); if (u === gk) break; const ui = u % nx, uj = floor(u / nx);
      for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        if (!di && !dj) continue; const i = ui + di, j = uj + dj; if (i < 0 || j < 0 || i >= nx || j >= ny) continue; const v = j * nx + i; if (!free(v) && v !== gk) continue;
        const c = cost[u] + hypot(di, dj) * G.res * (1 + 3 * max(0, 1 - E[v] / p.dmax) ** 2); if (c < cost[v]) { cost[v] = c; prev[v] = u; q.push(v, c + hypot(i - gi, j - gj) * G.res); }
      }
    }
    if (prev[gk] >= 0) { const path = []; for (let k = gk; k >= 0 && k !== s; k = prev[k]) path.push({ x: G.x0 + (k % nx + 0.5) * G.res, y: G.y0 + (floor(k / nx) + 0.5) * G.res }); path.push({ ...e.sim.p }); e.path = path.reverse(); } else e.path = null;
  },
  draw(e, g) {
    const p = e.p, M = p.mode, { m, s } = H.lay(g, 0.3), w = e.w, v = e.v = H.view(m, 0, 0, w.w, w.h), c = g.ctx, G = e.G;
    if (M === 'occ') { H.dGrid(g, v, G, H.occFn(g)); H.dMaze(g, v, w, { a: 0.18 }); }
    else if (M === 'octo') {
      c.fillStyle = g.c.faint; c.fillRect(v.X(0), v.Y(0), w.w * v.s, w.h * v.s); const f = H.occFn(g), r = G.res * v.s;
      const B = 2 ** (p.qd || 0), lv = B > 1 ? this.coarse(e, B) : e.qt.leaves;
      for (const [i, j, sz, val] of lv) { const q = f(val); c.fillStyle = `rgb(${q[0] | 0},${q[1] | 0},${q[2] | 0})`; c.fillRect(v.X(G.x0) + i * r, v.Y(G.y0) + j * r, sz * r + 0.5, sz * r + 0.5); }
      c.strokeStyle = g.c.a('blue', 0.55); c.lineWidth = 1; c.beginPath(); for (const [i, j, sz] of lv) if (sz >= 2) c.rect(v.X(G.x0) + i * r + 0.5, v.Y(G.y0) + j * r + 0.5, sz * r - 1, sz * r - 1); c.stroke();
      H.dMaze(g, v, w, { a: 0.15 });
    } else if (M === 'tsdf') {
      const B = g.c.rgb.blue, Rr = g.c.rgb.red, P = g.c.rgb.panel, F = g.c.rgb.faint, W = e.W;
      H.dGrid(g, v, G, (val, k) => { if (W[k] <= 0.01) return [F[0], F[1], F[2], 255]; const C = val > 0 ? B : Rr, t = min(1, abs(val)) * 0.75 * min(1, W[k] / 2 + 0.3); return [P[0] + (C[0] - P[0]) * t, P[1] + (C[1] - P[1]) * t, P[2] + (C[2] - P[2]) * t, 255]; });
      H.dMaze(g, v, w, { a: 0.12 }); c.strokeStyle = g.c.ink; c.lineWidth = 2; c.beginPath(); for (const [a, b] of e.surf) { c.moveTo(v.X(a[0]), v.Y(a[1])); c.lineTo(v.X(b[0]), v.Y(b[1])); } c.stroke();
    } else if (M === 'sem') {
      const F = g.c.rgb.faint, P = g.c.rgb.panel, cols = CLS.map(x => g.c.rgb[x[1]]), I = g.c.rgb.ink;
      if (G._sv !== G.ver) { G._sv = G.ver; e._post = new Map(); for (let k = 0; k < e.nC; k++) if (e.tc[k] >= 0) e._post.set(k, this.post(e, k)); }
      H.dGrid(g, v, G, (l, k) => { const q = e._post.get(k); if (q) { const C = cols[q[0]], t = 0.35 + 0.65 * max(...q[1]); return [P[0] + (C[0] - P[0]) * t, P[1] + (C[1] - P[1]) * t, P[2] + (C[2] - P[2]) * t, 255]; } if (abs(l) < 0.05) return [F[0], F[1], F[2], 255]; const t = 1 / (1 + exp(-l)); return [P[0] + (I[0] - P[0]) * t * 0.5, P[1] + (I[1] - P[1]) * t * 0.5, P[2] + (I[2] - P[2]) * t * 0.5, 255]; });
      H.dMaze(g, v, w, { a: 0.1 });
    } else if (M === 'esdf') {
      if (e.E) { if (!e.EG) e.EG = new H.Grid(w.w + G.res, w.h + G.res, G.res, G.x0, G.y0); e.EG.d = e.E; e.EG.ver = e.ver; const A = g.c.rgb.acc, P = g.c.rgb.panel, I = g.c.rgb.ink, F = g.c.rgb.faint, Rr = g.c.rgb.red, d = G.d;
        H.dGrid(g, v, e.EG, (x, k) => { if (d[k] > 0.4) return [I[0], I[1], I[2], 255]; if (abs(d[k]) < 0.05) return p.unk ? [F[0] * 0.92, F[1] * 0.92, F[2] * 0.92, 255] : [F[0], F[1], F[2], 255]; if (x < p.rad) return [P[0] + (Rr[0] - P[0]) * 0.35, P[1] + (Rr[1] - P[1]) * 0.35, P[2] + (Rr[2] - P[2]) * 0.35, 255]; const t = 1 - min(1, x / p.dmax), b = (floor(x / 0.1) % 2) ? 0.06 : 0; return [P[0] + (A[0] - P[0]) * (t * 0.7 + b), P[1] + (A[1] - P[1]) * (t * 0.7 + b), P[2] + (A[2] - P[2]) * (t * 0.7 + b), 255]; }); }
      H.dMaze(g, v, w, { a: 0.15 }); if (e.path) H.dPath(g, v, e.path, g.c.teal, 3); c.fillStyle = g.c.teal; c.beginPath(); c.arc(v.X(e.goal.x), v.Y(e.goal.y), 6, 0, TAU); c.fill();
      if (e.E) { const k = G.idx(e.sim.p.x, e.sim.p.y), h = G.res, gx = (this.ev(e, e.sim.p.x + h, e.sim.p.y) - this.ev(e, e.sim.p.x - h, e.sim.p.y)) / (2 * h), gy = (this.ev(e, e.sim.p.x, e.sim.p.y + h) - this.ev(e, e.sim.p.x, e.sim.p.y - h)) / (2 * h), n = hypot(gx, gy); if (k >= 0 && n > 0.1) H.arrow(g, v.X(e.sim.p.x), v.Y(e.sim.p.y), v.X(e.sim.p.x) + 34 * gx / n, v.Y(e.sim.p.y) + 34 * gy / n, g.c.blue, 2.5, 8); c.strokeStyle = g.c.a('red', 0.7); c.lineWidth = 1.5; c.beginPath(); c.arc(v.X(e.sim.p.x), v.Y(e.sim.p.y), p.rad * v.s, 0, TAU); c.stroke(); }
    } else if (M === 'feat') {
      H.dMaze(g, v, w, { a: 0.25 }); H.dLms(g, v, w.lms, g.c.a('ink', 0.3), 5);
      c.strokeStyle = g.c.a('blue', 0.45); c.lineWidth = 1; c.beginPath(); const sp = e.sim.p; for (const o of e.obs) { const a = sp.th + o.b; c.moveTo(v.X(sp.x), v.Y(sp.y)); c.lineTo(v.X(sp.x + o.r * cos(a)), v.Y(sp.y + o.r * sin(a))); } c.stroke();
      for (const l of e.L) { H.dEll(g, v, l.m[0], l.m[1], l.S[0][0], l.S[0][1], l.S[1][1], g.c.acc, 2, g.c.a('acc', 0.1)); c.fillStyle = g.c.acc; c.fillRect(v.X(l.m[0]) - 2.5, v.Y(l.m[1]) - 2.5, 5, 5); }
    } else if (M === 'topo') {
      H.dMaze(g, v, w, { a: 0.22 });
      for (const ed of e.Ed.values()) { const A = e.N[ed.a], B = e.N[ed.b]; c.strokeStyle = ed.bad ? g.c.red : g.c.a('ink', 0.55); c.lineWidth = ed.bad ? 2 : 1.6; c.setLineDash(ed.bad ? [5, 4] : []); c.beginPath(); c.moveTo(v.X(A.x), v.Y(A.y)); c.lineTo(v.X(B.x), v.Y(B.y)); c.stroke(); } c.setLineDash([]);
      if (e.plan) H.dPath(g, v, e.plan.path.map(i => e.N[i]), g.c.teal, 4, null, 0.75);
      const kc = { junc: 'acc', dead: 'plum', corner: 'blue', corr: 'mut', start: 'ink' };
      for (const n of e.N) { c.fillStyle = g.c[kc[n.kind]]; c.beginPath(); c.arc(v.X(n.x), v.Y(n.y), n.kind === 'corr' ? 4 : 6, 0, TAU); c.fill(); }
      if (e.plan) { const B = e.N[e.plan.path.at(-1)]; c.strokeStyle = g.c.teal; c.lineWidth = 2.5; c.beginPath(); c.arc(v.X(B.x), v.Y(B.y), 10, 0, TAU); c.stroke(); }
    } else if (M === 'cloud') {
      H.dMaze(g, v, w, { a: 0.12 }); const n = e.pts.length, st = max(1, floor(n / 20000)), r = p.vox > 0 ? 1.4 : 1; c.fillStyle = g.c.a('ink', p.vox > 0 ? 0.85 : 0.45);
      for (let i = 0; i < n; i += st) { const q = e.pts[i]; c.fillRect(v.X(q[0]) - r, v.Y(q[1]) - r, 2 * r, 2 * r); }
    }
    if (e.scan && e.sp && M !== 'feat') H.dScan(g, v, e.sim.p, e.scan, g.c.blue, M !== 'cloud', 0.12, 1.2);
    if (p.pn > 0 && e.sp) H.dRobot(g, v, e.sp, g.c.acc, 0.1, { fill: 'transparent' });
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.14);
    const rr = H.rows(s, 2), T = { occ: ['Correct cells among known (%)', 'Known cells (%)'], octo: ['Tree nodes', 'Quadtree memory (KB)'], cloud: ['Points stored', 'Wall thickness: mean distance to true wall (cm)'], tsdf: ['Surface error (cm)', 'Allocated 8×8 blocks'], sem: ['Correct labels (%)', 'Mean label entropy (bits)'], esdf: ['ESDF error on known free cells (cm)', 'ESDF update time (ms)'], feat: ['Mean landmark error (cm)', 'Landmark map size (bytes)'], topo: ['Places in the graph', 'Graph route ÷ shortest route'] }[M];
    H.plot(g, rr[0], [{ d: e.A.d, c: 'acc' }], { title: T[0], lo: 0 }); H.plot(g, rr[1], M === 'octo' ? [{ d: e.B.d, c: 'blue', l: 'Quadtree' }, { d: e.B.d.map(() => e.nC * 4 / 1024), c: 'mut', dash: [5, 4], l: 'Dense grid' }] : [{ d: e.B.d, c: 'blue' }], { title: T[1], lo: 0, lab: M === 'octo' });
  },
  coarse(e, B) { // query the tree at a coarser depth: an inner node reports the maximum of its children
    const G = e.G; if (e._cq && e._cq.v === G.ver && e._cq.B === B) return e._cq.l; const out = [];
    for (const lf of e.qt.leaves) if (lf[2] >= B) out.push(lf);
    const m = new Map(); for (const [i, j, sz, val] of e.qt.leaves) { if (sz >= B) continue; const k = floor(i / B) * 65536 + floor(j / B), o = m.get(k); if (o === undefined || val > o) m.set(k, val); }
    for (const [k, val] of m) out.push([floor(k / 65536) * B, (k % 65536) * B, B, val]); e._cq = { v: G.ver, B, l: out }; return out;
  },
  ev(e, x, y) { const k = e.G.idx(x, y); return k < 0 ? 0 : e.E[k]; },
  stats(e) {
    const p = e.p, M = p.mode, G = e.G, dense = G ? G.nx * G.ny : 0;
    if (M === 'occ') return [['Grid', `${G.nx} × ${G.ny} cells`], ['Memory (1 byte per cell)', kb(dense)], ['Known cells', (e.B.d.at(-1) ?? 0).toFixed(0) + '%'], ['Correct', (e.A.d.at(-1) ?? 0).toFixed(1) + '%']];
    if (M === 'octo') { const q = e.qt; return [['Leaves / inner nodes', `${q.leaves.length} / ${q.inner}`], ['Quadtree memory', kb(q.nodes * 12 + q.inner * 32)], ['Dense float grid', kb(dense * 4)], ['Largest leaf', (max(1, ...q.leaves.map(l => l[2])) * p.res).toFixed(2) + ' m']]; }
    if (M === 'cloud') return [['Raw points seen', e.raw.toLocaleString()], ['Points stored', e.pts.length.toLocaleString()], ['Memory (12 B per point)', kb(e.pts.length * 12)], ['Wall thickness', (e.B.d.at(-1) ?? 0).toFixed(1) + ' cm']];
    if (M === 'tsdf') return [['Allocated blocks', e.blocks || 0], ['Memory (8 B per voxel)', kb((e.blocks || 0) * 64 * 8)], ['Dense grid would be', kb(dense * 8)], ['Surface error', (e.A.d.at(-1) ?? 0).toFixed(1) + ' cm']];
    if (M === 'sem') return [['Labelled cells', [...e.tc].filter(x => x >= 0).length], ['Correct labels', (e.A.d.at(-1) ?? 0).toFixed(1) + '%'], ['Classifier accuracy', (p.acc * 100).toFixed(0) + '%'], ['Mean entropy', (e.B.d.at(-1) ?? 0).toFixed(2) + ' bits']];
    if (M === 'esdf') return [['ESDF error', (e.A.d.at(-1) ?? 0).toFixed(1) + ' cm'], ['Update time', (e.ems || 0).toFixed(1) + ' ms'], ['Path to goal', e.path ? (e.path.length * p.res).toFixed(1) + ' m' : 'none yet'], ['Clearance here', e.E ? (this.ev(e, e.sim.p.x, e.sim.p.y) * 100).toFixed(0) + ' cm' : '–']];
    if (M === 'feat') return [['Landmarks mapped', `${e.L.length} of ${e.w.lms.length}`], ['Mean error', (e.A.d.at(-1) ?? 0).toFixed(1) + ' cm'], ['Wrong associations', e.wrong], ['Memory (20 B each)', kb(e.L.length * 20)]];
    if (M === 'topo') return [['Places', e.N.length], ['Edges', e.Ed.size], ['Edges through walls', e.bad], ['Memory', kb(e.N.length * 12 + e.Ed.size * 12)]];
    return [];
  },
  leg(e) {
    const M = e && e.p.mode;
    if (M === 'occ') return [['ink', 'Occupied (darker = more certain)', 's'], ['line', 'Unknown', 's'], ['blue', 'LiDAR beams']];
    if (M === 'octo') return [['ink', 'Occupied leaves', 's'], ['blue', 'Merged (pruned) blocks', 'o']];
    if (M === 'tsdf') return [['blue', 'In front of surface (+)', 's'], ['red', 'Behind surface (−)', 's'], ['ink', 'Zero crossing (extracted surface)']];
    if (M === 'sem') return CLS.map(([n, c]) => [c, n, 's']);
    if (M === 'esdf') return [['acc', 'Distance to nearest obstacle (darker = closer)', 's'], ['red', 'Closer than the robot radius', 's'], ['teal', 'Planned path to goal'], ['blue', 'ESDF gradient']];
    if (M === 'feat') return [['acc', 'Estimated landmarks with 2σ ellipses'], ['mut', 'True landmarks', 's'], ['blue', 'Current observations']];
    if (M === 'topo') return [['acc', 'Junction'], ['plum', 'Dead end'], ['blue', 'Corner'], ['mut', 'Corridor place'], ['teal', 'Route planned on the graph'], ['red', 'Edge through a wall (false merge)', 'd']];
    if (M === 'cloud') return [['ink', 'Stored points', 's'], ['blue', 'Current scan']];
    return [];
  },
});

/* =============== elevation (2.5D) map on rough terrain =============== */
H.eng('elevation', {
  P: { sd0: 2, kr: 0.5, zd: 0, qz: 0, fuse: 'kalman', res: 0.1, slope: 20, step: 12, speed: 0.6 },
  terrain(seed) {
    const r = H.rng(seed * 131 + 5), hills = [], rocks = [];
    for (let i = 0; i < 6; i++) hills.push([r.u(1, 11), r.u(1, 7), r.u(0.12, 0.4) * (r() < 0.3 ? -1 : 1), r.u(0.9, 1.8)]);
    for (let i = 0; i < 9; i++) rocks.push([r.u(0.5, 11.5), r.u(0.5, 7.5), r.u(0.15, 0.3), r.u(0.12, 0.25)]);
    const ph = r.u(0, TAU), kx = r.u(2, 10), ka = r.u(-0.6, 0.6);
    return (x, y) => { let h = 0.12 * sin(0.55 * x + ph) * cos(0.45 * y) + 0.05 * sin(1.7 * x + 2.3 * y);
      for (const [a, b, A, s2] of hills) h += A * exp(-((x - a) ** 2 + (y - b) ** 2) / (2 * s2 * s2));
      for (const [a, b, A, s2] of rocks) { const d2 = ((x - a) ** 2 + (y - b) ** 2) / (s2 * s2); if (d2 < 1) h += A * sqrt(1 - d2); }
      if (x + ka * (y - 4) > kx) h += 0.15; return h; };
  },
  init(e) {
    const p = e.p; e.h = this.terrain(e.seed); e.W = 12; e.Ht = 8; e.nx = ceil(e.W / p.res); e.ny = ceil(e.Ht / p.res); const N = e.nx * e.ny;
    e.m = new Float32Array(N); e.v = null; e.var = new Float32Array(N).fill(Infinity); e.n = new Uint16Array(N); e.a = 0; e.dz = 0; e.trav = 0;
    e.pose = this.pose(e, 0); e.err = H.series(); e.ms = 0; e.vp = null; e.bad = 0;
  },
  pose(e, a) { const x = 6 + 4.6 * sin(a), y = 4 + 2.6 * sin(2 * a), dx = 4.6 * cos(a), dy = 5.2 * cos(2 * a); return { x, y, th: atan2(dy, dx) }; },
  step(e) {
    const p = e.p, t0 = performance.now(), old = e.pose, sp = hypot(4.6 * cos(e.a), 5.2 * cos(2 * e.a)); e.a += p.speed * 0.1 / sp; e.pose = this.pose(e, e.a);
    const ds = hypot(e.pose.x - old.x, e.pose.y - old.y); e.trav += ds; e.dz += (p.zd / 100) * ds * (0.6 + 0.8 * sin(e.trav * 0.7));
    if (p.qz > 0) { const q = (p.qz / 100) ** 2 * ds; for (let k = 0; k < e.var.length; k++) if (e.var[k] < Infinity) e.var[k] += q; }
    const P = e.pose, r = e.r, nx = e.nx, res = p.res;
    for (let ia = 0; ia < 25; ia++) for (let ir = 0; ir < 26; ir++) {
      const b = P.th + (ia / 24 - 0.5) * PI / 2, rg = 0.5 + ir * 0.14 + r() * 0.1, x = P.x + rg * cos(b), y = P.y + rg * sin(b); if (x < 0 || y < 0 || x >= e.W || y >= e.Ht) continue;
      const sg = (p.sd0 + p.kr * rg * rg) / 100, z = e.h(x, y) + r.n(sg) + e.dz, k = floor(y / res) * nx + floor(x / res), s2 = sg * sg;
      if (p.fuse === 'kalman') { if (e.var[k] === Infinity) { e.m[k] = z; e.var[k] = s2; } else { const v = e.var[k]; e.m[k] = (s2 * e.m[k] + v * z) / (v + s2); e.var[k] = v * s2 / (v + s2); } }
      else if (p.fuse === 'mean') { e.n[k] = min(e.n[k] + 1, 60000); e.m[k] += (z - e.m[k]) / e.n[k]; e.var[k] = s2 / e.n[k]; }
      else { e.m[k] = z; e.var[k] = s2; }
    }
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0); e.ver = (e.ver || 0) + 1;
    if (e.t % 5 === 0) { let s2 = 0, n = 0, bad = 0, kn = 0; for (let k = 0; k < e.m.length; k += 2) { if (e.var[k] === Infinity) continue; const x = (k % nx + 0.5) * res, y = (floor(k / nx) + 0.5) * res; s2 += abs(e.m[k] - e.h(x, y)); n++; } e.err.push(n ? 100 * s2 / n : 0); }
  },
  trav(e) { // slope and step height from the estimated map
    const p = e.p, nx = e.nx, ny = e.ny, res = p.res, m = e.m, V = e.var, bad = new Uint8Array(nx * ny); let nb = 0, kn = 0;
    const R = max(1, round(0.2 / res));
    for (let j = R; j < ny - R; j++) for (let i = R; i < nx - R; i++) {
      const k = j * nx + i; if (V[k] === Infinity) continue; kn++; let lo = Infinity, hi = -Infinity, ok = true;
      for (let dj = -R; dj <= R; dj++) for (let di = -R; di <= R; di++) { const q = k + dj * nx + di; if (V[q] === Infinity) { ok = false; continue; } lo = min(lo, m[q]); hi = max(hi, m[q]); }
      if (!ok || V[k + R] === Infinity || V[k - R] === Infinity || V[k + R * nx] === Infinity || V[k - R * nx] === Infinity) continue; const gx = (m[k + R] - m[k - R]) / (2 * R * res), gy = (m[k + R * nx] - m[k - R * nx]) / (2 * R * res), sl = atan2(hypot(gx, gy), 1) / D;
      let jump = 0; for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) { const q = k + dj * nx + di; jump = max(jump, abs(m[q] - m[k])); }
      if (sl > p.slope || jump > p.step / 100) { bad[k] = 1; nb++; }
    }
    e.bad = kn ? 100 * nb / kn : 0; return bad;
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.34), v = H.view(m, 0, 0, e.W, e.Ht), c = g.ctx, nx = e.nx, ny = e.ny, res = p.res;
    if (!e.cv || e.cv.width !== nx) { e.cv = document.createElement('canvas'); e.cv.width = nx; e.cv.height = ny; e.cvv = -1; }
    if (e.cvv !== e.ver || e.cvt !== g.c.key) {
      const bad = this.trav(e), cx = e.cv.getContext('2d'), im = cx.createImageData(nx, ny), d = im.data, F = g.c.rgb.faint, Lo = g.c.rgb.blue, Hi = g.c.rgb.gold, Rr = g.c.rgb.red, P = g.c.rgb.panel;
      for (let k = 0; k < nx * ny; k++) {
        let q; if (e.var[k] === Infinity) q = F; else {
          const t = H.clamp((e.m[k] + 0.3) / 1.1, 0, 1), sh = H.clamp(0.75 + 3 * ((e.m[k - 1] ?? e.m[k]) - e.m[k] + (e.m[k - nx] ?? e.m[k]) - e.m[k]), 0.45, 1.15), cf = H.clamp(1 - sqrt(e.var[k]) / 0.15, 0.25, 1);
          q = [0, 1, 2].map(i => P[i] + ((P[i] + ((Lo[i] + (Hi[i] - Lo[i]) * t) - P[i]) * 0.55) * sh - P[i]) * cf); if (bad[k]) q = q.map((x, i) => x * 0.35 + Rr[i] * 0.65);
        }
        d[4 * k] = q[0]; d[4 * k + 1] = q[1]; d[4 * k + 2] = q[2]; d[4 * k + 3] = 255;
      }
      cx.putImageData(im, 0, 0); e.cvv = e.ver; e.cvt = g.c.key;
    }
    c.save(); c.imageSmoothingEnabled = false; c.drawImage(e.cv, v.X(0), v.Y(0), e.W * v.s, e.Ht * v.s); c.restore();
    c.strokeStyle = g.c.line; c.strokeRect(v.X(0), v.Y(0), e.W * v.s, e.Ht * v.s);
    const P = e.pose; H.fov(g, v, P, PI / 2, 4.1, 'blue'); H.dRobot(g, v, P, g.c.ink, 0.25);
    // cross-section along the heading
    const rr = H.rows(s, 2), b = H.box(g, rr[0], 'Profile ahead: true (black) vs map ±2σ'), N = 80, xs = [], tr = [], es = [], lo = [], hi = [];
    for (let i = 0; i < N; i++) { const d = -1 + 6 * i / (N - 1), x = P.x + d * cos(P.th), y = P.y + d * sin(P.th); xs.push(d); if (x < 0 || y < 0 || x >= e.W || y >= e.Ht) { tr.push(NaN); es.push(NaN); lo.push(NaN); hi.push(NaN); continue; } tr.push(e.h(x, y)); const k = floor(y / res) * nx + floor(x / res); if (e.var[k] === Infinity) { es.push(NaN); lo.push(NaN); hi.push(NaN); } else { const sd = sqrt(e.var[k]); es.push(e.m[k]); lo.push(e.m[k] - 2 * sd); hi.push(e.m[k] + 2 * sd); } }
    const all = tr.concat(es).filter(isFinite), y0 = min(...all, -0.2) - 0.05, y1 = max(...all, 0.4) + 0.05, X = i => b.x + b.w * i / (N - 1), Y = z => b.y + b.h - (b.h) * (z - y0) / (y1 - y0);
    c.fillStyle = g.c.a('acc', 0.18); for (let i = 0; i < N - 1; i++) if (isFinite(lo[i]) && isFinite(lo[i + 1])) { c.beginPath(); c.moveTo(X(i), Y(hi[i])); c.lineTo(X(i + 1), Y(hi[i + 1])); c.lineTo(X(i + 1), Y(lo[i + 1])); c.lineTo(X(i), Y(lo[i])); c.fill(); }
    const ln = (a, col, w) => { c.strokeStyle = col; c.lineWidth = w; c.beginPath(); let st = false; for (let i = 0; i < N; i++) { if (!isFinite(a[i])) { st = false; continue; } st ? c.lineTo(X(i), Y(a[i])) : c.moveTo(X(i), Y(a[i])); st = true; } c.stroke(); };
    ln(tr, g.c.ink, 2); ln(es, g.c.acc, 2); const xr = X(N / 6); c.strokeStyle = g.c.a('ink', 0.4); c.setLineDash([3, 3]); c.beginPath(); c.moveTo(xr, b.y); c.lineTo(xr, b.y + b.h); c.stroke(); c.setLineDash([]); H.text(g, 'robot', xr + 4, b.y + 12, { sz: 12, col: g.c.mut });
    H.plot(g, rr[1], [{ d: e.err.d, c: 'blue' }], { title: 'Mean height error over mapped cells (cm)', lo: 0 });
  },
  stats(e) { let kn = 0, sv = 0; for (let k = 0; k < e.var.length; k++) if (e.var[k] < Infinity) { kn++; sv += sqrt(e.var[k]); } return [['Mapped cells', kn.toLocaleString()], ['Mean height error', (e.err.d.at(-1) ?? 0).toFixed(1) + ' cm'], ['Mean σ', (kn ? 100 * sv / kn : 0).toFixed(1) + ' cm'], ['Not traversable', e.bad.toFixed(0) + '%'], ['Odometry height drift', (e.dz * 100).toFixed(1) + ' cm']]; },
  leg: [['blue', 'Low', 's'], ['gold', 'High (faded = uncertain)', 's'], ['red', 'Too steep or step too high', 's'], ['blue', 'Depth sensor footprint']],
});

/* =============== radiance field trained from posed 1D images (NeRF-style) =============== */
const sp = x => x > 20 ? x : log(1 + exp(x)), sig = x => 1 / (1 + exp(-x));
class Adam { constructor(n, lr) { this.m = new Float32Array(n); this.v = new Float32Array(n); this.t = 0; this.lr = lr; }
  step(x, g) { this.t++; const b1 = 0.9, b2 = 0.99, c1 = 1 - b1 ** this.t, c2 = 1 - b2 ** this.t, lr = this.lr, m = this.m, v = this.v; for (let i = 0; i < x.length; i++) { const gi = g[i]; if (gi === 0 && m[i] === 0) continue; m[i] = b1 * m[i] + (1 - b1) * gi; v[i] = b2 * v[i] + (1 - b2) * gi * gi; x[i] -= lr * (m[i] / c1) / (sqrt(v[i] / c2) + 1e-8); } } }
H.Adam = Adam;
H.eng('nerf', {
  sim: true, P: { cols: 4, rows: 3, braid: 0.5, feat: 5, model: 'grid', res: 0.05, ns: 96, rays: 64, lr: 0.05, tv: 0.00001, sh: true, views: 300, its: 2, L: 6, speed: 0.5 },
  init(e) {
    const p = e.p, w = e.w; e.views = []; e.psnr = H.series(); e.tpsnr = H.series(); e.loss = H.series(); e.nv = null; e.ms = 0; e.npx = 64; e.fov = PI / 2; e.far = hypot(w.w, w.h) + 0.2; e.ev = null; e.it = 0;
    if (p.model === 'grid') { e.gx = ceil(w.w / p.res) + 1; e.gy = ceil(w.h / p.res) + 1; const n = e.gx * e.gy; e.th = new Float32Array(n * 4); for (let i = 0; i < n; i++) e.th[i * 4] = -4; e.gr = new Float32Array(n * 4); e.opt = new Adam(n * 4, p.lr); }
    else { const r = H.rng(e.seed + 3), din = 2 + 4 * p.L, Hd = 32, sz = [din * Hd, Hd, Hd * Hd, Hd, Hd * 4, 4], n = sz.reduce((a, b) => a + b, 0); e.din = din; e.Hd = Hd; e.th = new Float32Array(n); e.gr = new Float32Array(n);
      let o = 0; const he = (cnt, fan) => { for (let i = 0; i < cnt; i++) e.th[o + i] = r.n(sqrt(2 / fan)); o += cnt; }; he(din * Hd, din); o += Hd; he(Hd * Hd, Hd); o += Hd; he(Hd * 4, Hd); e.th[o] = -4; e.opt = new Adam(n, p.lr * 0.1); }
  },
  // field query: returns [sigma_raw, c0, c1, c2]; acc: gradient accumulator callback for backprop
  fGrid(e, x, y) { const p = e.p, fx = H.clamp(x / p.res, 0, e.gx - 1.001), fy = H.clamp(y / p.res, 0, e.gy - 1.001), i = floor(fx), j = floor(fy), u = fx - i, v = fy - j, k = j * e.gx + i, ks = [k, k + 1, k + e.gx, k + e.gx + 1], ws = [(1 - u) * (1 - v), u * (1 - v), (1 - u) * v, u * v], o = [0, 0, 0, 0], th = e.th; for (let q = 0; q < 4; q++) { const b = ks[q] * 4, wq = ws[q]; o[0] += wq * th[b]; o[1] += wq * th[b + 1]; o[2] += wq * th[b + 2]; o[3] += wq * th[b + 3]; } return { o, ks, ws }; },
  enc(e, x, y) { const w = e.w, a = 2 * x / w.w - 1, b = 2 * y / w.h - 1, f = new Float32Array(e.din); f[0] = a; f[1] = b; for (let l = 0; l < e.p.L; l++) { const s2 = PI * 2 ** l; f[2 + 4 * l] = sin(s2 * a); f[3 + 4 * l] = cos(s2 * a); f[4 + 4 * l] = sin(s2 * b); f[5 + 4 * l] = cos(s2 * b); } return f; },
  fMlp(e, x, y) { const th = e.th, din = e.din, Hd = e.Hd, f = this.enc(e, x, y), z1 = new Float32Array(Hd), z2 = new Float32Array(Hd), o = [0, 0, 0, 0]; let b = 0;
    for (let j = 0; j < Hd; j++) { let s2 = th[din * Hd + j]; for (let i = 0; i < din; i++) s2 += f[i] * th[i * Hd + j]; z1[j] = s2; } b = din * Hd + Hd;
    for (let j = 0; j < Hd; j++) { let s2 = th[b + Hd * Hd + j]; for (let i = 0; i < Hd; i++) if (z1[i] > 0) s2 += z1[i] * th[b + i * Hd + j]; z2[j] = s2; } b += Hd * Hd + Hd;
    for (let j = 0; j < 4; j++) { let s2 = th[b + Hd * 4 + j]; for (let i = 0; i < Hd; i++) if (z2[i] > 0) s2 += z2[i] * th[b + i * 4 + j]; o[j] = s2; } return { o, f, z1, z2 }; },
  bMlp(e, c, dO) { const th = e.th, gr = e.gr, din = e.din, Hd = e.Hd, { f, z1, z2 } = c, b2 = din * Hd + Hd, b3 = b2 + Hd * Hd + Hd, d2 = new Float32Array(Hd), d1 = new Float32Array(Hd);
    for (let i = 0; i < Hd; i++) { if (z2[i] <= 0) continue; let s2 = 0; for (let j = 0; j < 4; j++) { gr[b3 + i * 4 + j] += z2[i] * dO[j]; s2 += th[b3 + i * 4 + j] * dO[j]; } d2[i] = s2; } for (let j = 0; j < 4; j++) gr[b3 + Hd * 4 + j] += dO[j];
    for (let i = 0; i < Hd; i++) { if (z1[i] <= 0) continue; let s2 = 0; for (let j = 0; j < Hd; j++) { if (d2[j] === 0) continue; gr[b2 + i * Hd + j] += z1[i] * d2[j]; s2 += th[b2 + i * Hd + j] * d2[j]; } d1[i] = s2; } for (let j = 0; j < Hd; j++) gr[b2 + Hd * Hd + j] += d2[j];
    for (let i = 0; i < din; i++) { const fi = f[i]; if (fi === 0) continue; for (let j = 0; j < Hd; j++) if (d1[j] !== 0) gr[i * Hd + j] += fi * d1[j]; } for (let j = 0; j < Hd; j++) gr[din * Hd + j] += d1[j]; },
  // volume rendering of one ray; if tgt given, accumulate gradients of (C - tgt)^2
  ray(e, ox, oy, a, jit, tgt) {
    const p = e.p, N = p.model === 'grid' ? p.ns : min(p.ns, 64), dl = e.far / N, dx = cos(a), dy = sin(a), S = 20, cs = [], sg = [], cc = [], ts = [], pre = [];
    let T = 1, C = 0, Dp = 0;
    for (let i = 0; i < N; i++) {
      const t = (i + (jit ? e.r() : 0.5)) * dl, x = ox + t * dx, y = oy + t * dy, q = p.model === 'grid' ? this.fGrid(e, x, y) : this.fMlp(e, x, y), o = q.o;
      const s2 = sp(o[0]) * S, ci = sig(o[1] + (p.sh ? o[2] * dx + o[3] * dy : 0)), al = 1 - exp(-s2 * dl), wv = T * al;
      C += wv * ci; Dp += wv * t; cs.push(q); sg.push(s2); cc.push(ci); ts.push(T); pre.push(o); T *= 1 - al; if (T < 1e-4 && !tgt) break;
    }
    const bg = 0; C += T * bg; Dp += T * e.far;
    if (tgt === undefined) return { C, D: Dp };
    const dC = 2 * (C - tgt); let suf = T * bg; // suffix sum of w_k c_k for k > i, plus background
    for (let i = cs.length - 1; i >= 0; i--) {
      const s2 = sg[i], al = 1 - exp(-s2 * dl), Ti1 = ts[i] * (1 - al), ci = cc[i], o = pre[i];
      const gS = dC * dl * (Ti1 * ci - suf) * S * sig(o[0]), gc = dC * ts[i] * al * ci * (1 - ci), dO = [gS, gc, p.sh ? gc * dx : 0, p.sh ? gc * dy : 0];
      suf += ts[i] * al * ci;
      if (p.model === 'grid') { const { ks, ws } = cs[i], gr = e.gr; for (let q = 0; q < 4; q++) { const b = ks[q] * 4, wq = ws[q]; gr[b] += wq * dO[0]; gr[b + 1] += wq * dO[1]; gr[b + 2] += wq * dO[2]; gr[b + 3] += wq * dO[3]; } }
      else this.bMlp(e, cs[i], dO);
    }
    return { C, D: Dp, L: (C - tgt) ** 2 };
  },
  step(e) {
    const p = e.p; e.sim.step(); const t0 = performance.now();
    if (e.t % 3 === 0) { const P = { ...e.sim.p }, cam = H.cam(e.w, P, { n: e.npx, fov: e.fov }); e.views.push({ P, I: cam.I }); if (e.views.length > p.views) e.views.splice(e.r.int(e.views.length - 1), 1); }
    if (!e.views.length) return; const f = (e.npx / 2) / Math.tan(e.fov / 2), nr = p.model === 'grid' ? p.rays : min(p.rays, 24);
    for (let it = 0; it < (p.model === 'grid' ? p.its : 1); it++) {
      e.gr.fill(0); let L = 0;
      for (let k = 0; k < nr; k++) { const V = e.views[e.r.int(e.views.length)], u = e.r.int(e.npx), b = atan2(u + 0.5 - e.npx / 2, f); L += this.ray(e, V.P.x, V.P.y, V.P.th + b, true, V.I[u]).L; }
      for (let i = 0; i < e.gr.length; i++) e.gr[i] /= nr;
      if (p.model === 'grid' && p.tv > 0) { const th = e.th, gr = e.gr, gx = e.gx, gy = e.gy; for (let j = 0; j < gy - 1; j++) for (let i = 0; i < gx - 1; i++) { const k = (j * gx + i) * 4; for (const nb of [4, gx * 4]) { const d = th[k] - th[k + nb]; gr[k] += p.tv * d; gr[k + nb] -= p.tv * d; } } }
      e.opt.lr = p.model === 'grid' ? p.lr : p.lr * 0.1; e.opt.step(e.th, e.gr); e.loss.push(L / nr); e.it++;
    }
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
    if (e.t % 4 === 0) this.evalView(e);
  },
  evalView(e) { // a novel view: an earlier camera shifted sideways and turned, so it was never seen exactly
    if (!e.nv || e.t % 60 === 0) { const V = e.views[max(0, e.views.length - 1 - 12)].P, sd = e.r() < 0.5 ? -1 : 1; let q = { x: V.x - sin(V.th) * 0.15 * sd, y: V.y + cos(V.th) * 0.15 * sd, th: V.th + sd * 12 * D }; if (e.w.dist(q.x, q.y) < 0.12) q = { ...V }; e.nv = q; }
    const P = e.nv, cam = H.cam(e.w, P, { n: e.npx, fov: e.fov }), f = (e.npx / 2) / Math.tan(e.fov / 2), I = new Float32Array(e.npx), Dd = new Float32Array(e.npx); let se = 0;
    for (let u = 0; u < e.npx; u++) { const b = atan2(u + 0.5 - e.npx / 2, f), r = this.ray(e, P.x, P.y, P.th + b, false); I[u] = r.C; Dd[u] = r.D * cos(b); se += (r.C - cam.I[u]) ** 2; }
    e.ev = { I, D: Dd, T: cam.I, TD: cam.D }; e.psnr.push(-10 * Math.log10(max(se / e.npx, 1e-6))); const tl = e.loss.d.slice(-20); e.tpsnr.push(-10 * Math.log10(max(H.mean(tl), 1e-6)));
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.36), w = e.w, v = e.v = H.view(m, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx;
    // top-down view of the learned field: colour = learned intensity, opacity = how much density
    const gx = p.model === 'grid' ? e.gx : ceil(w.w / 0.1) + 1, gy = p.model === 'grid' ? e.gy : ceil(w.h / 0.1) + 1, rs = p.model === 'grid' ? p.res : 0.1;
    if (!e.cv || e.cv.width !== gx) { e.cv = document.createElement('canvas'); e.cv.width = gx; e.cv.height = gy; e.cvi = -1; }
    if (e.it !== e.cvi && (p.model === 'grid' || e.t % 20 === 0 || e.cvi < 0)) {
      const cx = e.cv.getContext('2d'), im = cx.createImageData(gx, gy), d = im.data, P = g.c.rgb.panel, I = g.c.rgb.ink;
      for (let j = 0; j < gy; j++) for (let i = 0; i < gx; i++) { const o = p.model === 'grid' ? Array.from(e.th.subarray((j * gx + i) * 4, (j * gx + i) * 4 + 4)) : this.fMlp(e, i * rs, j * rs).o, al = min(1, sp(o[0]) * 20 * 0.04), k = 4 * (j * gx + i); d[k] = P[0] + (I[0] - P[0]) * al; d[k + 1] = P[1] + (I[1] - P[1]) * al; d[k + 2] = P[2] + (I[2] - P[2]) * al; d[k + 3] = 255; }
      cx.putImageData(im, 0, 0); e.cvi = e.it;
    }
    c.save(); c.imageSmoothingEnabled = p.model !== 'grid'; c.drawImage(e.cv, v.X(-rs / 2), v.Y(-rs / 2), gx * rs * v.s, gy * rs * v.s); c.restore();
    H.dMaze(g, v, w, { a: 0.15, lw: 1 });
    c.fillStyle = g.c.a('blue', 0.6); for (const V of e.views) { const X = v.X(V.P.x), Y = v.Y(V.P.y); c.fillRect(X - 1.5, Y - 1.5, 3, 3); }
    if (e.nv) H.fov(g, v, e.nv, e.fov, 0.8, 'acc'); H.dRobot(g, v, e.sim.p, g.c.ink, 0.12);
    const rr = H.rows(s, 2), b = H.box(g, rr[0], 'Novel view: real (top) vs rendered (bottom)');
    if (e.ev) { const hh = min(34, (b.h - 30) / 2.4); H.strip(g, { x: b.x, y: b.y, w: b.w, h: hh }, e.ev.T); H.strip(g, { x: b.x, y: b.y + hh + 4, w: b.w, h: hh }, e.ev.I);
      const y0 = b.y + 2 * hh + 12, h2 = b.y + b.h - y0, n = e.npx, dm = max(...e.ev.TD, 1); if (h2 > 20) { const ln = (a, col) => { c.strokeStyle = col; c.lineWidth = 1.8; c.beginPath(); for (let u = 0; u < n; u++) { const X = b.x + b.w * (u + 0.5) / n, Y = y0 + h2 * min(1, a[u] / dm); u ? c.lineTo(X, Y) : c.moveTo(X, Y); } c.stroke(); }; ln(e.ev.TD, g.c.ink); ln(e.ev.D, g.c.acc); H.text(g, 'depth: true (black), rendered (orange)', b.x, y0 - 1, { sz: 12, col: g.c.mut }); } }
    H.plot(g, rr[1], [{ d: e.tpsnr.d, c: 'blue', l: 'Training rays' }, { d: e.psnr.d, c: 'acc', l: 'Novel view' }], { title: 'PSNR (dB, higher is better)', lab: true });
  },
  stats(e) { return [['Training views', e.views.length], ['Parameters', e.th.length.toLocaleString()], ['Iterations', e.it.toLocaleString()], ['PSNR, novel view', (e.psnr.d.at(-1) ?? 0).toFixed(1) + ' dB'], ['Train time / step', e.ms.toFixed(1) + ' ms']]; },
  leg: [['ink', 'Learned density (darker = more opaque)', 's'], ['blue', 'Training camera positions', 's'], ['acc', 'Novel test view']],
});

/* =============== 3D scene graph: building > rooms > places > objects =============== */
const OBJ = [['Chair', 'C'], ['Table', 'T'], ['Sofa', 'S'], ['Plant', 'P'], ['Lamp', 'L'], ['Bed', 'B']], RC = ['acc', 'blue', 'teal', 'gold', 'plum', 'red', 'ink'];
H.eng('scenegraph', {
  sim: true, P: { cols: 12, rows: 8, kap: 0.6, ps: 1, orng: 2.5, nobj: 3, speed: 0.6 },
  build(e) { // rooms laid out on a 3 x 2 grid with doorways
    const w = e.w, r = H.rng(e.seed * 17 + 3), C = w.C, R = w.R, xs = [0, 3 + r.int(2), 7 + r.int(2), C], ys = [0, 3 + r.int(3), R];
    for (let y = 0; y < R; y++) for (let x = 1; x < C; x++) w.V[y][x] = xs.includes(x) ? 1 : 0; for (let y = 1; y < R; y++) for (let x = 0; x < C; x++) w.Hw[y][x] = ys.includes(y) ? 1 : 0;
    for (let a = 1; a < 3; a++) for (let b = 0; b < 2; b++) w.V[ys[b] + r.int(ys[b + 1] - ys[b])][xs[a]] = 0;
    for (let a = 0; a < 3; a++) if (a !== 1 || r() < 0.7) w.Hw[ys[1]][xs[a] + r.int(xs[a + 1] - xs[a])] = 0;
    for (let k = 0; k < 2; k++) { const x = 1 + r.int(C - 2), y = 1 + r.int(R - 2); if (!xs.includes(x) && !ys.includes(y)) w.Hw[y][x] = 1; }
    w.build(r, { feat: 3 }); e.rooms = 6; e.xs = xs; e.ys = ys;
    e.objs = []; for (let a = 0; a < 3; a++) for (let b = 0; b < 2; b++) for (let k = 0; k < e.p.nobj; k++) { const x = r.u(xs[a] + 0.3, xs[a + 1] - 0.3), y = r.u(ys[b] + 0.3, ys[b + 1] - 0.3); if (w.dist(x, y) < 0.25) continue; e.objs.push({ x, y, c: r.int(OBJ.length), seen: 0, ex: 0, ey: 0 }); }
  },
  init(e) {
    this.build(e); const w = e.w, p = e.p; e.sim = new H.Sim(w, e.seed, { speed: p.speed }); e.G = new H.Grid(w.w + 0.1, w.h + 0.1, 0.1, -0.05, -0.05); e.places = new Map(); e.lab = null; e.nr = 0; e.ms = 0; e.scan = null;
  },
  step(e) {
    const p = e.p, s = e.sim; s.step(); if (e.t % 2) return; const t0 = performance.now(), P = s.p;
    const sc = e.scan = s.scan(P, 90, TAU, 4, 0.02); e.G.insert(P, sc, -0.4, 0.85, -4, 4);
    for (const o of e.objs) { const d = hypot(o.x - P.x, o.y - P.y); if (d > p.orng || abs(H.wrap(atan2(o.y - P.y, o.x - P.x) - P.th)) > 60 * D || !e.w.sees(P.x, P.y, o.x, o.y)) continue; o.seen++; const ex = o.x + e.r.n(0.05), ey = o.y + e.r.n(0.05); o.ex += (ex - o.ex) / o.seen; o.ey += (ey - o.ey) / o.seen; }
    if (e.t % 10 === 0) this.layers(e);
    e.ms = 0.8 * e.ms + 0.2 * (performance.now() - t0);
  },
  layers(e) {
    const p = e.p, G = e.G, nx = G.nx, ny = G.ny, d = G.d, w = e.w;
    const E = H.edt(nx, ny, G.res, k => d[k] > 0.4 || abs(d[k]) < 0.05, 3), lab = new Int16Array(nx * ny).fill(-1); let nr = 0; const size = [];
    for (let k = 0; k < nx * ny; k++) { if (lab[k] >= 0 || E[k] <= p.kap || d[k] > -0.4) continue; const st = [k]; lab[k] = nr; let n = 0; while (st.length) { const u = st.pop(); n++; const i = u % nx, j = floor(u / nx); for (const v of [i > 0 ? u - 1 : -1, i < nx - 1 ? u + 1 : -1, j > 0 ? u - nx : -1, j < ny - 1 ? u + nx : -1]) if (v >= 0 && lab[v] < 0 && E[v] > p.kap && d[v] < -0.4) { lab[v] = nr; st.push(v); } } size.push(n); nr++; }
    // grow room labels through the rest of the free space (doors join the nearest room)
    const q = []; for (let k = 0; k < nx * ny; k++) if (lab[k] >= 0 && size[lab[k]] >= 12) q.push(k); else if (lab[k] >= 0) lab[k] = -1;
    for (let h = 0; h < q.length; h++) { const u = q[h], i = u % nx, j = floor(u / nx); for (const v of [i > 0 ? u - 1 : -1, i < nx - 1 ? u + 1 : -1, j > 0 ? u - nx : -1, j < ny - 1 ? u + nx : -1]) if (v >= 0 && lab[v] < 0 && d[v] < -0.4) { lab[v] = lab[u]; q.push(v); } }
    const used = [...new Set([...lab].filter(x => x >= 0))], remap = new Map(used.map((x, i) => [x, i])); for (let k = 0; k < lab.length; k++) if (lab[k] >= 0) lab[k] = remap.get(lab[k]);
    e.lab = lab; e.nr = used.length; e.labv = (e.labv || 0) + 1; e.Gl = e.Gl || new H.Grid(w.w + 0.1, w.h + 0.1, 0.1, -0.05, -0.05); e.Gl.d = Float32Array.from(lab); e.Gl.ver = e.labv;
    // places on a lattice where the map is known free; edges between free neighbours
    e.places = new Map(); const s2 = p.ps; for (let y = s2 / 2; y < w.h; y += s2) for (let x = s2 / 2; x < w.w; x += s2) { const k = G.idx(x, y); if (k < 0 || d[k] > -0.4 || E[k] < 0.15) continue; e.places.set(x.toFixed(2) + ',' + y.toFixed(2), { x, y, room: lab[k], clr: E[k] }); }
    e.pe = []; const pl = [...e.places.values()]; for (let i = 0; i < pl.length; i++) for (let j = i + 1; j < pl.length; j++) { const a = pl[i], b = pl[j]; if (hypot(a.x - b.x, a.y - b.y) > s2 * 1.01) continue; if (w.sees(a.x, a.y, b.x, b.y, 0.02)) e.pe.push([a, b]); }
    for (const o of e.objs) if (o.seen) { let bp = null, bd = Infinity; for (const pl2 of pl) { const dd = hypot(pl2.x - o.ex, pl2.y - o.ey); if (dd < bd && w.sees(pl2.x, pl2.y, o.ex, o.ey, 0.05)) { bd = dd; bp = pl2; } } o.pl = bp; }
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.4), w = e.w, v = e.v = H.view(m, -0.2, -0.2, w.w + 0.2, w.h + 0.2), c = g.ctx;
    H.dGrid(g, v, e.G, H.occFn(g)); if (e.Gl) { const cols = RC.map(k => g.c.rgb[k]); H.dGrid(g, v, e.Gl, x => x < 0 ? [0, 0, 0, 0] : [...cols[x % RC.length], 46]); }
    H.dMaze(g, v, w, { a: 0.3 });
    c.strokeStyle = g.c.a('ink', 0.25); c.lineWidth = 1; c.beginPath(); for (const [a, b] of e.pe || []) { c.moveTo(v.X(a.x), v.Y(a.y)); c.lineTo(v.X(b.x), v.Y(b.y)); } c.stroke();
    for (const pl of e.places.values()) { c.fillStyle = pl.room >= 0 ? g.c[RC[pl.room % RC.length]] : g.c.mut; c.beginPath(); c.arc(v.X(pl.x), v.Y(pl.y), 3.5, 0, TAU); c.fill(); }
    for (const o of e.objs) { const X = v.X(o.seen ? o.ex : o.x), Y = v.Y(o.seen ? o.ey : o.y); c.globalAlpha = o.seen ? 1 : 0.25; c.fillStyle = g.c.ink; c.fillRect(X - 7, Y - 7, 14, 14); H.text(g, OBJ[o.c][1], X, Y + 4.5, { sz: 11, col: g.c.panel, al: 'center', w: 700 }); c.globalAlpha = 1; }
    H.dRobot(g, v, e.sim.p, g.c.ink, 0.15);
    // layered graph on the right: building, rooms, places, objects
    const b = H.box(g, s, 'Scene graph layers'), L = [['Building', b.y + 14], ['Rooms', b.y + b.h * 0.3], ['Places', b.y + b.h * 0.62], ['Objects', b.y + b.h - 10]], X = x => b.x + 58 + (b.w - 66) * x / w.w;
    for (const [n, y] of L) { H.text(g, n, b.x, y + 4, { sz: 12, col: g.c.mut }); c.strokeStyle = g.c.a('line', 0.8); c.setLineDash([2, 4]); c.beginPath(); c.moveTo(b.x + 54, y); c.lineTo(b.x + b.w, y); c.stroke(); c.setLineDash([]); }
    const rooms = []; for (let r2 = 0; r2 < e.nr; r2++) { let sx = 0, n = 0; for (const pl of e.places.values()) if (pl.room === r2) { sx += pl.x; n++; } if (n) rooms.push({ r: r2, x: sx / n }); }
    const bx = X(w.w / 2); c.lineWidth = 1;
    for (const ro of rooms) { c.strokeStyle = g.c.a('ink', 0.35); c.beginPath(); c.moveTo(bx, L[0][1]); c.lineTo(X(ro.x), L[1][1]); c.stroke(); }
    for (const pl of e.places.values()) { const ro = rooms.find(q => q.r === pl.room); if (!ro) continue; c.strokeStyle = g.c.a(RC[pl.room % RC.length], 0.35); c.beginPath(); c.moveTo(X(ro.x), L[1][1]); c.lineTo(X(pl.x), L[2][1] + (pl.y / w.h - 0.5) * 14); c.stroke(); }
    for (const o of e.objs) if (o.seen && o.pl) { c.strokeStyle = g.c.a('ink', 0.3); c.beginPath(); c.moveTo(X(o.pl.x), L[2][1] + (o.pl.y / w.h - 0.5) * 14); c.lineTo(X(o.ex), L[3][1]); c.stroke(); }
    c.fillStyle = g.c.ink; c.beginPath(); c.arc(bx, L[0][1], 6, 0, TAU); c.fill();
    for (const ro of rooms) { c.fillStyle = g.c[RC[ro.r % RC.length]]; c.beginPath(); c.arc(X(ro.x), L[1][1], 7, 0, TAU); c.fill(); }
    for (const pl of e.places.values()) { c.fillStyle = pl.room >= 0 ? g.c[RC[pl.room % RC.length]] : g.c.mut; c.beginPath(); c.arc(X(pl.x), L[2][1] + (pl.y / w.h - 0.5) * 14, 2.5, 0, TAU); c.fill(); }
    for (const o of e.objs) if (o.seen) { const xx = X(o.ex), yy = L[3][1]; c.fillStyle = g.c.ink; c.fillRect(xx - 6, yy - 6, 12, 12); H.text(g, OBJ[o.c][1], xx, yy + 4, { sz: 10, col: g.c.panel, al: 'center', w: 700 }); }
  },
  stats(e) { const seen = e.objs.filter(o => o.seen).length; return [['Rooms found', `${e.nr} (true 6)`], ['Places', e.places.size], ['Objects found', `${seen} of ${e.objs.length}`], ['Layer update', e.ms.toFixed(1) + ' ms']]; },
  leg: [['acc', 'Rooms (tint) and their places (dots)', 's'], ['ink', 'Objects: C chair, T table, S sofa, P plant, L lamp, B bed', 's']],
});
})();
