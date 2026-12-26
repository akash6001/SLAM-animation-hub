/* content-h.js: minis and methods for L (exploration and active SLAM) */
(() => {
'use strict';
const { sin, cos, sqrt, abs, min, max, floor, exp, PI, hypot } = Math, TAU = 2 * PI;
const T = H.mT, dot = H.mDot, ell = H.mEll, line = H.mLine;
const ring = (g, x, y, r, col, lw = 1.8) => { const c = g.ctx; c.strokeStyle = col; c.lineWidth = lw; c.beginPath(); c.arc(x, y, r, 0, TAU); c.stroke(); };
const poly = (g, pts, col, lw = 2, dash) => { const c = g.ctx; c.save(); c.strokeStyle = col; c.lineWidth = lw; if (dash) c.setLineDash(dash); c.beginPath(); pts.forEach((p, i) => i ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1])); c.stroke(); c.restore(); };
const ease = x => x <= 0 ? 0 : x >= 1 ? 1 : x * x * (3 - 2 * x);

/* a small grid world shared by the first three minis (16 x 9 cells, # = wall) */
const MAP = ['################', '#....#.........#', '#....#..####...#', '#....#.....#...#', '#..........#...#', '#....###...#...#', '#......#.......#', '#......#.......#', '################'];
const GW = 16, GH = 9, WALL = new Uint8Array(GW * GH);
for (let j = 0; j < GH; j++) for (let i = 0; i < GW; i++) WALL[j * GW + i] = MAP[j][i] === '#' ? 1 : 0;
const NB4 = [[1, 0], [-1, 0], [0, 1], [0, -1]], NB8 = [...NB4, [1, 1], [1, -1], [-1, 1], [-1, -1]];
// cells visible from (cx, cy) within radius R (cells): a wall cell is seen but blocks what lies behind it
const visible = (cx, cy, R) => {
  const seen = new Uint8Array(GW * GH);
  for (let k = 0; k < 360; k++) {
    const a = k * TAU / 360, dx = cos(a), dy = sin(a);
    for (let s = 0; s <= R; s += 0.1) { const i = floor(cx + 0.5 + dx * s), j = floor(cy + 0.5 + dy * s); if (i < 0 || j < 0 || i >= GW || j >= GH) break; seen[j * GW + i] = 1; if (WALL[j * GW + i]) break; }
  }
  return seen;
};
const frontierOf = seen => { const f = new Uint8Array(GW * GH); for (let j = 1; j < GH - 1; j++) for (let i = 1; i < GW - 1; i++) { const k = j * GW + i; if (!seen[k] || WALL[k]) continue; for (const [a, b] of NB4) if (!seen[(j + b) * GW + i + a]) { f[k] = 1; break; } } return f; };
const clusters = f => {
  const lab = new Int16Array(GW * GH).fill(-1), out = [];
  for (let k = 0; k < GW * GH; k++) {
    if (!f[k] || lab[k] >= 0) continue; const cells = [k]; lab[k] = out.length;
    for (let h = 0; h < cells.length; h++) { const u = cells[h], i = u % GW, j = floor(u / GW); for (const [a, b] of NB8) { const v = (j + b) * GW + i + a; if (i + a >= 0 && j + b >= 0 && i + a < GW && j + b < GH && f[v] && lab[v] < 0) { lab[v] = out.length; cells.push(v); } } }
    let sx = 0, sy = 0; for (const c of cells) { sx += c % GW; sy += floor(c / GW); } sx /= cells.length; sy /= cells.length;
    let rep = cells[0], bd = 1e9; for (const c of cells) { const d = (c % GW - sx) ** 2 + (floor(c / GW) - sy) ** 2; if (d < bd) { bd = d; rep = c; } }
    out.push({ cells, rep });
  }
  return out;
};
const gridView = g => { const s = min((g.W - 16) / GW, (g.H - 30) / GH), ox = (g.W - s * GW) / 2, oy = 8; return { s, ox, oy, X: i => ox + (i + 0.5) * s, Y: j => oy + (j + 0.5) * s }; };
const drawGrid = (g, v, seen, col) => {
  const c = g.ctx;
  for (let j = 0; j < GH; j++) for (let i = 0; i < GW; i++) {
    const k = j * GW + i, x = v.ox + i * v.s, y = v.oy + j * v.s;
    c.fillStyle = !seen[k] ? g.c.a('mut', 0.28) : WALL[k] ? g.c.ink : (col ? col(k) : null) || g.c.panel; c.fillRect(x, y, v.s + 0.5, v.s + 0.5);
  }
  c.strokeStyle = g.c.a('line', 0.6); c.lineWidth = 0.5; c.beginPath(); for (let i = 0; i <= GW; i++) { c.moveTo(v.ox + i * v.s, v.oy); c.lineTo(v.ox + i * v.s, v.oy + GH * v.s); } for (let j = 0; j <= GH; j++) { c.moveTo(v.ox, v.oy + j * v.s); c.lineTo(v.ox + GW * v.s, v.oy + j * v.s); } c.stroke();
};
const START = [2, 4], SEEN0 = visible(2, 4, 7);

H.mini('frontierCells', 'Frontier cells', 'As the sensor reveals more of the grid, known free cells turn white, walls black, and the rest stays grey. Frontier cells (gold) are free cells that touch unknown ones. Grouping them gives frontier clusters; the ring marks each cluster’s representative cell, a candidate goal.', (g, t, st) => {
  const R = 1.5 + 1.55 * min(5, (t % 6) * 1.25), key = R.toFixed(1);
  if (st.k !== key) { st.k = key; st.seen = visible(START[0], START[1], R); st.f = frontierOf(st.seen); st.cl = clusters(st.f); }
  const v = gridView(g); drawGrid(g, v, st.seen, k => st.f[k] ? g.c.gold : null);
  for (const q of st.cl) ring(g, v.X(q.rep % GW), v.Y(floor(q.rep / GW)), v.s * 0.55, g.c.acc, 2);
  dot(g, v.X(START[0]), v.Y(START[1]), v.s * 0.32, g.c.acc);
  let n = 0; for (const x of st.f) n += x; T(g, `sensor range ${R.toFixed(1)} cells · frontier cells ${n} · clusters ${st.cl.length}`, g.W / 2, g.H - 6, { al: 'center' });
});

H.mini('wavefront', 'Wavefront to the nearest frontier', 'The planner floods outward from the robot through known free cells; shading shows path cost. The first frontier cell the wave touches belongs to the nearest frontier, which is where Yamauchi’s original method drives next.', (g, t, st) => {
  if (!st.d) {
    const f = frontierOf(SEEN0), d = new Int16Array(GW * GH).fill(-1), q = [START[1] * GW + START[0]]; d[q[0]] = 0;
    for (let h = 0; h < q.length; h++) { const u = q[h], i = u % GW, j = floor(u / GW); for (const [a, b] of NB4) { const w = (j + b) * GW + i + a; if (SEEN0[w] && !WALL[w] && d[w] < 0) { d[w] = d[u] + 1; q.push(w); } } }
    let best = -1; for (let k = 0; k < GW * GH; k++) if (f[k] && d[k] >= 0 && (best < 0 || d[k] < d[best])) best = k;
    st.d = d; st.f = f; st.best = best; st.max = max(...d);
  }
  const v = gridView(g), wave = (t % 6) * 4, d = st.d;
  drawGrid(g, v, SEEN0, k => { if (st.f[k] && d[k] <= wave) return g.c.gold; if (d[k] >= 0 && d[k] <= wave) return g.c.a('blue', 0.12 + 0.5 * (1 - d[k] / st.max)); if (st.f[k]) return g.c.a('gold', 0.45); return null; });
  dot(g, v.X(START[0]), v.Y(START[1]), v.s * 0.32, g.c.acc);
  const b = st.best, reached = d[b] <= wave;
  if (reached) { ring(g, v.X(b % GW), v.Y(floor(b / GW)), v.s * 0.6, g.c.acc, 2.2); T(g, `nearest frontier reached after ${d[b]} steps`, g.W / 2, g.H - 6, { al: 'center', col: g.c.ink, w: 600 }); }
  else T(g, `wave at cost ${floor(wave)}`, g.W / 2, g.H - 6, { al: 'center' });
});

H.mini('infoGain', 'Information gain of a viewpoint', 'For each candidate view (rings), rays are cast through the current map: they pass through free and unknown cells and stop at known walls. The unknown cells they cross (blue) are the expected gain. Unknown cells are treated as see-through, so the estimate is optimistic.', (g, t, st) => {
  const C = [[4, 6], [8, 4], [3, 2]], ci = floor(t / 2.2) % C.length, R = 5;
  if (!st.g) {
    st.g = C.map(([cx, cy]) => { const hit = new Uint8Array(GW * GH), rays = []; for (let k = 0; k < 48; k++) { const a = k * TAU / 48, dx = cos(a), dy = sin(a); let ex = cx, ey = cy; for (let s = 0; s <= R; s += 0.1) { const i = floor(cx + 0.5 + dx * s), j = floor(cy + 0.5 + dy * s); if (i < 0 || j < 0 || i >= GW || j >= GH) break; const q = j * GW + i; ex = cx + dx * s; ey = cy + dy * s; if (SEEN0[q] && WALL[q]) break; if (!SEEN0[q]) hit[q] = 1; } rays.push([ex, ey]); } let n = 0; for (const x of hit) n += x; return { hit, rays, n }; });
  }
  const v = gridView(g), G = st.g[ci], [cx, cy] = C[ci], c = g.ctx;
  drawGrid(g, v, SEEN0, null);
  c.fillStyle = g.c.a('blue', 0.55); for (let k = 0; k < GW * GH; k++) if (G.hit[k]) c.fillRect(v.ox + (k % GW) * v.s + 1, v.oy + floor(k / GW) * v.s + 1, v.s - 2, v.s - 2);
  c.strokeStyle = g.c.a('blue', 0.35); c.lineWidth = 1; c.beginPath(); for (const [ex, ey] of G.rays) { c.moveTo(v.X(cx), v.Y(cy)); c.lineTo(v.X(ex), v.Y(ey)); } c.stroke();
  C.forEach(([x, y], i) => { ring(g, v.X(x), v.Y(y), v.s * 0.5, i === ci ? g.c.acc : g.c.a('ink', 0.5), i === ci ? 2.4 : 1.4); T(g, String.fromCharCode(65 + i), v.X(x) - v.s * 0.6, v.Y(y) - v.s * 0.4, { col: g.c.ink, w: 650, al: 'right' }); });
  T(g, C.map((_, i) => `${String.fromCharCode(65 + i)}: ${st.g[i].n} ${st.g[i].n === 1 ? 'cell' : 'cells'}`).join(' · '), g.W / 2, g.H - 6, { al: 'center', col: g.c.mut });
});

H.mini('gainCost', 'Gain against travel cost', 'Utility U = G·e^(−λL) for three candidate views: A is big but far (12 m², 8 m), B medium (6 m², 3 m), C small and close (3 m², 1 m). As the distance penalty λ sweeps up, the best choice (thick line) switches from A to B to C.', (g, t) => {
  const cand = [['A', 12, 8, 'blue'], ['B', 6, 3, 'teal'], ['C', 3, 1, 'plum']], lam = 0.8 * (0.5 - 0.5 * cos(t * 0.55)), A = H.mAxes(g, 0, 0.8, 12.5, 22);
  const U = (q, l) => q[1] * exp(-l * q[2]); let best = 0; cand.forEach((q, i) => { if (U(q, lam) > U(cand[best], lam)) best = i; });
  cand.forEach((q, i) => { H.mCurve(g, l => U(q, l), 0, 0.8, A.X, A.Y, i === best ? g.c[q[3]] : g.c.a(q[3], 0.55), i === best ? 3 : 1.6); T(g, `${q[0]}: ${q[1]} m², ${q[2]} m`, A.X(i === 0 ? 0.03 : i === 1 ? 0.3 : 0.62), A.Y(i === 0 ? 10.5 : i === 1 ? 3.6 : 2.2) - 4, { col: g.c[q[3]], w: 600 }); });
  line(g, A.X(lam), 14, A.X(lam), A.Y(0), g.c.acc, 1.5, [4, 3]); dot(g, A.X(lam), A.Y(U(cand[best], lam)), 4.5, g.c.acc);
  T(g, `λ = ${lam.toFixed(2)} per metre → go to ${cand[best][0]}`, g.W - 12, 16, { al: 'right', col: g.c.ink, w: 600 }); T(g, 'λ →', g.W - 12, g.H - 6, { al: 'right' });
});

H.mini('loopUncertainty', 'Loop closing shrinks uncertainty', 'While the robot explores new ground its pose uncertainty (ellipses) grows and its estimate (orange) drifts from the truth (grey). Back at a known place it closes the loop: the current pose snaps back and the correction spreads along the trajectory, shrinking the earlier ellipses too.', (g, t) => {
  const cyc = 8, u = (t % cyc) / cyc, run = min(1, u / 0.62), close = ease((u - 0.66) / 0.18), n = 16, cx = g.W / 2, cy = (g.H - 18) / 2 + 4, rx = min(g.W * 0.34, 130), ry = min(g.H * 0.32, 52);
  const truth = s => { const a = PI / 2 + s * TAU * 0.97; return [cx + rx * cos(a), cy + ry * sin(a)]; };
  const drift = s => { const [x, y] = truth(s), d = 26 * s * s; return [x + d * 0.9, y - d * 0.4]; };
  const est = s => { const [x, y] = truth(s), [ex, ey] = drift(s), f = 1 - close; return [x + (ex - x) * f, y + (ey - y) * f]; };
  const ptsT = [], ptsE = []; for (let i = 0; i <= 60 * run; i++) { const s = i / 60; ptsT.push(truth(s)); ptsE.push(est(s)); }
  poly(g, ptsT, g.c.a('ink', 0.35), 1.6, [4, 3]); poly(g, ptsE, g.c.acc, 2);
  for (let k = 0; k <= n; k++) { const s = k / n; if (s > run + 1e-9) break; const grow = 2 + 15 * s, bridge = 2 + 15 * 4 * s * (1 - s) * 0.45, r = grow + (bridge - grow) * close, [x, y] = est(s); ell(g, x, y, r * r, 0, r * r * 0.55, 1, g.c.a('acc', 0.7), 1.2); }
  const [sx, sy] = truth(0); dot(g, sx, sy, 4, g.c.ink); T(g, 'start', sx + 8, sy + 4, { col: g.c.ink });
  if (close > 0) { const [ex, ey] = drift(1); line(g, ex, ey, sx, sy, g.c.a('teal', 1 - 0.6 * close), 2.4); T(g, 'loop closed', g.W - 12, 16, { al: 'right', col: g.c.teal, w: 600 }); }
  else T(g, run < 1 ? 'exploring: uncertainty grows' : 'back near the start', g.W - 12, 16, { al: 'right', col: g.c.ink, w: 600 });
});

H.mini('entropyTerms', 'Map and pose uncertainty', 'Active SLAM tracks two uncertainties. The map’s entropy (blue) falls as new space is seen. The pose entropy (orange) climbs while exploring and drops at each loop closure (dashed lines). A policy scores actions by the expected drop in their sum, weighing new space against a better pose.', (g, t) => {
  const A = H.mAxes(g, 0, 1, 1.15, 22), loops = [0.36, 0.71], x0 = (t * 0.12) % 1;
  const Hm = x => 0.95 * (1 - ease(x * 1.15)) + 0.05, Hp = x => { let last = 0; for (const l of loops) if (x >= l) last = l; const base = last ? 0.12 : 0.05; return base + 0.55 * sqrt(max(0, x - last)); };
  for (const l of loops) line(g, A.X(l), 14, A.X(l), A.Y(0), g.c.a('teal', 0.8), 1.4, [4, 3]);
  H.mCurve(g, Hm, 0, 1, A.X, A.Y, g.c.blue, 2); H.mCurve(g, Hp, 0, 1, A.X, A.Y, g.c.acc, 2); H.mCurve(g, x => Hm(x) * 0.6 + Hp(x) * 0.6, 0, 1, A.X, A.Y, g.c.a('ink', 0.6), 1.4);
  line(g, A.X(x0), 14, A.X(x0), A.Y(0), g.c.a('ink', 0.4), 1); dot(g, A.X(x0), A.Y(Hm(x0)), 3.5, g.c.blue); dot(g, A.X(x0), A.Y(Hp(x0)), 3.5, g.c.acc);
  T(g, 'map', A.X(0.04), A.Y(Hm(0.04)) - 6, { col: g.c.blue, w: 600 }); T(g, 'pose', A.X(0.24), A.Y(Hp(0.24)) - 8, { col: g.c.acc, w: 600 }); T(g, 'weighted sum', A.X(0.99), A.Y(Hm(0.86) * 0.6 + Hp(0.86) * 0.6) + 14, { col: g.c.ink, al: 'right' });
  T(g, 'exploration time →', g.W - 12, g.H - 6, { al: 'right' });
});

H.mini('coordUtility', 'Coordinated frontier allocation', 'Burgard’s greedy coordination: pick the robot–target pair with the highest utility minus β × travel cost, lower the utility of targets within sensor range of the chosen one (they would be seen anyway; dashed circle), then repeat for the next robot. The robots fan out.', (g, t, st) => {
  const R = [[0.12, 0.25], [0.12, 0.5], [0.12, 0.75]], F = [[0.8, 0.16], [1.05, 0.34], [0.95, 0.82], [1.72, 0.14], [1.82, 0.6], [1.42, 0.86]], rng = 0.5, beta = 0.35, cols = ['acc', 'blue', 'teal'];
  if (!st.steps) {
    const U = F.map(() => 1), free = [0, 1, 2], steps = [];
    while (free.length) { let bi = -1, bj = -1, bs = -1e9; for (const i of free) F.forEach((f, j) => { const s = U[j] - beta * hypot(f[0] - R[i][0], f[1] - R[i][1]); if (s > bs) { bs = s; bi = i; bj = j; } }); steps.push({ i: bi, j: bj, U: U.slice() }); free.splice(free.indexOf(bi), 1); F.forEach((f, j) => { const d = hypot(f[0] - F[bj][0], f[1] - F[bj][1]); if (d < rng) U[j] -= 1 - d / rng; }); }
    st.steps = steps; st.Uend = U;
  }
  const sc = min((g.W - 24) / 2, g.H - 30), ox = (g.W - 2 * sc) / 2, oy = 8 + (g.H - 30 - sc) / 2, X = x => ox + x * sc, Y = y => oy + y * sc, k = floor((t % 6.4) / 1.6), c = g.ctx, shown = st.steps.slice(0, min(k, 3)), U = k >= 3 ? st.Uend : st.steps[k].U, taken = new Map(shown.map(s => [s.j, s.i]));
  for (const s of shown) { const f = F[s.j]; c.save(); c.setLineDash([3, 3]); ring(g, X(f[0]), Y(f[1]), rng * sc, g.c.a('mut', 0.4), 1); c.restore(); }
  F.forEach((f, j) => { if (taken.has(j)) { ring(g, X(f[0]), Y(f[1]), 7, g.c[cols[taken.get(j)]], 2.4); return; } const u = max(0, U[j]); dot(g, X(f[0]), Y(f[1]), 2.5 + 4.5 * u, g.c.a('gold', 0.35 + 0.6 * u)); T(g, u.toFixed(2), X(f[0]) + 9, Y(f[1]) + 4, { col: g.c.mut, sz: 11.5 }); });
  for (const s of shown) H.arrow(g, X(R[s.i][0]), Y(R[s.i][1]), X(F[s.j][0]) - 7 * Math.sign(F[s.j][0] - R[s.i][0]), Y(F[s.j][1]), g.c[cols[s.i]], 1.8, 7);
  R.forEach((r, i) => { dot(g, X(r[0]), Y(r[1]), 6, g.c[cols[i]]); T(g, 'R' + (i + 1), X(r[0]) - 10, Y(r[1]) + 4, { al: 'right', col: g.c[cols[i]], w: 650 }); });
  T(g, k === 0 ? 'every target starts with utility 1' : k <= 3 && k > 0 && shown.length ? `R${shown[shown.length - 1].i + 1} assigned; utilities nearby lowered` : '', g.W / 2, g.H - 6, { al: 'center', col: g.c.ink, w: 600 });
});

H.mini('assignment', 'Greedy against optimal assignment', 'Travel costs from three robots to four targets. Taking the cheapest pair first (greedy, orange) locks in a poor match: 2 + 6 + 7 = 15. The Hungarian method finds the best one-to-one assignment (teal): 3 + 3 + 6 = 12.', (g, t) => {
  const M = [[2, 3, 9, 8], [3, 9, 7, 9], [4, 8, 9, 6]], greedy = [[0, 0], [2, 3], [1, 2]], opt = [[0, 1], [1, 0], [2, 3]], showOpt = (t % 6) >= 3;
  const cs = min((g.W - 90) / 4, (g.H - 46) / 3), ox = (g.W - cs * 4) / 2 + 18, oy = 22, c = g.ctx, pk = showOpt ? opt : greedy, nshow = showOpt ? 3 : min(3, floor((t % 3) / 0.75) + 1);
  for (let j = 0; j < 4; j++) T(g, 'T' + (j + 1), ox + (j + 0.5) * cs, oy - 6, { al: 'center', col: g.c.ink, w: 600 });
  for (let i = 0; i < 3; i++) {
    T(g, 'R' + (i + 1), ox - 10, oy + (i + 0.5) * cs + 4, { al: 'right', col: g.c.ink, w: 600 });
    for (let j = 0; j < 4; j++) {
      const x = ox + j * cs, y = oy + i * cs, on = pk.slice(0, nshow).some(([a, b]) => a === i && b === j);
      c.fillStyle = on ? g.c.a(showOpt ? 'teal' : 'acc', 0.25) : g.c.a('mut', 0.07); c.fillRect(x + 1, y + 1, cs - 2, cs - 2);
      if (on) { c.strokeStyle = showOpt ? g.c.teal : g.c.acc; c.lineWidth = 2.2; c.strokeRect(x + 2, y + 2, cs - 4, cs - 4); }
      T(g, String(M[i][j]), x + cs / 2, y + cs / 2 + 5, { al: 'center', sz: 14, col: g.c.ink, w: on ? 700 : 500 });
    }
  }
  const sum = pk.slice(0, nshow).reduce((a, [i, j]) => a + M[i][j], 0);
  T(g, showOpt ? `Hungarian (optimal): total ${sum}` : `greedy, cheapest pair first: total ${sum}${nshow === 3 ? '' : ' …'}`, g.W / 2, g.H - 6, { al: 'center', col: showOpt ? g.c.teal : g.c.acc, w: 650 });
});

/* ---------------- methods ---------------- */
const RNG = { k: 'range', l: 'Sensor range', min: 1, max: 5, st: 0.25, v: 2.5, u: ' m', r: 1 };

H.def('L', {
  id: 'frontier', n: 'Frontier-based exploration', aka: 'Yamauchi frontiers, explore_lite',
  s: 'Drive to the boundary between known free space and unknown space, look around, update the map and repeat until no reachable frontier is left. It is the simplest exploration strategy and still the most widely used.',
  th: `<p>Brian Yamauchi (1997) defined a <em>frontier</em> as the boundary between open space that the robot has already mapped and space it has not seen yet. In an occupancy grid, a frontier cell is a known free cell with at least one unknown neighbour. Adjacent frontier cells are grouped into regions, and regions smaller than a minimum size are dropped as noise. The robot plans a path to a frontier, maps what it sees on the way and on arrival, and then recomputes the frontiers. When no reachable frontier is left, the reachable space has been explored.</p>
<p>Yamauchi’s robot went to the nearest frontier. ROS’s <code>explore_lite</code> (from the m-explore package) scores each frontier by a weighted sum of its distance, its size and the turn needed to face it, and replans at a fixed rate. Two practical problems come up again and again. A frontier may be unreachable, or impossible to clear (for example, a gap at the end of a wall that the sensor never sees head-on), so planners blacklist goals that show no progress within a timeout. And the robot can dither between two frontiers whose scores are close. Searching the whole grid for frontiers gets slow on large maps; Keidar and Kaminka’s wavefront frontier detector (WFD) only searches space the robot has already mapped.</p>
<p><strong>In this demo</strong> the robot knows its true pose and carries a 360° lidar (180 beams every 0.4 s) that updates a 10 cm log-odds grid. Path costs come from Dijkstra over known free cells, with an extra cost near walls. The goal for a frontier is the reachable cell nearest the middle of its cluster. A goal the robot reaches without clearing its frontier, or one that shows no progress for 15 s, is blacklisted (red cross). Each change of a slider restarts the same maze, and the dashed curve keeps the previous run for comparison.</p>`,
  st: ['Insert the latest scan into the occupancy grid.', 'Mark frontier cells: known free cells with an unknown 4-neighbour.', 'Group them into 8-connected clusters and drop clusters below the minimum size or near blacklisted goals.', 'Compute path costs from the robot (Dijkstra or a wavefront) and score each cluster, for example by distance minus a weight times its size.', 'Plan a path to the best cluster and follow it, replanning at a fixed rate or on arrival.', 'Blacklist goals that make no progress; stop when no reachable frontier remains.'],
  mx: [['Frontier cell', '\\mathcal F = \\{\\, c : P(m_c) < p_{\\text{free}},\\ \\exists\\, c^{\\prime} \\in \\mathcal N_4(c) \\text{ unknown} \\,\\}'], ['Log-odds map update', 'l_t(c) = l_{t-1}(c) + \\log\\frac{p(m_c \\mid z_t)}{1 - p(m_c \\mid z_t)} - l_0'], ['Frontier score (explore_lite form)', 'J(f) = \\alpha\\, d(f) + \\omega\\, \\lvert \\Delta\\theta(f) \\rvert - \\gamma\\, \\lvert f \\rvert'], ['Goal', 'f^{\\ast} = \\arg\\min_{f \\notin \\mathcal B} J(f)'], ['Stopping rule', '\\mathcal F_{\\text{reachable}} \\setminus \\mathcal B = \\varnothing']],
  pr: [Object.assign({ fx: 'Shorter range reveals less per scan, so the robot needs more stops. A longer range sees farther, but its glancing views of distant walls leave small gaps that still need a visit.' }, RNG),
    { k: 'minf', l: 'Minimum frontier size', min: 0.1, max: 1.5, st: 0.1, v: 0.5, u: ' m', r: 1, fx: 'Smaller clusters are ignored. Small values chase every crumb of unknown along the walls; above about 1 m, the frontier across a 1 m corridor is ignored and exploration stops early.' },
    { k: 'gw', l: 'Frontier size weight', min: 0, max: 5, st: 0.25, v: 0, r: 1, fx: 'Score = path length − weight × frontier length. 0 is the nearest frontier. Larger values head for big openings first. In these mazes the total time barely changes, because the robot must visit every corridor anyway.' },
    { k: 'rate', l: 'Replanning rate', min: 0.2, max: 5, log: 1, v: 1, u: ' Hz', r: 1, fx: 'Slow replanning keeps driving towards frontiers that have already been seen. Very fast replanning makes the robot switch goals more often.' }],
  lib: [['planner_frequency (explore_lite)', 'How often frontiers are recomputed and a goal is chosen. Too low wastes time on stale goals; too high adds goal switching.'], ['progress_timeout', 'Seconds without getting closer before the goal is abandoned and blacklisted.'], ['potential_scale', 'Weight of the distance to a frontier in its cost.'], ['gain_scale', 'Weight of the frontier’s size; larger values prefer big openings over close ones.'], ['orientation_scale', 'Weight of the turn needed to face the frontier.'], ['min_frontier_size', 'Smallest frontier, in metres, that counts as a goal.'], ['inflation_radius (costmap)', 'Clearance kept from obstacles. Larger values make narrow doorways unreachable, so their frontiers are never visited.']],
  e: 'explore', o: { mode: 'frontier' }, seed: 3, mi: ['frontierCells', 'wavefront'],
});

H.def('L', {
  id: 'nbv', n: 'Next-best-view and information gain', aka: 'NBV, receding-horizon NBV planner',
  s: 'Sample candidate viewpoints, estimate how much unknown space each one would reveal, discount that by the cost of getting there, and go to the best. Replanning as the map grows turns this into a receding-horizon planner.',
  th: `<p>The next-best-view (NBV) problem started in object modelling, where Connolly (1985) chose the next camera pose that would see the most unseen surface. For mobile robots, González-Baños and Latombe (2002) sampled candidate positions in known free space, scored each by the unknown area it would see, and traded that against travel. The key quantity is the <em>information gain</em> of a view: the amount of unknown space inside its sensor footprint, found by ray casting through the current map. Unknown cells are treated as see-through, so the gain is optimistic.</p>
<p>Bircher and colleagues’ receding-horizon NBV planner (NBVP, 2016) grows a random tree (RRT) of viewpoints in known free space, adds up the gain along each branch with an exponential discount on distance, executes only the first edge of the best branch and then replans. That made NBV practical for 3D drone exploration. Later systems mix the two families: AEP (Selin and colleagues, 2019) uses NBVP locally and frontiers to choose far-away goals, and TARE (Cao and colleagues, 2021) plans a detailed local path and a coarse global tour. Ray casting for the gain is usually the most expensive part.</p>
<p><strong>In this demo</strong> the candidates are the reachable cells next to each frontier plus a number of random reachable cells. Each candidate’s gain is the unknown area that 64 rays would see within the sensor range, and its utility is the gain times e<sup>−λL</sup> for a path length L. The robot replans once a second and stops when no candidate would reveal at least 0.25 m². In a maze the views next to frontiers are usually already the useful ones, so extra random candidates mostly add planning time.</p>`,
  st: ['Sample candidate viewpoints in known free space (random, from a tree, or next to frontiers).', 'For each, cast rays through the map and add up the unknown cells they would see before hitting a known obstacle.', 'Compute the path cost to each candidate.', 'Score each by its gain discounted by its cost and pick the best.', 'Execute part of the path (receding horizon), update the map and repeat.', 'Stop when the best gain falls below a threshold.'],
  mx: [['Information gain of a view', 'G(v) = \\sum_{c \\in \\operatorname{Vis}(v)} \\mathbb 1\\big[c \\text{ unknown}\\big]\\, \\Delta A'], ['Utility with distance discount', 'U(v) = G(v)\\, e^{-\\lambda L(v)}'], ['NBVP branch gain', '\\operatorname{Gain}(n_k) = \\operatorname{Gain}(n_{k-1}) + G(\\xi_k)\\, e^{-\\lambda\\, c(\\sigma_{k-1}^{k})}'], ['Best view', 'v^{\\ast} = \\arg\\max_{v \\in \\mathcal C} U(v)'], ['Map entropy (gain as entropy drop)', 'H(m) = -\\sum_c \\big[p_c \\log p_c + (1 - p_c)\\log(1 - p_c)\\big]']],
  pr: [{ k: 'lambda', l: 'Distance penalty λ', min: 0, max: 2, st: 0.01, v: 0.25, u: ' /m', r: 1, fx: '0 chases the biggest gain anywhere, so the robot zig-zags across the maze and takes about three times as long. Around 0.25 works well; large values grab whatever is nearest.' },
    { k: 'ncand', l: 'Random candidates', min: 0, max: 80, st: 5, v: 30, r: 1, fx: 'Extra random viewpoints on top of those next to frontiers. More candidates cost planning time (see the readout); in mazes they rarely find a better view.' },
    Object.assign({ fx: 'Longer range raises every candidate’s gain and lets the robot see more from each stop.' }, RNG),
    { k: 'rate', l: 'Replanning rate', min: 0.2, max: 5, log: 1, v: 1, u: ' Hz', r: 1, fx: 'How often candidates are re-scored. Slow replanning commits to views whose gain has already been collected on the way.' }],
  lib: [['Gain weights for unknown, free and occupied voxels (NBVP)', 'How much each voxel class in the sensor footprint counts towards a view’s gain; only unknown voxels usually count.'], ['Degressive coefficient (NBVP)', 'The λ in the exponential distance discount.'], ['Tree extension range and iterations (NBVP)', 'How far each RRT edge reaches and how many nodes are sampled before choosing; more iterations find better views but take longer.'], ['Gain range and sensor field of view', 'Maximum distance and angles used for ray casting; larger values raise the cost of each gain evaluation.'], ['Zero-gain threshold', 'Below this best gain, the planner declares the space explored.'], ['Map resolution (OctoMap or Voxblox)', 'Finer voxels make gain estimates more precise and ray casting slower.']],
  e: 'explore', o: { mode: 'nbv' }, seed: 5, mi: ['infoGain', 'gainCost'],
});

H.def('L', {
  id: 'activeslam', n: 'Active SLAM', aka: 'Uncertainty-aware exploration, active loop closing',
  s: 'Exploration that also watches the robot’s own uncertainty. When the pose estimate gets too uncertain, the robot returns to a well-mapped place to close a loop before carrying on, trading exploration speed for a more accurate map.',
  th: `<p>Frontier and next-best-view methods assume the robot knows where it is. In SLAM it does not: odometry drift makes the pose uncertainty grow while the robot explores new ground, and only loop closures (recognising a place seen before) bring it back down. Active SLAM chooses actions that reduce both the map’s and the robot’s uncertainty. Feder, Leonard and Smith (1999) chose motions that maximised information about the robot and landmarks. Bourgault and colleagues (2002) combined map information gain with a penalty on pose uncertainty. Stachniss, Hähnel and Burgard (2004) added <em>active loop closing</em>: when the uncertainty is high and a known place is close, the robot detours there to close the loop. Stachniss, Grisetti and Burgard (2005) then scored actions by the expected entropy reduction of the whole particle filter.</p>
<p>How to measure uncertainty matters. A-optimality (trace of the covariance), D-optimality (its determinant) and E-optimality (its largest eigenvalue) rank actions differently; Carrillo, Reid and Castellanos (2012) argued for D-optimality. A survey by Placed and colleagues (2023) covers the modern view, which connects active SLAM to belief-space planning. The core trade-off stays the same: every detour to close a loop is time not spent exploring, and loops left too long may no longer be recognised, because the drifted estimate puts the scan matcher’s search window in the wrong place.</p>
<p><strong>In this demo</strong> the robot’s odometry is noisy, and an EKF tracks its covariance (ellipse). A keyframe with its scan is stored every 0.4 s. A loop closes when the robot is within 1 m of an older keyframe that it can see, whose uncertainty is less than half its own, and when its estimate relative to that keyframe is within the matcher’s 30 cm window. The correction is spread linearly back along the loop and the map is redrawn. With the active policy, once σ exceeds the threshold, the robot heads for the nearest well-localised keyframe within the detour limit. To keep the demo robust, the robot plans on the true map, so drift shows in the estimate and its map but never gets the robot lost. Across test mazes, revisiting cut the average map error by a little over a tenth and took about half again as long; results vary from maze to maze, and a strict threshold makes the robot shuttle back and forth.</p>`,
  st: ['Propagate the pose estimate and its covariance with odometry.', 'Store keyframes with their scans; try to match the current scan against older keyframes nearby.', 'On a match, correct the pose and spread the correction back along the loop; rebuild the map.', 'Score the next action: new space (map information) against expected pose uncertainty.', 'If uncertainty exceeds the threshold and a known place is within the detour budget, go there to close a loop.', 'Otherwise continue exploring (for example, the next frontier).'],
  mx: [['Covariance prediction (EKF)', '\\Sigma_t = F_t\\, \\Sigma_{t-1} F_t^{\\top} + V_t\\, M_t\\, V_t^{\\top}'], ['Entropy of a Gaussian pose', 'H(\\mathbf x) = \\tfrac12 \\log\\big((2\\pi e)^n \\det \\Sigma\\big)'], ['Optimality criteria', '\\text{A: } \\operatorname{tr}\\Sigma \\qquad \\text{D: } (\\det \\Sigma)^{1/n} \\qquad \\text{E: } \\lambda_{\\max}(\\Sigma)'], ['Expected information gain of an action', 'I(a) = H(\\mathbf x, m) - \\mathbb E_{z \\mid a}\\big[H(\\mathbf x, m \\mid z, a)\\big]'], ['Loop-closing trigger (this demo)', '\\sigma = \\sqrt{\\lambda_{\\max}(\\Sigma_{xy})} > \\sigma_{\\max} \\ \\Rightarrow\\ \\text{go to } k^{\\ast} = \\arg\\min_{k:\\ \\sigma_k < \\sigma/2,\\ L_k \\le L_{\\max}} L_k']],
  pr: [{ k: 'policy', l: 'Policy', t: 'sel', v: 'active', r: 1, opts: [['active', 'Revisit when uncertain (active loop closing)'], ['none', 'Explore only (frontiers)']], fx: 'Explore only still closes loops when it happens to pass an old place; revisiting makes it happen before the drift gets too large.' },
    { k: 'sthr', l: 'Uncertainty threshold σ', min: 0.05, max: 0.5, st: 0.01, v: 0.2, u: ' m', r: 1, fx: 'Above this the robot goes back to close a loop. Low values keep the map tight but can trap the robot shuttling near the start; high values rarely trigger.' },
    { k: 'detour', l: 'Detour limit', min: 1, max: 20, st: 1, v: 8, u: ' m', r: 1, fx: 'Longest path the robot will take to reach a well-known place. Long detours cost time and may arrive with too much drift to match.' },
    { k: 'an', l: 'Odometry noise', min: 0.25, max: 4, log: 1, v: 1, u: '×', r: 1, fx: 'Scales the wheel odometry noise. With more noise the error grows faster and loop closing matters more.' }],
  lib: [['do_loop_closing (slam_toolbox)', 'Turns loop closure search on or off.'], ['loop_search_maximum_distance', 'How far from the current estimate to look for loop candidates: the search window that drift must stay within.'], ['loop_match_minimum_chain_size', 'Number of consecutive scans that must match before a loop is accepted; higher rejects more false loops.'], ['loop_match_minimum_response_coarse / _fine', 'Scan-matcher score needed to accept a loop at each stage.'], ['constraint_builder.min_score, max_constraint_distance (Cartographer)', 'The same trade-off in Cartographer: how good and how far a loop match may be.'], ['Uncertainty threshold and utility weights (active SLAM planners)', 'There is no standard package; research planners expose the σ (or entropy) threshold and the weight between map gain and pose uncertainty.']],
  e: 'explore', o: { mode: 'active' }, seed: 1, mi: ['loopUncertainty', 'entropyTerms'],
});

H.def('L', {
  id: 'multiexplore', n: 'Multi-robot exploration', aka: 'Coordinated frontier allocation',
  s: 'Several robots share one map and split the frontiers between them, so they spread out instead of exploring the same corridors. Coordination cuts exploration time a lot, with diminishing returns as more robots are added.',
  th: `<p>With several robots and a shared map, the question is who goes where. If each robot simply heads for its own nearest frontier (Yamauchi, 1998), robots that start together tend to follow each other. Burgard, Moors, Stachniss and Schneider (2005) assign targets one robot at a time: choose the robot–target pair with the highest utility minus a weighted travel cost, then lower the utility of other targets that the chosen robot will probably see on its way, because they lie within its sensor range. The next robot is therefore drawn elsewhere. Simmons and colleagues (2000) let robots bid on targets and a central planner assign them; Zlot and colleagues (2002) ran the exploration as a market in which robots trade tasks through auctions.</p>
<p>Assigning targets greedily can be suboptimal. When utilities are ignored and only costs matter, the best one-to-one assignment is a linear assignment problem that the Hungarian method (Kuhn, 1955) solves exactly in polynomial time. Real teams must also merge their maps (see map merging in category J), cope with limited radio range and avoid each other in narrow passages. In ROS, m-explore pairs <code>explore_lite</code> on each robot with <code>multirobot_map_merge</code>.</p>
<p><strong>In this demo</strong> all robots start in the same cell, share one map over a perfect link and can pass through each other. Every robot replans together whenever one reaches its goal, or once a second. With coordination off, each robot goes to its own nearest frontier. Across test mazes, three coordinated robots finished in about 30% less time than three uncoordinated ones and drove about 30% less in total.</p>`,
  st: ['Merge all robots’ scans into one shared map and find the frontiers.', 'Compute each robot’s path cost to each frontier.', 'Set every frontier’s utility to 1.', 'Pick the robot–frontier pair with the highest utility minus β × cost and assign it.', 'Lower the utility of frontiers within sensor range of the assigned one; repeat until every robot has a target.', 'Drive, scan, and reassign when a robot arrives or at the next replanning tick.'],
  mx: [['Greedy pair (Burgard et al.)', '(i, t) = \\arg\\max_{(i^{\\prime}, t^{\\prime})}\\ U_{t^{\\prime}} - \\beta\\, V^{i^{\\prime}}_{t^{\\prime}}'], ['Utility discount near assigned targets', 'U_{t^{\\prime}} \\leftarrow U_{t^{\\prime}} - P\\big(\\lVert t - t^{\\prime} \\rVert\\big),\\qquad P(d) = \\begin{cases} 1 - d/r & d < r \\\\ 0 & \\text{otherwise} \\end{cases}'], ['Optimal assignment (Hungarian method)', '\\min_{x} \\sum_{i,j} c_{ij}\\, x_{ij} \\quad \\text{s.t.} \\ \\sum_j x_{ij} = 1,\\ \\sum_i x_{ij} \\le 1,\\ x_{ij} \\in \\{0, 1\\}'], ['Speed-up from n robots', 'S(n) = T_1 / T_n']],
  pr: [{ k: 'nr', l: 'Robots', min: 2, max: 5, st: 1, v: 3, r: 1, fx: 'More robots finish sooner, but each extra robot helps less; in these mazes five coordinated robots were only about 10% faster than three.' },
    { k: 'coord', l: 'Coordination', t: 'sel', v: 'burgard', r: 1, opts: [['burgard', 'Utility discount (Burgard et al.)'], ['none', 'Each robot to its nearest frontier']], fx: 'Without coordination robots that start together chase the same frontiers. Compare the time to 90% and the mean distance between robots.' },
    { k: 'beta', l: 'Cost weight β', min: 0.01, max: 3, log: 1, v: 0.1, u: ' /m', r: 1, fx: 'How much travel cost counts against utility. At high values cost dominates, robots go to their nearest frontiers and start to bunch up again.' },
    Object.assign({ fx: 'Also the radius of the utility discount: a longer range pushes the robots’ targets further apart.' }, RNG)],
  lib: [['merging_rate, discovery_rate (multirobot_map_merge)', 'How often maps are merged and new robots discovered.'], ['estimation_rate, estimation_confidence', 'How often the transforms between unknown start poses are re-estimated, and how confident a match must be.'], ['known_init_poses', 'Use known start poses instead of matching maps.'], ['robot_map_topic, robot_namespace', 'Which topics are treated as robot maps to merge.'], ['explore_lite parameters on each robot', 'Each robot runs its own frontier explorer; without coordination they can pick the same frontier.'], ['Communication range (research planners)', 'Coordinated methods assume robots can talk; limited range forces rendezvous or local auctions.']],
  e: 'explore', o: { mode: 'multi' }, seed: 5, mi: ['coordUtility', 'assignment'],
});
})();
