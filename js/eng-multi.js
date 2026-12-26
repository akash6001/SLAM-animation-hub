/* eng-multi.js: multi-robot and collaborative SLAM (map merging, CCM-SLAM, Kimera-Multi, Swarm-SLAM) */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, exp, log, PI, hypot } = Math, TAU = 2 * PI, D = PI / 180;
const COLS = ['acc', 'blue', 'teal', 'plum', 'gold', 'red', 'ink', 'mut'];
class PG2 extends H.PG { rw(e, e2) { if (e.rob === 'gm') { const c2 = (e.k || 3) ** 2 * (e.mu || 1); return [c2 * e2 / (c2 + e2), (c2 / (c2 + e2)) ** 2]; } return super.rw(e, e2); } }
const KEEP = 420; // newest keyframes (all robots together) that the optimiser still moves; older ones are settled and stay fixed, so a long run costs the same per step
const inv = p => { const c = cos(p.th), s = sin(p.th); return { x: -c * p.x - s * p.y, y: s * p.x - c * p.y, th: -p.th }; };

H.eng('multi', {
  world: true, sb: false,
  P: { cols: 9, rows: 6, braid: 0.4, mode: 'kmulti', nr: 5, how: 'pr', verify: true, range: 3, out: 0.25, rob: 'gnc', rounds: 2, bw: 100, kb: 25, budget: 2, sel: 'spectral', an: 1, speed: 0.6 },
  N(p) { return p.mode === 'merge' ? 2 : p.mode === 'swarm' ? p.nr : 3; },
  init(e) {
    const p = e.p, w = e.w, n = this.N(p), cells = [w.cell(w.w * 0.1, w.h * 0.15)];
    while (cells.length < n) { let best = -1, bc = 0; for (let c = 0; c < w.C * w.R; c++) { const q = w.ctr(c), d = min(...cells.map(k => { const z = w.ctr(k); return hypot(q.x - z.x, q.y - z.y); })); if (d > best) { best = d; bc = c; } } cells.push(bc); }
    e.G = new PG2(); e.G.fix = new Set(); e.R = []; e.cand = []; e.edges = []; e.tp = 0; e.fp = 0; e.err = H.err(); e.cost = H.series(); e.merged = H.series(); e.lastOpt = -99; e.dirty = false; e.msgs = 0; e.ver = 0; e.lat = H.series(); e.q = H.series(); e.contact = new Set(); e.server = p.mode === 'ccm'; e.kfOf = new Map(); e.pend = {}; e.nmerge = 0; e.seen = new Set();
    for (let i = 0; i < n; i++) { const sim = new H.Sim(w, e.seed * 13 + i * 101, { speed: p.speed, start: cells[i] }); const r = { i, sim, odo: i === 0 ? { ...sim.p } : { x: 0, y: 0, th: 0 }, kf: [], v: [], comp: i, col: COLS[i % COLS.length], queue: [], sent: 0, sync: {} }; e.R.push(r); this.keyframe(e, r); }
  },
  scanPts(e, P) { const sc = e.R[0].sim.scan(P, 24, TAU, 3, 0.01), o = []; for (let i = 0; i < 24; i++) if (sc.z[i] < 3) o.push([sc.z[i] * cos(sc.a[i]), sc.z[i] * sin(sc.a[i])]); return o; },
  keyframe(e, r) { const kf = { r: r.i, Pt: { ...r.sim.p }, odo: { ...r.odo }, pts: this.scanPts(e, r.sim.p), t: e.t, vid: -1, k: r.kf.length }; r.kf.push(kf); if (e.server) r.queue.push({ kf, left: e.p.kb }); else this.addVertex(e, r, kf); return kf; },
  addVertex(e, r, kf) { // put a keyframe into the pose graph (in its robot's component frame) with an odometry edge to the previous one
    const G = e.G, prev = r.v.length ? G.p[r.v.at(-1)] : null, pk = r.v.length ? e.kfOf.get(r.v.at(-1)) : null;
    const pose = prev ? H.oplus(prev, H.rel(pk.odo, kf.odo)) : (r.i === 0 ? { ...kf.odo } : { x: 0, y: 0, th: 0 });
    kf.vid = G.add(pose); e.kfOf.set(kf.vid, kf); if (!r.v.length) G.fix.add(kf.vid);
    if (prev) { const k = sqrt(e.p.an), z = H.rel(pk.odo, kf.odo); G.edge(r.v.at(-1), kf.vid, z, [1 / (0.014 * k), 1 / (0.005 * k), 1 / (0.016 * k)]); } // odometry noise over one keyframe gap: 1.4 cm along, 0.5 cm across, 0.9 degrees
    r.v.push(kf.vid); this.detectIntra(e, r, kf);
  },
  comp(e, i) { return e.R[i].comp; },
  // simulated place recognition between keyframe a and the keyframes in list B
  detect(e, a, B, pdet, pout, maxN = 3) {
    const out = [], r = e.r, w = e.w; let n = 0;
    for (const b of B) { if (n >= maxN) break; const d = hypot(a.Pt.x - b.Pt.x, a.Pt.y - b.Pt.y); if (d > 0.45 || !w.sees(a.Pt.x, a.Pt.y, b.Pt.x, b.Pt.y, 0.05) || r() > pdet) continue; n++;
      let bb = b, bad = false; if (r() < pout) { const far = new Map(); for (const q of B) if (hypot(q.Pt.x - a.Pt.x, q.Pt.y - a.Pt.y) > 2) far.set(floor(q.Pt.x / 0.6) + ',' + floor(q.Pt.y / 0.6), q); if (far.size) { bb = [...far.values()][r.int(far.size)]; bad = true; } } // perceptual aliasing: matched to a random other place
      const z = H.rel(a.Pt, b.Pt); out.push({ a, b: bb, z: { x: z.x + r.n(0.03), y: z.y + r.n(0.03), th: H.wrap(z.th + r.n(1.5 * D)) }, bad }); }
    return out;
  },
  detectIntra(e, r, kf) { if (e.r() > 0.5) return; const old = r.kf.filter(q => q.vid >= 0 && q.k < kf.k - 30); for (const c of this.detect(e, kf, old, 0.3, e.p.out / 3, 1)) this.addLoop(e, c); },
  addLoop(e, c) { // an accepted loop closure (intra- or inter-robot)
    if (this.known(e, c)) return;
    const G = e.G, p = e.p, ed = G.edge(c.a.vid, c.b.vid, c.z, [1 / 0.05, 1 / 0.05, 1 / (2 * D)], { lc: true, bad: c.bad, inter: c.a.r !== c.b.r });
    if (p.rob === 'cauchy') { ed.rob = 'cauchy'; ed.k = 3; } if (p.rob === 'gnc') { ed.rob = 'gm'; ed.k = 3; ed.mu = 64; } e.edges.push(ed); c.bad ? e.fp++ : e.tp++; e.dirty = true;
  },
  known(e, c) { // skip a loop closure that repeats one between neighbouring keyframes: it adds cost but almost no information
    const [a, b] = c.a.vid < c.b.vid ? [c.a, c.b] : [c.b, c.a], S = e.seen, K = (x, y) => a.r + ':' + b.r + ':' + x + ':' + y, i = floor(a.k / 3), j = floor(b.k / 3);
    if (S.has(K(i, j))) return true; S.add(K(i, j)); return false;
  },
  tryMerge(e, cands) { // merge two maps once enough loop closures agree on the transform between them
    const p = e.p, G = e.G; for (const c of cands) {
      const ra = e.R[c.a.r], rb = e.R[c.b.r]; if (ra.comp === rb.comp) { this.addLoop(e, c); continue; }
      const T = H.oplus(H.oplus(G.p[c.a.vid], c.z), inv(G.p[c.b.vid])), lo = min(ra.comp, rb.comp), hi = max(ra.comp, rb.comp); c.Tn = ra.comp === lo ? T : inv(T); // maps frame of map hi into map lo
      const key = lo + ':' + hi, pend = (e.pend[key] = e.pend[key] || []), side = (q, k) => (e.R[q.a.r].comp === k ? q.a : q.b), apart = (u, v) => hypot(G.p[u.vid].x - G.p[v.vid].x, G.p[u.vid].y - G.p[v.vid].y) > 1;
      // a second match from a different place on both maps must imply the same transform (a revisit that repeats the same wrong match does not count)
      const agree = q => apart(side(q, lo), side(c, lo)) && apart(side(q, hi), side(c, hi)) && hypot(q.Tn.x - c.Tn.x, q.Tn.y - c.Tn.y) < 0.15 && abs(H.wrap(q.Tn.th - c.Tn.th)) < 4 * D;
      const ok = !p.verify || pend.some(agree); pend.push(c); if (!ok) continue;
      for (const r of e.R) if (r.comp === hi) { for (const vid of r.v) G.p[vid] = H.oplus(c.Tn, G.p[vid]); r.comp = lo; }
      for (const q of pend) if (q !== c && (!p.verify || agree(q))) this.addLoop(e, q); this.addLoop(e, c); for (const k in e.pend) if (k.split(':').includes(String(hi))) e.pend[k] = []; e.pend[key] = []; e.nmerge++;
    }
  },
  optimise(e) { // incremental robust optimisation: each new loop closure enters with a wide kernel (nearly least squares) that narrows step by step (graduated non-convexity)
    const p = e.p, G = e.G; let ann = false; for (const l of e.edges) if (l.mu > 1) { l.mu = max(1, l.mu / 4); ann = true; }
    // the graph keeps growing, so a full solve every tick gets slower over time: past 300 poses, solve every few ticks instead
    const every = max(1, floor(G.p.length / 300)); if (e.t % every) return;
    if (!e.dirty && !ann && e.t % 5) return; e.dirty = false;
    G.fix = new Set(); for (const r of e.R) if (r.v.length && r.comp === r.i) { G.fix.add(r.v[0]); } for (const r of e.R) for (let a = 0; a < r.v.length - floor(KEEP / e.R.length); a++) G.fix.add(r.v[a]); // each map's anchor stays fixed: robot 1's first keyframe for the shared map
    if (p.mode === 'kmulti') { // distributed: one robot at a time updates its own poses with the others' held fixed (block Gauss-Seidel)
      const base = new Set(G.fix); for (let k = 0; k < p.rounds; k++) { const r = e.R[e.rr = ((e.rr ?? -1) + 1) % e.R.length]; G.fix = new Set(base); for (const q of e.R) if (q !== r) for (const v of q.v) G.fix.add(v); G.step(); e.msgs += 2; } G.fix = base; }
    else G.step();
    for (const l of e.edges) { const r = G.res(l); l.wgt = G.rw(l, r[0] ** 2 + r[1] ** 2 + r[2] ** 2)[1]; } if (e.t % 5 === 0) e.cost.push(G.chi2());
  },
  step(e) {
    const p = e.p, w = e.w, G = e.G;
    for (const r of e.R) { const u = r.sim.step(), o = r.sim.odo(u, [0.01, 0.001, 0.004, 0.004].map(x => x * p.an)); r.odo = H.motion(r.odo, o.v, o.w, o.dt); if (e.t % 5 === 4) this.keyframe(e, r); }
    if (e.server) this.uplink(e); else this.share(e);
    this.optimise(e);
    // error over robots in robot 0's component, at their newest keyframe extrapolated by odometry
    let s = 0, n = 0; for (const r of e.R) { if (r.comp !== e.R[0].comp) continue; const P = this.now(e, r); if (!P) continue; s += hypot(P.x - r.sim.p.x, P.y - r.sim.p.y); n++; } if (n) e.err.push(s / n);
    if (e.t % 5 === 0) e.merged.push(e.R.filter(r => r.comp === e.R[0].comp).length);
  },
  now(e, r) { const vid = r.v.at(-1); if (vid === undefined) return null; const kf = e.kfOf.get(vid); return H.oplus(e.G.p[vid], H.rel(kf.odo, r.odo)); },
  uplink(e) { // CCM-SLAM: agents stream keyframes to the server over a limited link; the server merges and optimises
    const p = e.p; let ql = 0;
    for (const r of e.R) { let budget = p.bw * 0.1; while (budget > 0 && r.queue.length) { const q = r.queue[0], s = min(budget, q.left); q.left -= s; budget -= s; if (q.left <= 1e-9) { r.queue.shift(); this.addVertex(e, r, q.kf); e.lat.push((e.t - q.kf.t) / 10); this.serverDetect(e, r, q.kf); } } ql += r.queue.reduce((a, q) => a + q.left, 0); }
    e.qa = (e.qa || 0) + ql; if (e.t % 5 === 4) { e.q.push(e.qa / 5); e.qa = 0; }
  },
  serverDetect(e, r, kf) { const others = []; for (const q of e.R) if (q !== r) for (const k of q.kf) if (k.vid >= 0) others.push(k); this.tryMerge(e, this.detect(e, kf, others, 0.5, e.p.out, 2)); },
  share(e) { // peer-to-peer exchange (Kimera-Multi, Swarm-SLAM) or a shared link (map merging)
    const p = e.p, R = e.R, w = e.w; e.contact.clear();
    for (let i = 0; i < R.length; i++) for (let j = i + 1; j < R.length; j++) {
      const a = R[i], b = R[j], d = hypot(a.sim.p.x - b.sim.p.x, a.sim.p.y - b.sim.p.y);
      if (p.mode === 'merge') { // shared link: robots exchange keyframes as they are made
        if (p.how === 'rv' && a.comp !== b.comp) { if (d < 1.5 && w.sees(a.sim.p.x, a.sim.p.y, b.sim.p.x, b.sim.p.y, 0.05) && e.t % 5 === 4) { const ka = a.kf.at(-1), kb = b.kf.at(-1), z = H.rel(ka.Pt, kb.Pt); e.contact.add(i + ',' + j); this.tryMerge(e, [{ a: ka, b: kb, z: { x: z.x + e.r.n(0.03), y: z.y + e.r.n(0.03), th: H.wrap(z.th + e.r.n(1.5 * D)) }, bad: false }]); } }
        else if (e.t % 5 === 4) this.tryMerge(e, [...this.detect(e, a.kf.at(-1), b.kf, 0.4, p.out, 1), ...this.detect(e, b.kf.at(-1), a.kf, 0.4, p.out, 1)]);
        continue;
      }
      if (d > p.range) continue; e.contact.add(i + ',' + j); // radio range (walls ignored)
      // exchange descriptors of keyframes not yet shared, find candidate inter-robot loops
      const na = a.sync[j] || 0, nb = b.sync[i] || 0, newA = a.kf.slice(na), newB = b.kf.slice(nb); a.sync[j] = a.kf.length; b.sync[i] = b.kf.length; e.msgs += newA.length + newB.length;
      const cands = []; for (const k of newA) cands.push(...this.detect(e, k, b.kf, 0.35, p.out, 1)); for (const k of newB) cands.push(...this.detect(e, k, a.kf, 0.35, p.out, 1));
      if (p.mode === 'kmulti') this.tryMerge(e, cands);
      else { e.cand.push(...cands); this.verify(e, i, j); }
    }
  },
  verify(e, i, j) { // Swarm-SLAM: only a budget of candidates can be verified (it costs bandwidth); choose which
    if (e.cand.length > 400) e.cand.splice(0, e.cand.length - 400); // unverified candidates pile up over a long run; keep the newest
    const p = e.p, pool = e.cand.filter(c => (c.a.r === i && c.b.r === j) || (c.a.r === j && c.b.r === i)); if (!pool.length) return;
    let pick; if (p.sel === 'greedy') pick = pool.slice(0, p.budget);
    else { // prefer candidates that connect separate maps, then ones far from existing inter-robot loops (spreads constraints, raising algebraic connectivity)
      const inter = []; for (const l of e.edges) if (l.inter) inter.push([e.kfOf.get(l.i).k, e.kfOf.get(l.j).k]);
      const score = c => { const sep = e.R[c.a.r].comp !== e.R[c.b.r].comp ? 1e6 : 0; let dmin = 1e9; for (const [ka, kb] of inter) dmin = min(dmin, abs(ka - c.a.k) + abs(kb - c.b.k), abs(kb - c.a.k) + abs(ka - c.b.k)); return sep + min(dmin, 1e5); };
      pick = pool.map(c => [score(c), c]).sort((x, y) => y[0] - x[0]).slice(0, p.budget).map(x => x[1]); }
    e.cand = e.cand.filter(c => !pick.includes(c)); e.ver += pick.length; e.msgs += pick.length * 10;
    this.tryMerge(e, pick.filter(c => !c.bad || e.r() < 0.5));
  },
  draw(e, g) {
    const p = e.p, { m, s } = H.lay(g, 0.32), w = e.w, v = e.v = H.view(m, -0.3, -0.3, w.w + 0.3, w.h + 0.3), c = g.ctx, G = e.G, c0 = e.R[0].comp;
    H.dMaze(g, v, w, { a: 0.18 });
    if (p.mode !== 'merge' && !e.server) for (const r of e.R) { c.strokeStyle = g.c.a(r.col, 0.12); c.lineWidth = 1; c.beginPath(); c.arc(v.X(r.sim.p.x), v.Y(r.sim.p.y), p.range * v.s, 0, TAU); c.stroke(); }
    for (const k of e.contact) { const [i, j] = k.split(',').map(Number), a = e.R[i].sim.p, b = e.R[j].sim.p; H.mLine(g, v.X(a.x), v.Y(a.y), v.X(b.x), v.Y(b.y), g.c.a('gold', 0.9), 2, [4, 3]); }
    const nkf = e.R.reduce((a, r) => a + r.v.length, 0), kst = max(1, Math.ceil(nkf / 500)); // draw at most about 500 keyframes' points and the newest 400 links between robots
    for (const r of e.R) { if (r.comp !== c0) continue; c.fillStyle = g.c.a(r.col, 0.45); for (let ii = 0; ii < r.v.length; ii += kst) { const vid = r.v[ii]; const P = G.p[vid], kf = e.kfOf.get(vid); for (const q of kf.pts) { const [x, y] = H.tf(P, q[0], q[1]); c.fillRect(v.X(x) - 1, v.Y(y) - 1, 2, 2); } } }
    for (const l of e.edges.filter(q => q.inter).slice(-400)) { const a = G.p[l.i], b = G.p[l.j], ra = e.R[e.kfOf.get(l.i).r], rb = e.R[e.kfOf.get(l.j).r]; if (ra.comp !== c0 || rb.comp !== c0) continue; const wgt = l.wgt ?? 1; H.mLine(g, v.X(a.x), v.Y(a.y), v.X(b.x), v.Y(b.y), l.bad ? g.c.a('red', 0.15 + 0.8 * wgt) : g.c.a('teal', 0.9), l.bad ? 1 + wgt : 2, wgt < 0.5 ? [3, 3] : null); }
    for (const r of e.R) { if (r.comp === c0) H.dPath(g, v, r.v.map(i => G.p[i]), g.c[r.col], 1.6); H.dRobot(g, v, r.sim.p, r.comp === c0 ? g.c.ink : g.c.a('ink', 0.35), 0.12, r.comp === c0 ? {} : { fill: 'transparent' }); const P = r.comp === c0 ? this.now(e, r) : null; if (P) H.dRobot(g, v, P, g.c[r.col], 0.1, { fill: 'transparent', lw: 2.5 }); }
    const rr = H.rows(s, 2); H.plot(g, rr[0], [{ d: e.err.e.d, c: 'acc' }], { title: 'Position error (m)', lo: 0 });
    if (e.server) H.plot(g, rr[1], [{ d: e.q.d, c: 'blue' }], { title: 'Data waiting to upload (kB)', lo: 0 });
    else if (p.mode === 'merge') { const b = H.box(g, rr[1], e.R[1].comp === c0 ? 'Robot 2 merged into robot 1’s map' : 'Robot 2’s own map (not yet merged)'); if (e.R[1].comp !== c0) { const r = e.R[1], pts = []; for (const vid of r.v) { const P = G.p[vid]; for (const q of e.kfOf.get(vid).pts) pts.push(H.tf(P, q[0], q[1])); } if (pts.length) { let x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9; for (const q of pts) { x0 = min(x0, q[0]); x1 = max(x1, q[0]); y0 = min(y0, q[1]); y1 = max(y1, q[1]); } const vv = H.view(b, x0 - 0.3, y0 - 0.3, x1 + 0.3, y1 + 0.3, 4); c.fillStyle = g.c.a(r.col, 0.6); for (const q of pts) c.fillRect(vv.X(q[0]) - 1, vv.Y(q[1]) - 1, 2, 2); H.dPath(g, vv, r.v.map(i => G.p[i]), g.c[r.col], 1.4); } } else H.text(g, `${e.tp + e.fp} loop closures, ${e.fp} wrong`, b.x, b.y + 16, { sz: 13, col: g.c.mut }); }
    else H.plot(g, rr[1], [{ d: e.merged.d, c: 'teal' }], { title: 'Robots in the shared map', lo: 0, hi: e.R.length });
  },
  stats(e) { const p = e.p, c0 = e.R[0].comp, nm = e.R.filter(r => r.comp === c0).length, o = [['Robots merged', `${nm} of ${e.R.length}`], ['Loop closures (wrong)', `${e.tp + e.fp} (${e.fp})`], ['Position error', ((e.err.e.d.at(-1) ?? 0) * 100).toFixed(0) + ' cm']];
    if (e.server) o.push(['Upload latency', (e.lat.d.at(-1) ?? 0).toFixed(1) + ' s']); else if (p.mode === 'swarm') o.push(['Candidates verified', e.ver]); else if (p.mode === 'kmulti') o.push(['Messages', e.msgs.toLocaleString()]);
    const bad = e.edges.filter(l => l.bad), rej = bad.filter(l => (l.wgt ?? 1) < 0.5).length; if (p.rob !== 'none' && bad.length) o.push(['Wrong loops down-weighted', `${rej} of ${bad.length}`]); return o; },
  leg: e => [['ink', 'True robots (hollow: not merged yet)'], ['acc', 'Estimates and maps, one colour per robot'], ['teal', 'Inter-robot loop closures'], ['red', 'Wrong ones (dashed: down-weighted)'], ...(e && (e.p.mode === 'kmulti' || e.p.mode === 'swarm') ? [['gold', 'Robots in communication range', 'd']] : [])],
});
})();
