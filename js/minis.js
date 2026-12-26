/* minis.js: small concept animations. draw(g, t, st) with g = {ctx, W, H, c} */
(() => {
'use strict';
const { sin, cos, atan2, sqrt, abs, min, max, floor, exp, log, PI, hypot } = Math;
const TAU = PI * 2;
const N = (x, m, s) => exp(-0.5 * ((x - m) / s) ** 2) / (s * 2.5066);
const curve = (g, f, x0, x1, X, Y, col, lw = 2, fill = null) => { const c = g.ctx; c.beginPath(); for (let i = 0; i <= 160; i++) { const x = x0 + (x1 - x0) * i / 160; i ? c.lineTo(X(x), Y(f(x))) : c.moveTo(X(x), Y(f(x))); } if (fill) { c.lineTo(X(x1), Y(0)); c.lineTo(X(x0), Y(0)); c.closePath(); c.fillStyle = fill; c.fill(); } c.strokeStyle = col; c.lineWidth = lw; c.stroke(); };
const axes1 = (g, x0, x1, ymax, pb = 22) => { const X = x => 12 + (g.W - 24) * (x - x0) / (x1 - x0), Y = y => g.H - pb - (g.H - pb - 14) * y / ymax; g.ctx.strokeStyle = g.c.line; g.ctx.lineWidth = 1; g.ctx.beginPath(); g.ctx.moveTo(8, Y(0)); g.ctx.lineTo(g.W - 8, Y(0)); g.ctx.stroke(); return { X, Y }; };
const T = (g, s, x, y, o = {}) => H.text(g, s, x, y, Object.assign({ sz: 12.5, col: g.c.mut }, o));
const ell = (g, x, y, a, b, cc, k, col, lw = 1.8, fill) => { const [s1, s2, an] = H.ell2(a, b, cc), c = g.ctx; c.beginPath(); c.ellipse(x, y, max(0.5, k * s1), max(0.5, k * s2), an, 0, TAU); if (fill) { c.fillStyle = fill; c.fill(); } c.strokeStyle = col; c.lineWidth = lw; c.stroke(); };
const dot = (g, x, y, r, col) => { g.ctx.fillStyle = col; g.ctx.beginPath(); g.ctx.arc(x, y, r, 0, TAU); g.ctx.fill(); };
H.mT = T; H.mDot = dot; H.mEll = ell; H.mCurve = curve; H.mAxes = axes1;

H.mini('gaussMul', 'Update multiplies Gaussians', 'The posterior (black) is the normalised product of the prediction (orange) and the measurement (blue): it sits between them and is narrower than either.', (g, t) => {
  const m1 = -1.2 + 0.4 * sin(t * 0.5), s1 = 1.1, m2 = 1 + 0.9 * sin(t * 0.8), s2 = 0.55 + 0.25 * sin(t * 0.37), v = 1 / (1 / s1 ** 2 + 1 / s2 ** 2), m = v * (m1 / s1 ** 2 + m2 / s2 ** 2), s = sqrt(v);
  const { X, Y } = axes1(g, -4, 4, 1.0); curve(g, x => N(x, m1, s1), -4, 4, X, Y, g.c.acc); curve(g, x => N(x, m2, s2), -4, 4, X, Y, g.c.blue); curve(g, x => N(x, m, s), -4, 4, X, Y, g.c.ink, 2.5, g.c.a('ink', 0.08));
  T(g, `σ_post = ${s.toFixed(2)} < min(${s1.toFixed(2)}, ${s2.toFixed(2)})`, 12, 16);
});
H.mini('predictSpread', 'Prediction spreads the belief', 'Each motion step shifts the mean and adds process noise, so variance grows: σ²ₖ = σ²ₖ₋₁ + q.', (g, t) => {
  const { X, Y } = axes1(g, -1, 9, 1.4), k = (t * 1.2) % 8;
  for (let j = 0; j <= floor(k); j++) curve(g, x => N(x, j, sqrt(0.08 + 0.12 * j)), -1, 9, X, Y, g.c.a('acc', 0.25), 1.3);
  curve(g, x => N(x, k, sqrt(0.08 + 0.12 * k)), -1, 9, X, Y, g.c.acc, 2.5, g.c.a('acc', 0.1)); T(g, 'no measurements: uncertainty only grows', 12, 16);
});
H.mini('kalmanGain', 'What the gain does', 'In 1D the gain is K = P/(P+R). A confident prediction (small P) ignores the sensor; a noisy sensor (large R) is ignored too.', (g, t) => {
  const c = g.ctx, X = u => 34 + (g.W - 48) * (u + 3) / 6, Y = k => g.H - 24 - (g.H - 44) * k; c.strokeStyle = g.c.line; c.beginPath(); c.moveTo(34, Y(0)); c.lineTo(g.W - 12, Y(0)); c.moveTo(34, Y(0)); c.lineTo(34, Y(1)); c.stroke();
  c.strokeStyle = g.c.acc; c.lineWidth = 2.5; c.beginPath(); for (let i = 0; i <= 100; i++) { const u = -3 + 6 * i / 100, r = 10 ** u, k = r / (1 + r); i ? c.lineTo(X(u), Y(k)) : c.moveTo(X(u), Y(k)); } c.stroke();
  const u = 2.6 * sin(t * 0.6), r = 10 ** u, k = r / (1 + r); dot(g, X(u), Y(k), 5, g.c.ink);
  T(g, '1', 22, Y(1) + 4); T(g, '0', 22, Y(0) + 4); T(g, 'P / R (log scale)', g.W / 2, g.H - 6, { al: 'center' }); T(g, `K = ${k.toFixed(2)}`, X(u) + 8, Y(k) - 8, { col: g.c.ink });
});
H.mini('linearize', 'Linearising a nonlinear model', 'The EKF pushes the Gaussian through the tangent line (orange). The true output (grey histogram) is skewed, so the EKF mean and spread are biased when the input is wide.', (g, t) => {
  const c = g.ctx, f = x => 1.6 * sin(x), df = x => 1.6 * cos(x), m = 0.9 + 0.6 * sin(t * 0.4), s = 0.55, W = g.W, Hh = g.H;
  const X = x => 40 + (W - 52) * (x + 1) / 4.4, Y = y => Hh / 2 - (Hh / 2 - 12) * y / 1.9;
  c.strokeStyle = g.c.line; c.beginPath(); c.moveTo(X(-1), Y(0)); c.lineTo(X(3.4), Y(0)); c.moveTo(X(-1), Y(-1.9)); c.lineTo(X(-1), Y(1.9)); c.stroke();
  curve(g, f, -1, 3.4, X, Y, g.c.ink, 2); c.strokeStyle = g.c.acc; c.lineWidth = 1.8; c.beginPath(); c.moveTo(X(m - 1.4), Y(f(m) - 1.4 * df(m))); c.lineTo(X(m + 1.4), Y(f(m) + 1.4 * df(m))); c.stroke();
  const bins = new Array(30).fill(0), r = H.rng(3); for (let i = 0; i < 3000; i++) { const y = f(m + r.n(s)), b = floor((y + 1.9) / 3.8 * 30); if (b >= 0 && b < 30) bins[b]++; }
  const mb = max(...bins); c.fillStyle = g.c.a('ink', 0.25); bins.forEach((b, i) => { const y0 = -1.9 + 3.8 * i / 30; c.fillRect(X(-1) - 34 * b / mb, Y(y0 + 3.8 / 30), 34 * b / mb, Y(y0) - Y(y0 + 3.8 / 30) - 0.5); });
  const sy = abs(df(m)) * s; c.strokeStyle = g.c.acc; c.lineWidth = 2; c.beginPath(); for (let i = 0; i <= 60; i++) { const y = f(m) - 3 * sy + 6 * sy * i / 60, w = 34 * exp(-0.5 * ((y - f(m)) / sy) ** 2); i ? c.lineTo(X(-1) - w, Y(y)) : c.moveTo(X(-1) - w, Y(y)); } c.stroke();
  c.fillStyle = g.c.a('blue', 0.5); for (let i = -40; i <= 40; i++) { const x = m + i / 40 * 2.5 * s; c.fillRect(X(x) - 1, Y(-1.9) - 30 * exp(-0.5 * (i / 40 * 2.5) ** 2), 2, 30 * exp(-0.5 * (i / 40 * 2.5) ** 2)); }
});
H.mini('ellipse', 'Reading a covariance ellipse', 'The axes are the eigenvectors of Σ, with lengths √λ. In 2D the 1σ, 2σ and 3σ ellipses hold 39%, 86% and 99% of the probability.', (g, t) => {
  const a = t * 0.3, l1 = 1.0, l2 = 0.35, ca = cos(a), sa = sin(a), A = l1 * ca * ca + l2 * sa * sa, B = (l1 - l2) * ca * sa, C = l1 * sa * sa + l2 * ca * ca, cx = g.W / 2, cy = g.H / 2, sc = min(g.W, g.H) / 7.5;
  const r = H.rng(9), Lc = [[sqrt(A), 0], [B / sqrt(A), sqrt(max(C - B * B / A, 1e-9))]]; g.ctx.fillStyle = g.c.a('ink', 0.3); for (let i = 0; i < 300; i++) { const u = r.n(), w = r.n(); g.ctx.fillRect(cx + sc * Lc[0][0] * u - 1, cy + sc * (Lc[1][0] * u + Lc[1][1] * w) - 1, 2, 2); }
  [1, 2, 3].forEach(k => ell(g, cx, cy, A * sc * sc, B * sc * sc, C * sc * sc, k, g.c.a('acc', 1 - k * 0.22), 1.8));
  H.arrow(g, cx, cy, cx + sc * sqrt(l1) * ca, cy + sc * sqrt(l1) * sa, g.c.blue, 2); H.arrow(g, cx, cy, cx - sc * sqrt(l2) * sa, cy + sc * sqrt(l2) * ca, g.c.blue, 2);
  T(g, '1σ  2σ  3σ', 12, 16);
});
H.mini('mahal', 'Mahalanobis gating', 'Measurements are accepted only if their innovation lies inside the χ² gate of S. A point can be close in metres yet far in σ along the narrow axis.', (g, t) => {
  const cx = g.W / 2, cy = g.H / 2, sc = min(g.W, g.H) / 6, a = 0.5, A = 1.2, B = 0.8, C = 0.75, Si = H.L.inv([[A, B], [B, C]]), g2 = 9.21;
  ell(g, cx, cy, A * sc * sc, B * sc * sc, C * sc * sc, sqrt(g2), g.c.acc, 2, g.c.a('acc', 0.06));
  for (let i = 0; i < 14; i++) { const an = i / 14 * TAU + t * 0.3 * (i % 2 ? 1 : -1), rr = 1.1 + 1.3 * ((i * 37) % 10) / 10, x = rr * cos(an), y = rr * sin(an), d2 = x * (Si[0][0] * x + Si[0][1] * y) + y * (Si[1][0] * x + Si[1][1] * y); dot(g, cx + sc * x, cy + sc * y, 4, d2 < g2 ? g.c.blue : g.c.red); }
  dot(g, cx, cy, 3, g.c.ink); T(g, 'blue: inside gate · red: rejected', 12, 16);
});
H.mini('sigmaPts', 'Sigma points vs linearisation', 'A range–bearing Gaussian mapped to x–y. Samples (grey) form an arc. Sigma points (purple) recover a better mean and covariance (blue) than the EKF tangent (orange).', (g, t) => {
  const W = g.W, Hh = g.H, sb = 0.25 + 0.35 * (0.5 + 0.5 * sin(t * 0.5)), sr = 0.08, r0 = 1, ox = W * 0.18, oy = Hh * 0.82, sc = min(W * 0.7, Hh * 0.85) / 1.2, X = x => ox + sc * x, Y = y => oy - sc * y, f = (r, b) => [r * cos(b + 0.9), r * sin(b + 0.9)];
  const R = H.rng(4); g.ctx.fillStyle = g.c.a('ink', 0.28); for (let i = 0; i < 500; i++) { const p = f(r0 + R.n(sr), R.n(sb)); g.ctx.fillRect(X(p[0]) - 1, Y(p[1]) - 1, 2, 2); }
  const J = [[cos(0.9), -r0 * sin(0.9)], [sin(0.9), r0 * cos(0.9)]], S0 = [[sr * sr, 0], [0, sb * sb]], Pe = H.L.mul(H.L.mul(J, S0), H.L.T(J)), me = f(r0, 0);
  ell(g, X(me[0]), Y(me[1]), Pe[0][0] * sc * sc, -Pe[0][1] * sc * sc, Pe[1][1] * sc * sc, 2, g.c.acc, 2);
  const n = 2, lam = 1, pts = [[0, 0], [sqrt(n + lam) * sr, 0], [-sqrt(n + lam) * sr, 0], [0, sqrt(n + lam) * sb], [0, -sqrt(n + lam) * sb]], wm = [lam / (n + lam), 0.5 / (n + lam), 0.5 / (n + lam), 0.5 / (n + lam), 0.5 / (n + lam)];
  const Yp = pts.map(p => f(r0 + p[0], p[1])); const mu = [0, 0]; Yp.forEach((p, i) => { mu[0] += wm[i] * p[0]; mu[1] += wm[i] * p[1]; }); const P = [[0, 0], [0, 0]]; Yp.forEach((p, i) => { const d = [p[0] - mu[0], p[1] - mu[1]]; P[0][0] += wm[i] * d[0] * d[0]; P[0][1] += wm[i] * d[0] * d[1]; P[1][1] += wm[i] * d[1] * d[1]; });
  ell(g, X(mu[0]), Y(mu[1]), P[0][0] * sc * sc, -P[0][1] * sc * sc, P[1][1] * sc * sc, 2, g.c.blue, 2); Yp.forEach(p => dot(g, X(p[0]), Y(p[1]), 4, g.c.plum)); dot(g, X(0), Y(0), 4, g.c.ink); T(g, `bearing σ = ${(sb * 57.3).toFixed(0)}°`, 12, 16);
});
H.mini('infoAdd', 'Information adds', 'Two sensors, each precise in one direction (blue). In information form Ω = Ω_A + Ω_B, so the fused ellipse (orange) is tight in both.', (g, t) => {
  const cx = g.W / 2, cy = g.H / 2, sc = min(g.W, g.H) / 5.5, mk = (a, l1, l2) => { const c = cos(a), s = sin(a); return [[l1 * c * c + l2 * s * s, (l1 - l2) * c * s], [(l1 - l2) * c * s, l1 * s * s + l2 * c * c]]; };
  const A = mk(t * 0.25, 1.2, 0.05), B = mk(t * 0.25 + 1.2 + 0.4 * sin(t * 0.4), 1.0, 0.07), F = H.L.inv(H.L.add(H.L.inv(A), H.L.inv(B)));
  [A, B].forEach(P => ell(g, cx, cy, P[0][0] * sc * sc, P[0][1] * sc * sc, P[1][1] * sc * sc, 1, g.c.blue, 1.6)); ell(g, cx, cy, F[0][0] * sc * sc, F[0][1] * sc * sc, F[1][1] * sc * sc, 1, g.c.acc, 2.5, g.c.a('acc', 0.15));
});
H.mini('histo1d', 'A 1D histogram filter', 'A robot in a corridor with three doors. Sensing a door multiplies the belief by a door likelihood; moving shifts and blurs it. After two doors only one peak survives.', (g, t, st) => {
  const n = 40, doors = [5, 11, 27], ph = floor(t * 1.2) % 34;
  if (!st.b || ph < st.ph) { st.b = new Array(n).fill(1 / n); st.x = 2; } if (ph !== st.ph) { st.ph = ph; const b = st.b; if (ph % 2 === 0) { const nb = new Array(n).fill(0); for (let i = 0; i < n; i++) { nb[(i + 1) % n] += 0.8 * b[i]; nb[(i + 2) % n] += 0.1 * b[i]; nb[i] += 0.1 * b[i]; } st.b = nb; st.x = (st.x + 1) % n; } else { const z = doors.some(d => abs(d - st.x) <= 1); for (let i = 0; i < n; i++) { const atD = doors.some(d => abs(d - i) <= 1); st.b[i] *= z === atD ? 0.9 : 0.15; } const s = st.b.reduce((a, c) => a + c, 0); st.b = st.b.map(x => x / s); } }
  const c = g.ctx, w = (g.W - 24) / n, top = 30, base = g.H - 18, mx = max(...st.b);
  c.fillStyle = g.c.faint; c.fillRect(12, 8, g.W - 24, 14); c.fillStyle = g.c.ink; doors.forEach(d => c.fillRect(12 + (d - 1) * w, 8, 3 * w, 14)); dot(g, 12 + (st.x + 0.5) * w, 15, 6, g.c.acc);
  st.b.forEach((b, i) => { const h = (base - top) * b / mx; c.fillStyle = g.c.a('acc', 0.35 + 0.65 * b / mx); c.fillRect(12 + i * w + 0.5, base - h, w - 1, h); }); T(g, ph % 2 ? 'sense' : 'move', g.W - 12, base + 14, { al: 'right' });
});
H.mini('likField', 'Likelihood field', 'Scan endpoints are projected from a candidate pose; each scores by its distance to the nearest wall in a precomputed distance map. No ray casting is needed per particle.', (g, t) => {
  const c = g.ctx, W = g.W, Hh = g.H, segs = [[0.1, 0.1, 0.9, 0.1], [0.9, 0.1, 0.9, 0.9], [0.1, 0.9, 0.9, 0.9], [0.1, 0.1, 0.1, 0.9], [0.5, 0.1, 0.5, 0.5]], X = x => 10 + x * (W - 20), Y = y => 8 + y * (Hh - 16), dd = (x, y) => min(...segs.map(s => H.dseg(x, y, ...s)));
  const res = 6; for (let py = 8; py < Hh - 8; py += res) for (let px = 10; px < W - 10; px += res) { const d = dd((px - 10) / (W - 20), (py - 8) / (Hh - 16)), v = exp(-d * d / 0.004); c.fillStyle = g.c.a('acc', v * 0.55); c.fillRect(px, py, res, res); }
  c.strokeStyle = g.c.ink; c.lineWidth = 2; c.beginPath(); segs.forEach(s => { c.moveTo(X(s[0]), Y(s[1])); c.lineTo(X(s[2]), Y(s[3])); }); c.stroke();
  const px = 0.3 + 0.03 * sin(t), py = 0.62, th = 0.15 * sin(t * 0.7) + 0.08; dot(g, X(px), Y(py), 5, g.c.blue);
  for (let k = 0; k < 14; k++) { const a = k / 14 * TAU, segsHit = segs.map(s => rayseg(0.3, 0.62, a, s)).filter(x => x > 0), z = min(...segsHit), ex = px + z * cos(a + th), ey = py + z * sin(a + th); dot(g, X(ex), Y(ey), 3, dd(ex, ey) < 0.03 ? g.c.blue : g.c.red); }
});
function rayseg(x, y, a, s) { const dx = cos(a), dy = sin(a), ex = s[2] - s[0], ey = s[3] - s[1], den = dx * ey - dy * ex; if (abs(den) < 1e-9) return -1; const tt = ((s[0] - x) * ey - (s[1] - y) * ex) / den, u = ((s[0] - x) * dy - (s[1] - y) * dx) / den; return tt > 0 && u >= 0 && u <= 1 ? tt : -1; }
H.rayseg = rayseg;
H.mini('resample', 'Low-variance resampling', 'Weights tile a line; one random offset places N equally spaced pointers. Heavy particles are copied several times, light ones vanish, and the result has low sampling noise.', (g, t) => {
  const c = g.ctx, r = H.rng(floor(t / 3) + 1), n = 12, w = []; for (let i = 0; i < n; i++) w.push(0.1 + r() ** 3 * 3); const s = w.reduce((a, b) => a + b, 0), W = g.W - 24, y = g.H * 0.42, off = ((t % 3) / 3) / n;
  let x = 12; w.forEach((wi, i) => { const ww = W * wi / s; c.fillStyle = i % 2 ? g.c.a('acc', 0.55) : g.c.a('acc', 0.85); c.fillRect(x, y - 16, ww - 1, 32); x += ww; });
  c.strokeStyle = g.c.ink; c.lineWidth = 2; for (let k = 0; k < n; k++) { const px = 12 + W * (off + k / n); c.beginPath(); c.moveTo(px, y - 26); c.lineTo(px, y + 26); c.stroke(); }
  T(g, 'weights', 12, y - 30); T(g, 'pointers spaced 1/N apart, one random offset', 12, y + 46);
});
H.mini('kld', 'KLD-sampling bound', 'AMCL picks N so the sample-based belief is within ε (KL divergence) of the truth with probability 1−δ. N grows with k, the number of occupied histogram bins.', (g, t) => {
  const c = g.ctx, X = k => 40 + (g.W - 52) * k / 200, Y = n => g.H - 22 - (g.H - 40) * n / 8000, nb = (k, e) => { if (k < 2) return 0; const a = 2 / (9 * (k - 1)); return (k - 1) / (2 * e) * (1 - a + sqrt(a) * 2.326) ** 3; };
  c.strokeStyle = g.c.line; c.beginPath(); c.moveTo(40, Y(0)); c.lineTo(g.W - 10, Y(0)); c.moveTo(40, Y(0)); c.lineTo(40, 12); c.stroke();
  [[0.05, 'acc'], [0.15, 'blue']].forEach(([e, col]) => { c.strokeStyle = g.c[col]; c.lineWidth = 2; c.beginPath(); for (let k = 2; k <= 200; k++) { const y = Y(min(8000, nb(k, e))); k > 2 ? c.lineTo(X(k), y) : c.moveTo(X(k), y); } c.stroke(); });
  const k = 100 + 95 * sin(t * 0.5); dot(g, X(k), Y(min(8000, nb(k, 0.05))), 5, g.c.ink); T(g, `ε = 0.05 → N = ${nb(k, 0.05).toFixed(0)}`, 48, 18, { col: g.c.ink }); T(g, 'occupied bins k', g.W / 2, g.H - 6, { al: 'center' });
});
H.mini('errorState', 'Nominal state plus small error', 'The nominal state (orange) is integrated from the IMU without noise. The filter estimates only the error to the truth (black); at each fix it injects the error and resets it to zero.', (g, t) => {
  const c = g.ctx, W = g.W, Hh = g.H, ph = (t * 0.5) % 1, f = x => Hh / 2 + 22 * sin(x / 40), X0 = 14;
  c.strokeStyle = g.c.ink; c.lineWidth = 2; c.beginPath(); for (let x = X0; x < W - 10; x += 3) x === X0 ? c.moveTo(x, f(x)) : c.lineTo(x, f(x)); c.stroke();
  const seg = (W - 30) / 4; for (let k = 0; k < 4; k++) { const xa = X0 + k * seg, xb = xa + seg * (k === 3 ? ph : 1); c.strokeStyle = g.c.acc; c.lineWidth = 2; c.beginPath(); for (let x = xa; x <= xb; x += 3) { const e = 0.0016 * (x - xa) ** 2 * (k % 2 ? 1 : -1) * 0.5; x === xa ? c.moveTo(x, f(x) + e) : c.lineTo(x, f(x) + e); } c.stroke(); const e2 = 0.0016 * (xb - xa) ** 2 * (k % 2 ? 1 : -1) * 0.5; H.arrow(g, xb, f(xb) + e2, xb, f(xb), g.c.blue, 1.5, 5); }
  T(g, 'blue arrows: injected error δx', 12, 16);
});
H.mini('driftCurves', 'How dead-reckoning error grows', 'Position error from a constant sensor error: wheel scale error grows linearly with distance, an accelerometer bias quadratically, a gyro bias cubically (it tilts the estimate, which lets gravity leak into the horizontal).', (g, t) => {
  const c = g.ctx, X = s => 36 + (g.W - 48) * s / 60, Y = e => g.H - 22 - (g.H - 36) * min(1, log(1 + e) / log(1 + 50)); c.strokeStyle = g.c.line; c.beginPath(); c.moveTo(36, Y(0)); c.lineTo(g.W - 10, Y(0)); c.moveTo(36, Y(0)); c.lineTo(36, 10); c.stroke();
  const tt = (t * 8) % 60; [[s => 0.02 * s * 3, 'ink', 'wheel ∝ t'], [s => 0.5 * 0.02 * s * s, 'blue', 'accel bias ∝ t²'], [s => 0.0004 * s * s * s, 'acc', 'gyro bias ∝ t³']].forEach(([f, col, l], i) => { c.strokeStyle = g.c[col]; c.lineWidth = 2; c.beginPath(); for (let s = 0; s <= tt; s += 0.5) s ? c.lineTo(X(s), Y(f(s))) : c.moveTo(X(s), Y(f(s))); c.stroke(); T(g, l, 44, 16 + i * 15, { col: g.c[col] }); });
  T(g, 'time (s) · error on log scale', g.W / 2, g.H - 6, { al: 'center' });
});
H.mini('lieExp', 'Exponential map on SE(2)', 'A straight line in the Lie algebra (constant forward speed and turn rate) maps to a circular arc on the plane. Uncertainty in heading therefore bends into a banana, not an ellipse.', (g, t) => {
  const c = g.ctx, ox = 20, oy = g.H / 2, sc = min(g.W - 40, g.H * 1.6) / 4;
  for (let k = -4; k <= 4; k++) { const w = k * 0.18 + 0.05 * sin(t * 0.5); c.strokeStyle = k === 0 ? g.c.acc : g.c.a('blue', 0.6); c.lineWidth = k === 0 ? 2.5 : 1.5; c.beginPath(); for (let i = 0; i <= 40; i++) { const s = 3.5 * i / 40, p = w === 0 ? [s, 0] : [sin(w * s) / w, (1 - cos(w * s)) / w]; i ? c.lineTo(ox + sc * p[0], oy - sc * p[1]) : c.moveTo(ox + sc * p[0], oy - sc * p[1]); } c.stroke(); const s = 3.5, p = w === 0 ? [s, 0] : [sin(w * s) / w, (1 - cos(w * s)) / w]; dot(g, ox + sc * p[0], oy - sc * p[1], 3.5, g.c.ink); }
  T(g, 'end points of Exp(s·ξ) for different turn rates', 12, 16);
});
H.mini('hypTree', 'Hypothesis tree', 'Each ambiguous detection branches every surviving hypothesis. Weights (line thickness) separate quickly, and pruning cuts weak branches so the tree stays small.', (g, t, st) => {
  const c = g.ctx, r = H.rng(7), lev = 5, ph = (t * 0.6) % (lev + 2), W = g.W, Hh = g.H;
  const nodes = [[{ y: 0.5, w: 1, p: -1 }]]; for (let l = 1; l < lev; l++) { const row = []; nodes[l - 1].forEach((n, i) => { if (n.w < 0.06) return; const k = 2 + r.int(2); for (let j = 0; j < k; j++) row.push({ y: n.y + (j - (k - 1) / 2) * 0.5 / (l + 1) * 1.6, w: n.w * (j === 0 ? 0.7 : 0.3 / (k - 1)) * (0.6 + 0.8 * r()), p: i }); }); const s = row.reduce((a, b) => a + b.w, 0); row.forEach(n => n.w /= s); nodes.push(row); }
  for (let l = 1; l < min(lev, ph + 1); l++) nodes[l].forEach(n => { const p = nodes[l - 1][n.p], x0 = 20 + (W - 40) * (l - 1) / (lev - 1), x1 = 20 + (W - 40) * l / (lev - 1); c.strokeStyle = n.w < 0.06 ? g.c.a('red', 0.5) : g.c.a('acc', 0.4 + 0.6 * n.w); c.lineWidth = 0.8 + 5 * n.w; c.beginPath(); c.moveTo(x0, 10 + (Hh - 20) * p.y); c.lineTo(x1, 10 + (Hh - 20) * n.y); c.stroke(); });
  T(g, 'red: pruned', W - 12, Hh - 6, { al: 'right' });
});
H.mini('mixture', 'Gaussian mixture belief', 'A weighted sum of Gaussians can hold several modes at once. Each component is an ordinary Kalman filter; the weights carry the evidence for each.', (g, t) => {
  const { X, Y } = axes1(g, 0, 10, 0.9), ws = [0.5 + 0.4 * sin(t * 0.5), 0.3, 0.2 + 0.2 * cos(t * 0.4)], s = ws.reduce((a, b) => a + b, 0), comp = [[2, 0.5], [5, 0.7], [8, 0.4]];
  comp.forEach(([m, sd], i) => curve(g, x => ws[i] / s * N(x, m, sd), 0, 10, X, Y, g.c.a('blue', 0.7), 1.5)); curve(g, x => comp.reduce((a, [m, sd], i) => a + ws[i] / s * N(x, m, sd), 0), 0, 10, X, Y, g.c.acc, 2.5);
});
})();
