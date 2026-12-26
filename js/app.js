/* app.js: navigation, method pages, demo host, sandbox and concept minis */
(() => {
'use strict';
const $ = (s, el = document) => el.querySelector(s);
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const RM = matchMedia('(prefers-reduced-motion: reduce)').matches;
const code = m => { const c = H.CAT.find(x => x.id === m.cat); return m.cat + (c.ms.indexOf(m) + 1); };
const WORLD_KEYS = ['cols', 'rows', 'braid', 'lm', 'open', 'shape', 'feat'];
let host = null, minis = [], miniObs = null;

/* ---------------- demo host ---------------- */
class Host {
  constructor(stage, panel, m, o = {}) {
    this.m = m; this.o = o; this.eng = H.E[m.e]; this.stage = stage; this.panelEl = panel;
    if (!this.eng) { stage.innerHTML = `<p style="padding:16px">This demo is not available.</p>`; this.dead = true; return; }
    this.seed = o.seed || 7; this.p = Object.assign({}, this.eng.P || {}, m.o || {});
    for (const d of m.pr || []) if (d.v !== undefined) this.p[d.k] = d.v;
    if (o.world) Object.assign(this.p, o.world);
    this.speed = 1; this.acc = 0; this.play = !RM; this.frame = 0; this.pal = H.pal(); this.vis = true;
    const isWorld = !!this.eng.sim || !!this.eng.world;
    stage.innerHTML = `<div class="readout"></div><div class="fig"><canvas tabindex="0" aria-label="Animation of ${esc(m.n)}"></canvas></div><div class="legend"></div>
      <div class="transport"><button class="btn pri" data-a="play"></button><button class="btn" data-a="step" title="Advance one step">Step</button><button class="btn" data-a="reset" title="Restart with the same world">Restart</button><button class="btn" data-a="new">${isWorld ? 'New maze' : 'New run'}</button>
      <label class="speed">Speed <input type="range" min="-2" max="3" step="0.25" value="0" aria-label="Simulation speed"><output>1×</output></label></div>`;
    this.cv = $('canvas', stage); this.ctx = this.cv.getContext('2d'); this.fig = $('.fig', stage);
    this.ro = new ResizeObserver(() => this.size()); this.ro.observe(this.fig); this.size();
    this.io = new IntersectionObserver(es => { this.vis = es[0].isIntersecting; }); this.io.observe(this.fig);
    stage.querySelector('.transport').addEventListener('click', ev => {
      const b = ev.target.closest('button'); if (!b) return; const a = b.dataset.a;
      if (a === 'play') { this.play = !this.play; this.btn(); }
      else if (a === 'step') { this.play = false; this.btn(); this.tick(); this.draw(); this.readout(); }
      else if (a === 'reset') this.reset();
      else if (a === 'new') { this.seed = 1 + Math.floor(Math.random() * 99999); this.reset(); }
    });
    const sp = $('.speed input', stage); sp.addEventListener('input', () => { this.speed = 2 ** +sp.value; $('.speed output', stage).textContent = (this.speed < 1 ? this.speed.toFixed(2) : this.speed.toFixed(this.speed % 1 ? 1 : 0)) + '×'; });
    this.cv.addEventListener('click', ev => { // a click or a tap; a swipe on a phone scrolls the page instead
      const e = this.e; if (!e || !e.sim || !e.v) { this.eng.click && this.eng.click(e, ev.offsetX, ev.offsetY); return; }
      const [x, y] = e.v.inv(ev.offsetX, ev.offsetY); if (e.w.inside(x, y)) { e.sim.goal(x, y); this.o.onDrive && this.o.onDrive('goal'); }
    });
    this.cv.addEventListener('keydown', ev => this.key(ev, true)); this.cv.addEventListener('keyup', ev => this.key(ev, false));
    this.btn(); if (panel) this.params(); this.reset();
    const loop = () => { if (this.dead) return; this.raf = requestAnimationFrame(loop); this.loop(); }; this.raf = requestAnimationFrame(loop);
  }
  key(ev, down) {
    const e = this.e; if (!e || !e.sim || down && (ev.ctrlKey || ev.metaKey || ev.altKey)) return; const k = { ArrowUp: 'u', w: 'u', W: 'u', ArrowDown: 'd', s: 'd', S: 'd', ArrowLeft: 'l', a: 'l', A: 'l', ArrowRight: 'r', d: 'r', D: 'r' }[ev.key];
    if (!k) return; ev.preventDefault(); e.sim.keys[k] = down; if (down && e.sim.mode !== 'keys') { e.sim.mode = 'keys'; this.o.onDrive && this.o.onDrive('keys'); }
  }
  btn() { const b = $('[data-a=play]', this.stage); b.textContent = this.play ? 'Pause' : 'Play'; b.setAttribute('aria-pressed', String(this.play)); }
  size() { const r = this.fig.getBoundingClientRect(), d = Math.min(2, window.devicePixelRatio || 1); this.W = Math.max(50, r.width); this.H = Math.max(50, r.height); this.cv.width = Math.round(this.W * d); this.cv.height = Math.round(this.H * d); this.dpr = d; if (this.e) this.draw(); }
  reset() {
    const p = this.p, e = this.e = { p, seed: this.seed, r: H.rng(this.seed * 977 + 1), t: 0, host: this, m: this.m };
    try {
      if (this.eng.sim || this.eng.world) {
        const wo = {}; for (const k of WORLD_KEYS) if (p[k] !== undefined) wo[k] = p[k];
        e.w = new H.World(this.seed, wo);
        if (this.eng.sim) { e.sim = new H.Sim(e.w, this.seed, { speed: p.speed }); if (this.o.drive) e.sim.mode = this.o.drive === 'goal' ? 'auto' : this.o.drive; }
      }
      this.eng.init(e); this.err = null;
    } catch (err) { this.fail(err); }
    this.legend(); this.rd = null; this.readout(); this.draw();
  }
  fail(err) { console.error(err); this.err = String(err && err.message || err); this.play = false; this.btn(); }
  tick() { if (this.err) return; try { this.eng.step(this.e); this.e.t++; } catch (err) { this.fail(err); } }
  loop() {
    this.frame++; if (this.frame % 30 === 0) this.pal = H.pal();
    if (!this.vis) return;
    if (this.play && !this.err) { this.acc += this.speed; let n = 0; while (this.acc >= 1 && n < 40) { this.tick(); this.acc -= 1; n++; } }
    this.draw(); if (this.frame % 8 === 0) this.readout();
  }
  draw() {
    const c = this.ctx; c.setTransform(this.dpr, 0, 0, this.dpr, 0, 0); c.fillStyle = this.pal.panel; c.fillRect(0, 0, this.W, this.H);
    const g = { ctx: c, W: this.W, H: this.H, c: this.pal, f: this.frame };
    if (!this.err) { try { this.eng.draw(this.e, g); } catch (err) { this.fail(err); } }
    const sm = this.e && this.e.sim, v = this.e && this.e.v;
    if (!this.err && sm && v && sm.mode === 'frontier' && sm.X && sm.X.goal) { c.save(); c.strokeStyle = this.pal.acc; c.lineWidth = 2.2; c.setLineDash([3, 3]); c.beginPath(); c.arc(v.X(sm.X.goal.x), v.Y(sm.X.goal.y), 8, 0, 2 * Math.PI); c.stroke(); c.restore(); }
    if (this.err) { H.text(g, 'The demo stopped: ' + this.err, 16, 28, { col: this.pal.red, sz: 14 }); H.text(g, 'Press Restart or New maze to try again.', 16, 50, { col: this.pal.mut, sz: 13 }); }
  }
  readout() {
    const el = $('.readout', this.stage); if (!el || !this.e || this.err) return; let st = [];
    try { st = this.eng.stats ? this.eng.stats(this.e) : []; } catch (err) { st = []; }
    if (!this.rd || this.rd.length !== st.length) { el.innerHTML = st.map(([l]) => `<div><b></b><span>${esc(l)}</span></div>`).join(''); this.rd = [...el.querySelectorAll('b')]; el.style.display = st.length ? '' : 'none'; }
    st.forEach(([, v], i) => { const s = String(v); if (this.rd[i].textContent !== s) this.rd[i].textContent = s; });
  }
  legend() {
    const el = $('.legend', this.stage); let L = this.eng.leg; if (typeof L === 'function') L = L(this.e); L = L || [];
    const col = k => `var(--${({ ink: 'ink', mut: 'mut', acc: 'acc', blue: 'blue', teal: 'teal', red: 'red', gold: 'gold', plum: 'plum', line: 'line' })[k] || 'ink'})`;
    el.innerHTML = L.map(([k, l, s]) => `<span><i class="${s || ''}" style="background:${col(k)};border-color:${col(k)};color:${col(k)}"></i>${esc(l)}</span>`).join('');
    const hint = this.e && this.e.sim ? '<span>Click the maze to send the robot somewhere; focus the canvas and use arrow keys to drive.</span>' : '';
    el.insertAdjacentHTML('beforeend', hint); el.style.display = L.length || hint ? '' : 'none';
  }
  params() {
    const P = this.panelEl, defs = (this.m.pr || []).filter(d => !this.o.hide || !this.o.hide.includes(d.k));
    const fmt = (d, v) => d.t === 'sel' ? '' : d.t === 'chk' ? '' : (d.fmt ? d.fmt(v) : (d.log ? H.fmt(v) : (+v).toFixed(Math.max(0, Math.min(3, Math.ceil(-Math.log10(d.st || 1))))))) + (d.u || '');
    const toS = (d, v) => d.log ? (Math.log(v / d.min) / Math.log(d.max / d.min)) * 1000 : v, frS = (d, s) => d.log ? d.min * Math.pow(d.max / d.min, s / 1000) : +s;
    let h = `<h2>Tune the parameters</h2>`;
    for (const d of defs) {
      const id = `p-${this.m.id}-${d.k}`, v = this.p[d.k];
      if (d.t === 'sel') h += `<div class="prm"><label for="${id}">${esc(d.l)}</label><select id="${id}" data-k="${d.k}">${d.opts.map(([val, lab]) => `<option value="${esc(val)}"${String(val) === String(v) ? ' selected' : ''}>${esc(lab)}</option>`).join('')}</select><p>${d.fx || ''}</p></div>`;
      else if (d.t === 'chk') h += `<div class="prm"><label class="chk"><input type="checkbox" id="${id}" data-k="${d.k}"${v ? ' checked' : ''}> ${esc(d.l)}</label><p>${d.fx || ''}</p></div>`;
      else h += `<div class="prm"><label for="${id}">${esc(d.l)} <output>${fmt(d, v)}</output></label><input type="range" id="${id}" data-k="${d.k}" min="${d.log ? 0 : d.min}" max="${d.log ? 1000 : d.max}" step="${d.log ? 1 : (d.st || 1)}" value="${toS(d, v)}"><p>${d.fx || ''}</p></div>`;
    }
    let A = this.eng.act || []; if (typeof A === 'function') A = A(this.e);
    if (A.length) h += `<div class="acts">${A.map(([l], i) => `<button class="btn" data-act="${i}">${esc(l)}</button>`).join('')}</div>`;
    P.innerHTML = h; let tmr = null;
    P.querySelectorAll('[data-k]').forEach(inp => {
      const d = defs.find(x => x.k === inp.dataset.k);
      const upd = () => {
        let v = d.t === 'chk' ? inp.checked : d.t === 'sel' ? (isNaN(+inp.value) || inp.value === '' ? inp.value : +inp.value) : frS(d, inp.value);
        if (d.log) v = (d.int || d.st === 1) ? Math.round(v) : +H.fmt(v); /* counts (particles, words, ticks) stay whole numbers */ this.p[d.k] = v; const o = inp.parentElement.querySelector('output'); if (o) o.textContent = fmt(d, v);
        if (d.r || WORLD_KEYS.includes(d.k)) { clearTimeout(tmr); tmr = setTimeout(() => this.reset(), 220); } else if (this.eng.set) this.eng.set(this.e, d.k, v);
      };
      inp.addEventListener('input', upd); inp.addEventListener('change', upd);
    });
    P.querySelectorAll('[data-act]').forEach(b => b.addEventListener('click', () => { const f = A[+b.dataset.act][1]; try { f(this.e, this); } catch (err) { this.fail(err); } this.draw(); this.readout(); }));
  }
  destroy() { this.dead = true; cancelAnimationFrame(this.raf); this.ro && this.ro.disconnect(); this.io && this.io.disconnect(); }
}
H.Host = Host;

/* ---------------- concept minis ---------------- */
function startMinis(root) {
  stopMinis();
  root.querySelectorAll('.mini canvas').forEach(cv => {
    const def = H.MINI[cv.dataset.mini]; if (!def) return; const o = { cv, def, vis: false, t0: performance.now() - Math.random() * 3000, st: {} }; minis.push(o);
  });
  miniObs = new IntersectionObserver(es => es.forEach(x => { const o = minis.find(m => m.cv === x.target); if (o) o.vis = x.isIntersecting; }));
  minis.forEach(o => miniObs.observe(o.cv));
  let f = 0; const pal0 = { p: H.pal() };
  const loop = () => {
    if (!minis.length) return; requestAnimationFrame(loop); f++; if (f % 60 === 0 || H.palDirty) { pal0.p = H.pal(); H.palDirty = false; if (RM) minis.forEach(o => { o.drawn = false; }); }
    for (const o of minis) {
      if (!o.vis && o.drawn) continue; if (RM && o.drawn) continue;
      const r = o.cv.getBoundingClientRect(); if (r.width < 10) continue; const d = Math.min(2, devicePixelRatio || 1);
      if (o.cv.width !== Math.round(r.width * d)) { o.cv.width = Math.round(r.width * d); o.cv.height = Math.round(r.height * d); }
      const c = o.cv.getContext('2d'); c.setTransform(d, 0, 0, d, 0, 0); c.clearRect(0, 0, r.width, r.height);
      const t = RM ? 2.5 : (performance.now() - o.t0) / 1000;
      try { o.def.draw({ ctx: c, W: r.width, H: r.height, c: pal0.p }, t, o.st); } catch (err) { console.error(err); o.vis = false; }
      o.drawn = true;
    }
  };
  requestAnimationFrame(loop);
}
function stopMinis() { minis = []; if (miniObs) miniObs.disconnect(); miniObs = null; }

/* ---------------- maths ---------------- */
function renderMath(root) {
  root.querySelectorAll('.tex').forEach(el => {
    const t = el.dataset.tex;
    if (window.katex) { try { el.innerHTML = katex.renderToString(t, { displayMode: true, throwOnError: false, strict: 'ignore' }); return; } catch (e) { /* fall through */ } }
    el.innerHTML = `<code>${esc(t)}</code>`;
  });
}
window.addEventListener('load', () => { const m = $('#main'); if (m) renderMath(m); });

/* ---------------- navigation ---------------- */
function buildNav() {
  const list = $('#list'); let h = '', s = '<option value="sandbox">Maze sandbox</option>';
  for (const c of H.CAT) {
    h += `<div class="cat" data-c="${c.id}"><h3>${c.id}. ${esc(c.name)}</h3>${c.ms.map(m => `<a href="#${m.id}" data-id="${m.id}" data-s="${esc((m.n + ' ' + (m.aka || '') + ' ' + c.name).toLowerCase())}"><span>${code(m)}</span>${esc(m.n)}</a>`).join('')}</div>`;
    s += `<optgroup label="${c.id}. ${esc(c.name)}">${c.ms.map(m => `<option value="${m.id}">${code(m)} ${esc(m.n)}</option>`).join('')}</optgroup>`;
  }
  list.innerHTML = h; $('#msel').innerHTML = s;
  $('#msel').addEventListener('change', ev => { location.hash = ev.target.value; });
  $('#q').addEventListener('input', ev => {
    const q = ev.target.value.trim().toLowerCase();
    list.querySelectorAll('.cat').forEach(c => { let any = false; c.querySelectorAll('a').forEach(a => { const ok = !q || a.dataset.s.includes(q); a.classList.toggle('hide', !ok); any = any || ok; }); c.style.display = any ? '' : 'none'; });
  });
}
function mark(id) {
  document.querySelectorAll('#list a, #sblink').forEach(a => a.removeAttribute('aria-current'));
  const a = id === 'sandbox' ? $('#sblink') : $(`#list a[data-id="${id}"]`); if (a) { a.setAttribute('aria-current', 'page'); const nav = $('#nav'), r = a.getBoundingClientRect(); if (r.top < 0 || r.bottom > innerHeight) a.scrollIntoView({ block: 'center' }); }
  $('#msel').value = id;
}

/* ---------------- pages ---------------- */
function teardown() { if (host) host.destroy(); host = null; stopMinis(); }
function methodPage(m) {
  teardown(); const c = H.CAT.find(x => x.id === m.cat), all = H.M, i = all.indexOf(m), pv = all[i - 1], nx = all[i + 1];
  const main = $('#main');
  main.innerHTML = `<div class="crumb">${c.id}. ${esc(c.name)} · ${code(m)}${m.aka ? ' · ' + esc(m.aka) : ''}</div><h1>${esc(m.n)}</h1><p class="sum">${m.s}</p>
  <section class="inst"><div class="stage" id="stage"></div><div class="panel" id="panel"></div></section>
  ${m.note ? `<p class="note">${m.note}</p>` : ''}
  <section class="cols"><div class="blk"><h2>How it works</h2>${m.th}<h3>Procedure</h3><ol>${(m.st || []).map(x => `<li>${x}</li>`).join('')}</ol></div>
  <div class="blk"><h2>Maths</h2>${(m.mx || []).map(([l, t]) => `<div class="fx"><span>${esc(l)}</span><div class="tex" data-tex="${esc(t)}"></div></div>`).join('')}</div></section>
  ${m.mi && m.mi.length ? `<section class="blk" style="margin-top:16px"><h2>Concepts at a glance</h2><div class="minis">${m.mi.filter(k => H.MINI[k]).map(k => `<figure class="mini" style="margin:0"><div class="mc"><canvas data-mini="${k}" aria-label="${esc(H.MINI[k].title)}"></canvas></div><h4>${esc(H.MINI[k].title)}</h4><p>${H.MINI[k].cap}</p></figure>`).join('')}</div></section>` : ''}
  ${m.lib && m.lib.length ? `<section class="blk" style="margin-top:16px"><h2>Tuning in real implementations</h2><div class="scroll"><table><thead><tr><th>Parameter</th><th>Effect of changing it</th></tr></thead><tbody>${m.lib.map(([k, v]) => `<tr><td><code>${esc(k).replace(/([_./:])(?=[A-Za-z])|([a-z])(?=[A-Z])/g, '$1$2<wbr>')}</code></td><td>${v}</td></tr>`).join('')}</tbody></table></div></section>` : ''}
  <nav class="pn">${pv ? `<a href="#${pv.id}"><span>Previous · ${code(pv)}</span>${esc(pv.n)}</a>` : '<span></span>'}${nx ? `<a href="#${nx.id}" style="text-align:right"><span>Next · ${code(nx)}</span>${esc(nx.n)}</a>` : ''}</nav>`;
  renderMath(main); host = new Host($('#stage'), $('#panel'), m, m.seed ? { seed: m.seed } : {}); startMinis(main);
  document.title = `${m.n} · SLAM animation hub`; mark(m.id);
}
let sb = { id: null, cols: 9, rows: 7, braid: 0.25, drive: 'auto', seed: 11 };
function sandboxPage() {
  teardown(); const main = $('#main'); const opts = H.M.filter(m => H.E[m.e] && H.E[m.e].sim && H.E[m.e].sb !== false && m.sb !== false);
  if (!sb.id || !opts.find(m => m.id === sb.id)) sb.id = (opts.find(m => m.id === 'mcl') || opts[0]).id;
  main.innerHTML = `<div class="crumb">Play area</div><h1>Maze sandbox</h1><p class="sum">Generate a random maze, drive the robot yourself or let it explore, and swap in any of the ${opts.length} maze-based methods to see how each one copes with the same world.</p>
  <section class="inst"><div class="stage" id="stage"></div><div class="panel"><h2>Maze and driving</h2>
  <div class="prm"><label for="sb-m">Method</label><select id="sb-m">${H.CAT.map(c => { const ms = c.ms.filter(m => opts.includes(m)); return ms.length ? `<optgroup label="${c.id}. ${esc(c.name)}">${ms.map(m => `<option value="${m.id}"${m.id === sb.id ? ' selected' : ''}>${code(m)} ${esc(m.n)}</option>`).join('')}</optgroup>` : ''; }).join('')}</select><p><a href="#${sb.id}" id="sb-more">Theory, maths and tuning notes for this method</a></p></div>
  <div class="prm" id="sb-drive"><label>Driving</label><div class="seg" role="group" aria-label="Driving mode"><button data-d="auto">Auto tour</button><button data-d="frontier">Frontier explore</button><button data-d="keys">Arrow keys</button><button data-d="goal">Click a goal</button></div><p>Auto tour follows every corridor of the true maze, then wanders. Frontier explore builds its own map and drives to the nearest edge of the unknown (orange ring), as in <a href="#frontier">frontier-based exploration</a>, then wanders once nothing is left. Arrow keys or WASD drive directly once the canvas has focus. Clicking the maze plans a path there.</p></div>
  <div class="prm"><label for="sb-c">Maze width <output>${sb.cols} cells</output></label><input type="range" id="sb-c" min="4" max="14" step="1" value="${sb.cols}"></div>
  <div class="prm"><label for="sb-r">Maze height <output>${sb.rows} cells</output></label><input type="range" id="sb-r" min="4" max="12" step="1" value="${sb.rows}"></div>
  <div class="prm"><label for="sb-b">Loops <output>${Math.round(sb.braid * 100)}%</output></label><input type="range" id="sb-b" min="0" max="1" step="0.05" value="${sb.braid}"><p>Removes dead ends to create loops. Loops give SLAM methods a chance to close the loop; a perfect maze (0%) has none.</p></div>
  <div id="sb-p"></div></div></section>
  <section style="margin-top:22px"><h2 style="font-size:22px;margin:0">All ${H.M.length} methods</h2><div class="idx">${H.CAT.map(c => `<div class="blk"><h2>${c.id}. ${esc(c.name)}</h2><p>${c.blurb}</p><ol>${c.ms.map(m => `<li><a href="#${m.id}">${esc(m.n)}</a></li>`).join('')}</ol></div>`).join('')}</div></section>`;
  const seg = main.querySelector('.seg'), setSeg = d => seg.querySelectorAll('button').forEach(b => b.classList.toggle('on', b.dataset.d === d));
  const make = () => {
    if (host) host.destroy(); const m = H.M.find(x => x.id === sb.id); $('#sb-more').href = '#' + m.id;
    host = new Host($('#stage'), $('#sb-p'), m, { seed: sb.seed, world: { cols: sb.cols, rows: sb.rows, braid: sb.braid, shape: 'maze' }, drive: sb.drive, onDrive: d => { sb.drive = d; setSeg(d); } });
    const nb = host.stage.querySelector('[data-a=new]'); nb.addEventListener('click', () => { sb.seed = host.seed; });
    $('#sb-drive').style.display = host.eng && host.eng.drive === false ? 'none' : '';
  };
  setSeg(sb.drive);
  seg.addEventListener('click', ev => { const b = ev.target.closest('button'); if (!b) return; sb.drive = b.dataset.d; setSeg(sb.drive); if (host && host.e && host.e.sim) { host.e.sim.mode = sb.drive === 'goal' ? 'goal' : sb.drive; if (sb.drive === 'auto') { const s = host.e.sim; s.route = s.w.bfs(s.w.cell(s.p.x, s.p.y), s.w.cell(s.p.x, s.p.y)); s.ri = 1; } if (sb.drive === 'goal' || sb.drive === 'frontier') { host.e.sim.route = []; host.e.sim.ri = 0; } } if (sb.drive === 'keys') host.cv.focus(); });
  $('#sb-m').addEventListener('change', ev => { sb.id = ev.target.value; make(); });
  const rng = (id, k, f, lab) => { const el = $(id); el.addEventListener('input', () => { sb[k] = +el.value; el.parentElement.querySelector('output').textContent = lab(sb[k]); clearTimeout(f.t); f.t = setTimeout(make, 250); }); };
  const fz = {}; rng('#sb-c', 'cols', fz, v => v + ' cells'); rng('#sb-r', 'rows', fz, v => v + ' cells'); rng('#sb-b', 'braid', fz, v => Math.round(v * 100) + '%');
  make(); document.title = 'SLAM animation hub'; mark('sandbox');
}
function route() {
  const id = decodeURIComponent(location.hash.slice(1));
  const m = H.M.find(x => x.id === id);
  if (m) methodPage(m); else sandboxPage();
  if (id) window.scrollTo(0, 0);
}
/* ---------------- colour themes ---------------- */
function setSkin(sk, save) {
  const root = document.documentElement; if (!H.SKINS.some(x => x[0] === sk)) sk = 'alu';
  if (sk === 'alu') delete root.dataset.skin; else root.dataset.skin = sk;
  if (save) { try { localStorage.setItem('slamhub-skin', sk); } catch (e) { /* storage unavailable */ } }
  document.querySelectorAll('.skins .sw').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.skin === sk)));
  const mb = $('#skinbtn'), nm = H.SKINS.find(x => x[0] === sk)[1]; if (mb) { mb.dataset.skin = sk; mb.setAttribute('aria-label', `Colour theme: ${nm}. Tap for the next one.`); mb.title = nm; }
  H.palDirty = true; if (host && !host.dead) { host.pal = H.pal(); host.draw(); }
}
document.querySelectorAll('.skins .sw').forEach(b => b.addEventListener('click', () => setSkin(b.dataset.skin, true)));
const sbtn = $('#skinbtn'); if (sbtn) sbtn.addEventListener('click', () => { const i = H.SKINS.findIndex(x => x[0] === H.skin()); setSkin(H.SKINS[(i + 1) % H.SKINS.length][0], true); });
setSkin(H.skin(), false);
buildNav(); route(); window.addEventListener('hashchange', route);
// in "Arrow keys" mode the sandbox listens to the whole page; in the other modes only the focused canvas does, so the arrows still scroll the page
window.addEventListener('keydown', ev => { if (!host || !host.e || !host.e.sim || host.e.sim.mode !== 'keys' || ev.target === host.cv || location.hash.slice(1) && location.hash !== '#sandbox') return; if (/INPUT|SELECT|TEXTAREA/.test(document.activeElement && document.activeElement.tagName)) return; host.key(ev, true); });
window.addEventListener('keyup', ev => { if (host && host.e && host.e.sim && ev.target !== host.cv) host.key(ev, false); });
// test hook: run a method headless for n steps
H.test = (id, n = 200) => { const m = H.M.find(x => x.id === id); if (!m) return 'missing ' + id; history.replaceState(null, '', '#' + id); route(); const h = host; h.play = false; const t0 = performance.now(); for (let i = 0; i < n && !h.err; i++) h.tick(); const t1 = performance.now(); h.draw(); h.readout(); return { id, err: h.err, ms: +((t1 - t0) / n).toFixed(2), stats: (h.eng.stats ? h.eng.stats(h.e) : []).map(x => x.join(': ')).join(' | ') }; };
H.tickHost = (n = 150) => { const h = host; if (!h) return { err: 'no host' }; h.play = false; const t0 = performance.now(); for (let i = 0; i < n && !h.err; i++) h.tick(); const ms = (performance.now() - t0) / n; h.draw(); h.readout(); return { err: h.err || null, ms: +ms.toFixed(2) }; };
})();
// experiment hook: run an engine without the page
H.run = (en, params, seed = 1, n = 300) => { const eng = H.E[en], p = Object.assign({}, eng.P, params), e = { p, seed, r: H.rng(seed * 977 + 1), t: 0 }; if (eng.sim || eng.world) { const wo = {}; for (const k of ['cols', 'rows', 'braid', 'lm', 'open', 'shape', 'feat']) if (p[k] !== undefined) wo[k] = p[k]; e.w = new H.World(seed, wo); if (eng.sim) e.sim = new H.Sim(e.w, seed, { speed: p.speed }); } eng.init(e); for (let i = 0; i < n; i++) { eng.step(e); e.t++; } return e; };
