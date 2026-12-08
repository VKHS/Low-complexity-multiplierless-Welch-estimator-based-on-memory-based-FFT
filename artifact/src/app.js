/* Results page of the Welch estimator: renders the build record (evidence.json) and the vector files,
   and re-runs in the browser the checks that can run there.  Text from the data is always inserted
   with textContent. */
(() => {
'use strict';

const EV = JSON.parse(document.getElementById('evidence').textContent);
const VEC = JSON.parse(document.getElementById('vectors').textContent);
const FPGA = JSON.parse(document.getElementById('fpga').textContent);
if (FPGA) {                                         // measured Vivado figures present: the pending claim is no longer pending
  const c = EV.claims.find((x) => x.basis === 'pending');
  if (c) {
    c.basis = 'measured';
    c.claim = `Vivado results of this repository's RTL (${FPGA.device}, ${FPGA.tool}; ${FPGA.config}): ${FPGA.dsp} DSP, ${FPGA.lut} LUT, ${FPGA.ff} FF, ${Math.round(FPGA.fmax_mhz)} MHz maximum clock, ${FPGA.power_mw} mW.`;
    c.evidence = 'artifact/data/fpga_measured.json, read from the Vivado reports';
  }
}
const SVGNS = 'http://www.w3.org/2000/svg';
const MODES = ['paper', 'fine'];
const MODE_NAME = { paper: "paper's constants", fine: 'fine constants' };
const MODE_CLS = { paper: '1', fine: '2' };
/* ---------------------------------------------------------------- DOM helpers ---------- */
function put(e, props, kids) {
  for (const [k, v] of Object.entries(props || {})) {
    if (v === false || v === null || v === undefined) continue;
    if (k === 'class') e.setAttribute('class', v);
    else if (k === 'text') e.textContent = v;
    else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else e.setAttribute(k, v === true ? '' : String(v));
  }
  for (const kid of kids.flat(Infinity)) {
    if (kid === null || kid === undefined || kid === false) continue;
    e.append(kid instanceof Node ? kid : document.createTextNode(String(kid)));
  }
  return e;
}
const h = (tag, props, ...kids) => put(document.createElement(tag), props, kids);
const sv = (tag, props, ...kids) => put(document.createElementNS(SVGNS, tag), props, kids);
const $ = (id) => document.getElementById(id);

const fx = (x, d = 2) => Number(x).toFixed(d);
const int = (x) => Number(x).toLocaleString('en-US');
const pct = (x, d = 0) => `${(100 * x).toFixed(d)} %`;
const sci = (x) => Number(x).toExponential(2);
const sign = (x, d = 2) => (x >= 0 ? '+' : '−') + Math.abs(x).toFixed(d);
const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
const pow10 = (v) => `10${String(Math.round(Math.log10(v))).split('').map((c) => SUP[c]).join('')}`;

const ICONS = {
  check: 'M3 8.5l3.3 3.3L13 4.6',
  cross: 'M4 4l8 8M12 4l-8 8',
  built: 'M3.5 3.5h9v9h-9z',
  live: 'M5 3.2l7.2 4.8L5 12.8z',
  ci: 'M8 3a5 5 0 100 10A5 5 0 008 3zM8 5.5V8l2 1.2',
  paper: 'M4.5 2.5h5l2.5 2.5v8.5h-7.5zM6.5 8h3.5M6.5 10.5h3.5',
  pending: 'M8 3a5 5 0 100 10A5 5 0 008 3zM8 5v3.2l2.2 1.3',
  run: 'M3 8a5 5 0 105-5',
};
function icon(name, fill) {
  return sv('svg', { viewBox: '0 0 16 16', 'aria-hidden': 'true' },
    sv('path', { d: ICONS[name], fill: fill ? 'currentColor' : 'none', stroke: 'currentColor',
                 'stroke-width': 1.7, 'stroke-linecap': 'round', 'stroke-linejoin': 'round' }));
}
const BASIS = {
  built: ['built', 'built here', false], live: ['live', 'live in this page', true],
  ci: ['ci', 'checked in CI', false], paper: ['paper', 'quoted from the paper', false],
  measured: ['built', 'measured with Vivado', true], pending: ['pending', 'pending', false],
};
function chip(kind, label) {
  const [ic, text, fill] = BASIS[kind];
  return h('span', { class: `chip ${kind}` }, icon(ic, fill), label || text);
}
function status(kind, text) {            // pass | fail | run | caught
  return h('span', { class: `st ${kind}` }, icon(kind === 'fail' ? 'cross' : kind === 'run' ? 'run' : 'check'), text);
}

/* ---------------------------------------------------------------- tooltip -------------- */
const tip = h('div', { class: 'tip', role: 'tooltip' });
document.body.append(tip);
function tipShow(x, y, head, rows) {
  tip.replaceChildren();
  if (head) tip.append(h('div', { class: 't-h', text: head }));
  for (const r of rows) {
    tip.append(h('div', { class: 't-r' },
      r.cls ? sv('svg', { width: 12, height: 4, 'aria-hidden': 'true' }, sv('line', { x1: 0, x2: 12, y1: 2, y2: 2, class: `ln ${r.cls}` })) : null,
      h('span', { text: r.name }), r.value !== undefined ? h('b', { text: r.value }) : null));
  }
  tip.classList.add('on');
  const w = tip.offsetWidth, hgt = tip.offsetHeight;
  let left = x + 14, top = y + 14;
  if (left + w > window.innerWidth - 8) left = x - w - 14;
  if (top + hgt > window.innerHeight - 8) top = y - hgt - 14;
  tip.style.left = `${Math.max(8, left)}px`;
  tip.style.top = `${Math.max(8, top)}px`;
}
const tipHide = () => tip.classList.remove('on');
const tipAtEl = (el, head, rows) => { const r = el.getBoundingClientRect(); tipShow(r.left + r.width / 2, r.top, head, rows); };

/* ---------------------------------------------------------------- scales and ticks ----- */
function niceStep(range, n) {
  const raw = range / n, p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p;
  return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
}
function ticksLinear(lo, hi, n) {
  const step = niceStep(hi - lo, n), out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9; v += step) out.push(Math.round(v / step) * step);
  return out;
}
const lin = (d0, d1, r0, r1) => (v) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);

/* ---------------------------------------------------------------- figure + card -------- */
function figure(draw, minW = 280) {
  const box = h('div', { class: minW > 280 ? 'fig scroll' : 'fig' });
  let last = 0;
  const render = () => {
    const w = Math.floor(box.clientWidth);
    if (w < 40 || w === last) return;
    last = w;
    box.replaceChildren(draw(Math.max(minW, w)));
  };
  if (typeof ResizeObserver !== 'undefined') new ResizeObserver(render).observe(box);
  else window.addEventListener('resize', render);
  box.render = () => { last = 0; render(); };
  requestAnimationFrame(render);
  return box;
}
function tableEl(t, cls) {
  const ths = t.head.map((c, i) => h('th', { class: t.num && t.num.includes(i) ? 'n' : '' }, c));
  const rows = t.rows.map((r) => h('tr', { class: r.hl ? 'hl' : '' },
    (r.cells || r).map((c, i) => h('td', { class: t.num && t.num.includes(i) ? 'n' : '' }, c))));
  return h('div', { class: 'tw' }, h('table', { class: cls || '' }, h('thead', {}, h('tr', {}, ths)), h('tbody', {}, rows)));
}
/* card({title, sub, legend:[{cls,text,kind}], fig, table, note}) */
function card(o) {
  const body = o.fig || h('div');
  let view = null;
  const kids = [];
  const head = h('header', {}, h('div', {}, h('h3', { text: o.title }), o.sub ? h('div', { class: 'sub', text: o.sub }) : null));
  if (o.table && o.fig) {
    const btn = h('button', { class: 'btn', type: 'button', 'aria-pressed': 'false' }, 'Table view');
    view = tableEl(o.table);
    view.hidden = true;
    btn.addEventListener('click', () => {
      const on = btn.getAttribute('aria-pressed') !== 'true';
      btn.setAttribute('aria-pressed', String(on));
      btn.textContent = on ? 'Chart view' : 'Table view';
      view.hidden = !on;
      body.hidden = on;
      if (!on && body.render) body.render();
    });
    head.append(btn);
  }
  kids.push(head);
  if (o.legend) {
    kids.push(h('div', { class: 'legend' }, o.legend.map((l) => h('span', {},
      h('i', { class: `${l.kind || ''}`, style: l.kind ? `background:${l.color || 'var(--ink-2)'}` : `border-top-color:${l.color || 'var(--ink-2)'}${l.dash ? ';border-top-style:dashed' : ''}` }, null),
      l.text))));
  }
  kids.push(body);
  if (view) kids.push(view);
  if (o.extra) kids.push(o.extra);
  if (o.note) kids.push(h('p', { class: 'note' }, o.note));
  return h('div', { class: 'card', id: o.id }, kids);
}
const legendKey = (cls, text, kind, dash) => ({ text, kind, dash, color: cls === 'g' ? 'var(--ink-2)' : cls === 'k' ? 'var(--ink)' : `var(--s${cls})` });

/* ---------------------------------------------------------------- chart primitives ----- */
function axes(svg, g) {
  /* g: {x0, x1, y0, y1 (pixel box), xt:[{v,label}], yt:[{v,label}], sx, sy, xTitle, yTitle} */
  for (const t of g.yt) {
    const y = g.sy(t.v);
    svg.append(sv('line', { x1: g.x0, x2: g.x1, y1: y, y2: y, class: 'gridline' }),
               sv('text', { x: g.x0 - 8, y: y + 4, 'text-anchor': 'end', class: 'chart-text', text: t.label }));
  }
  svg.append(sv('line', { x1: g.x0, x2: g.x1, y1: g.y1, y2: g.y1, class: 'axisline' }));
  for (const t of g.xt) {
    svg.append(sv('text', { x: g.sx(t.v), y: g.y1 + 18, 'text-anchor': 'middle', class: 'chart-text', text: t.label }));
  }
  if (g.xTitle) svg.append(sv('text', { x: (g.x0 + g.x1) / 2, y: g.y1 + 36, 'text-anchor': 'middle', class: 'chart-text', text: g.xTitle }));
  if (g.yTitle) svg.append(sv('text', { x: g.x0 - 8, y: g.y0 - 10, 'text-anchor': 'start', class: 'chart-text', text: g.yTitle }));
}

/* Line chart over a shared categorical/numeric x list.
   o: {xs, series:[{name, cls, values, width?, label?}], y:{min,max,fmt}, xTitle, yTitle, height, refs:[{y,label,cls}], xFmt, valFmt} */
function lineChart(o) {
  return (W) => {
    const H = o.height || 320, wide = W >= 560;
    const m = { l: 48, r: wide ? (o.rightPad || 112) : 14, t: 26, b: 44 };
    const x0 = m.l, x1 = W - m.r, y0 = m.t, y1 = H - m.b;
    const sx = lin(o.xs[0], o.xs[o.xs.length - 1], x0 + 6, x1 - 6), sy = lin(o.y.min, o.y.max, y1, y0);
    const svg = sv('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': o.aria || o.yTitle || 'chart', tabindex: 0 });
    axes(svg, {
      x0, x1, y0, y1, sx, sy, xTitle: o.xTitle, yTitle: o.yTitle,
      xt: o.xs.map((v) => ({ v, label: (o.xFmt || String)(v) })),
      yt: ticksLinear(o.y.min, o.y.max, 6).map((v) => ({ v, label: (o.y.fmt || String)(v) })),
    });
    for (const r of o.refs || []) {
      const right = r.side === 'r';
      svg.append(sv('line', { x1: x0, x2: x1, y1: sy(r.y), y2: sy(r.y), class: `ref ${r.cls}` }),
                 sv('text', { x: right ? x1 - 6 : x0 + 6, y: sy(r.y) - 5, 'text-anchor': right ? 'end' : 'start', class: 'chart-text', text: wide || !r.short ? r.label : r.short }));
    }
    for (const s of o.series) {
      const pts = s.values.map((v, i) => [sx(o.xs[i]), sy(v)]);
      svg.append(sv('polyline', { points: pts.map((p) => p.join(',')).join(' '), class: `ln ${s.cls}${s.dash ? ' dash' : ''}`, style: s.width ? `stroke-width:${s.width}` : null }));
      if (!s.noMarkers) for (const p of pts) svg.append(sv('circle', { cx: p[0], cy: p[1], r: 4, class: `${s.cls.replace('c', 'f')} ring` }));
      if (wide && s.label !== false) {
        const e = pts[pts.length - 1];
        svg.append(sv('text', { x: e[0] + 10, y: e[1] + 4, class: 'chart-text ink b', text: s.label || s.name }));
      }
    }
    const cross = sv('line', { y1: y0, y2: y1, class: 'cross', visibility: 'hidden' });
    svg.append(cross);
    let cur = -1;
    const show = (i, ev, el) => {
      cur = i;
      cross.setAttribute('x1', sx(o.xs[i])); cross.setAttribute('x2', sx(o.xs[i])); cross.setAttribute('visibility', 'visible');
      const rows = o.tipRows ? o.tipRows(i) : o.series.map((s) => ({ name: s.name, cls: s.cls, value: (o.valFmt || String)(s.values[i]) }));
      const head = `${o.xTitle ? o.xTitle + ' ' : ''}${(o.xFmt || String)(o.xs[i])}`;
      if (ev) tipShow(ev.clientX, ev.clientY, head, rows); else tipAtEl(svg, head, rows);
    };
    const hide = () => { cross.setAttribute('visibility', 'hidden'); tipHide(); cur = -1; };
    const hit = sv('rect', { x: x0, y: y0, width: x1 - x0, height: y1 - y0, class: 'hit' });
    hit.addEventListener('pointermove', (ev) => {
      const r = svg.getBoundingClientRect(), px = ev.clientX - r.left;
      let best = 0, bd = 1e9;
      o.xs.forEach((v, i) => { const d = Math.abs(sx(v) - px); if (d < bd) { bd = d; best = i; } });
      show(best, ev);
    });
    hit.addEventListener('pointerleave', hide);
    svg.append(hit);
    svg.addEventListener('keydown', (ev) => {
      if (ev.key === 'ArrowRight') show(Math.min(o.xs.length - 1, cur + 1), null);
      else if (ev.key === 'ArrowLeft') show(Math.max(0, cur < 0 ? 0 : cur - 1), null);
      else if (ev.key === 'Escape') hide();
      else return;
      ev.preventDefault();
    });
    svg.addEventListener('blur', hide);
    return svg;
  };
}

/* Grouped columns: o: {cats, series:[{name,cls,values}], y:{min,max,fmt}, yTitle, height, valFmt, catTitle} */
function groupedBars(o) {
  return (W) => {
    const H = o.height || 300, m = { l: 52, r: 14, t: 26, b: 44 };
    const x0 = m.l, x1 = W - m.r, y0 = m.t, y1 = H - m.b;
    const sy = lin(o.y.min, o.y.max, y1, y0);
    const slot = (x1 - x0) / o.cats.length, n = o.series.length;
    const bw = Math.min(16, Math.max(6, (slot - 14) / n - 2)), gap = 2;
    const svg = sv('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': o.aria || o.yTitle });
    axes(svg, { x0, x1, y0, y1, sx: (i) => x0 + slot * (i + 0.5), sy, yTitle: o.yTitle, xt: o.cats.map((c, i) => ({ v: i, label: c })), xTitle: o.catTitle,
                yt: ticksLinear(o.y.min, o.y.max, 5).map((v) => ({ v, label: (o.y.fmt || String)(v) })) });
    o.cats.forEach((c, i) => {
      const cx = x0 + slot * (i + 0.5), gw = n * bw + (n - 1) * gap;
      o.series.forEach((s, j) => {
        const v = s.values[i], top = sy(Math.max(o.y.min, v)), bx = cx - gw / 2 + j * (bw + gap), r = Math.min(4, bw / 2, y1 - top);
        const d = `M${bx},${y1}V${top + r}Q${bx},${top} ${bx + r},${top}H${bx + bw - r}Q${bx + bw},${top} ${bx + bw},${top + r}V${y1}Z`;
        svg.append(sv('path', { d, class: s.cls.replace('c', 'f') }));
      });
      const band = sv('rect', { x: cx - slot / 2, y: y0, width: slot, height: y1 - y0, class: 'hit mark', tabindex: 0, 'aria-label': `${c}: ` + o.series.map((s) => `${s.name} ${(o.valFmt || String)(s.values[i])}`).join(', ') });
      const rows = o.series.map((s) => ({ name: s.name, cls: s.cls, value: (o.valFmt || String)(s.values[i]) }));
      band.addEventListener('pointermove', (ev) => tipShow(ev.clientX, ev.clientY, c, rows));
      band.addEventListener('pointerleave', tipHide);
      band.addEventListener('focus', () => tipAtEl(band, c, rows));
      band.addEventListener('blur', tipHide);
      svg.append(band);
    });
    return svg;
  };
}

/* Scatter with a nearest-point hit layer.  o: {points:[{x,y,cls,r,shape,label,tip:{head,rows}}], x:{min,max,fmt,log}, y:{min,max,fmt,log}, ...} */
function scatter(o) {
  return (W) => {
    const H = o.height || 340, m = { l: 58, r: 16, t: 26, b: 46 };
    const x0 = m.l, x1 = W - m.r, y0 = m.t, y1 = H - m.b;
    const f = (a) => (a.log ? Math.log10 : (v) => v);
    const sx = lin(f(o.x)(o.x.min), f(o.x)(o.x.max), x0 + 6, x1 - 6), sy = lin(f(o.y)(o.y.min), f(o.y)(o.y.max), y1, y0);
    const px = (v) => sx(f(o.x)(v)), py = (v) => sy(f(o.y)(v));
    const svg = sv('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': o.aria || o.yTitle });
    const yt = o.y.log
      ? Array.from({ length: Math.log10(o.y.max / o.y.min) + 1 }, (_, i) => o.y.min * Math.pow(10, i)).map((v) => ({ v, label: o.y.fmt(v) }))
      : ticksLinear(o.y.min, o.y.max, 5).map((v) => ({ v, label: o.y.fmt(v) }));
    axes(svg, { x0, x1, y0, y1, sx: px, sy: py, xTitle: o.xTitle, yTitle: o.yTitle, xt: ticksLinear(o.x.min, o.x.max, 8).map((v) => ({ v, label: o.x.fmt(v) })), yt });
    for (const l of o.lines || []) {
      svg.append(sv('polyline', { points: l.pts.map((p) => `${px(p[0])},${py(p[1])}`).join(' '), class: `ln ${l.cls}`, style: 'stroke-width:1.5' }));
    }
    const pts = o.points.map((p) => ({ ...p, X: px(p.x), Y: py(p.y) }));
    for (const p of pts.filter((q) => !q.top)) svg.append(markOf(p));
    for (const p of pts.filter((q) => q.top)) svg.append(markOf(p));
    for (const p of pts.filter((q) => q.label)) {
      svg.append(sv('text', { x: p.X + (p.dx ?? 10), y: p.Y + (p.dy ?? 4), class: 'chart-text ink b', 'text-anchor': p.anchor || 'start', text: p.label }));
    }
    const hit = sv('rect', { x: x0, y: y0, width: x1 - x0, height: y1 - y0, class: 'hit' });
    const ring = sv('circle', { r: 9, fill: 'none', class: 'ci-ink', 'stroke-width': 1.5, visibility: 'hidden', 'pointer-events': 'none' });
    hit.addEventListener('pointermove', (ev) => {
      const r = svg.getBoundingClientRect(), qx = ev.clientX - r.left, qy = ev.clientY - r.top;
      let best = null, bd = 1e9;
      for (const p of pts) { const d = (p.X - qx) ** 2 + (p.Y - qy) ** 2; if (d < bd) { bd = d; best = p; } }
      if (best && bd < 40 * 40) {
        ring.setAttribute('cx', best.X); ring.setAttribute('cy', best.Y); ring.setAttribute('visibility', 'visible');
        tipShow(ev.clientX, ev.clientY, best.tip.head, best.tip.rows);
      } else { ring.setAttribute('visibility', 'hidden'); tipHide(); }
    });
    hit.addEventListener('pointerleave', () => { ring.setAttribute('visibility', 'hidden'); tipHide(); });
    svg.append(ring, hit);
    return svg;
  };
  function markOf(p) {
    if (p.shape === 'diamond') {
      const r = p.r || 6;
      return sv('path', { d: `M${p.X},${p.Y - r}L${p.X + r},${p.Y}L${p.X},${p.Y + r}L${p.X - r},${p.Y}Z`, class: `${p.fill || 'fi'} ring` });
    }
    return sv('circle', { cx: p.X, cy: p.Y, r: p.r || 4, class: `${p.fill || 'fg'} ring`, style: p.opacity ? `opacity:${p.opacity}` : null });
  }
}


/* ================================================================================= data */
const MAN = JSON.parse(VEC['manifest.json']);
const SETS = Object.keys(MAN.sets);
const LANES = Object.keys(MAN.lanes);
const CP = Model.constants();
const LIVE = { hashes: null, consts: null, lanes: null, sets: null, faults: null, ms: 0 };
const tick = () => new Promise((r) => setTimeout(r, 0));
const code = (t) => h('code', { text: t });
const nice = (name) => String(name).replace(/_/g, ' ');
const mn = (t) => String(t).replace(/-/g, '−');
const fxm = (x, d) => mn(fx(x, d));
const countBasis = (b) => EV.claims.filter((c) => c.basis === b).length;
const cfgOf = (n) => { const e = MAN.sets[n]; return { w: e.w, mode: e.mode, window: e.window, log2k: e.log2k }; };
const SIG = { ecog_like: 'ECoG-like', fnirs_like: 'fNIRS-like', pink: 'pink noise', white: 'white noise', tones: 'three tones',
              brown: 'brown noise', ar2: 'AR(2)' };
const WIN_NAME = { rect: 'rectangular', hann: 'Hann', hamming: 'Hamming', blackman: 'Blackman' };
const LIVE_OF = { C1: 'sets' };

async function runLive(progress) {
  const t0 = performance.now();
  progress('hashing the vector files');
  await tick();
  LIVE.hashes = [];
  for (const n of SETS) {
    for (const k of ['in', 'out']) {
      const file = `${n}_${k}.txt`, got = Sha256.hex(VEC.sets[n][k]), want = MAN.sets[n].files[file];
      LIVE.hashes.push({ file, ok: got === want, got });
    }
  }
  for (const m of LANES) {
    const got = Sha256.hex(VEC.lanes[m]);
    LIVE.hashes.push({ file: MAN.lanes[m].file, ok: got === MAN.lanes[m].sha256, got });
  }
  progress('recomputing the constants');
  await tick();
  const ec = EV.constants, cons = [];
  for (const m of MODES) {
    cons.push({ what: `normalisers N₀..N₈, ${MODE_NAME[m]}`, ok: CP.N[m].every((v, r) => v === ec.sets[m].rows[r].N) });
    const worst = Math.max(...ec.sets[m].rows.map((r, i) => Math.abs(Model.rotationError(m, i, CP) - r.rotation_error)));
    cons.push({ what: `rotation errors, ${MODE_NAME[m]}`, ok: worst < 1e-6, detail: `largest difference ${sci(worst)}` });
  }
  cons.push({ what: 'FD taps c₀..c₃', ok: CP.fd.every((v, i) => v === ec.fd_c[i]) });
  if (ec.mult) cons.push({ what: 'multiplier lane: cos, sin(rπ/32) coefficients and taps', ok: CP.coef.every(([c, s], i) => c === ec.mult.rom[i][0] && s === ec.mult.rom[i][1]) });
  if (ec.cordic) cons.push({ what: `CORDIC lane: angles, arctangents, gain K = ${CP.cordic.k}`, ok: CP.cordic.theta.every((v, i) => v === ec.cordic.theta[i]) &&
    CP.cordic.atan.every((v, i) => v === ec.cordic.atan[i]) && CP.cordic.k === ec.cordic.k && CP.cordic.ni === ec.cordic.ni && CP.cordic.g === ec.cordic.guard });
  cons.push({ what: 'window taps h₀, h₁, h₂ of the four windows', ok: Model.WINDOWS.every((w) => CP.win[w].every((v, i) => v === ec.win_h[w][i])) });
  LIVE.consts = cons;
  progress('lane products');
  await tick();
  LIVE.lanes = LANES.map((m) => ({ mode: m, ...Model.laneCheck(m, VEC.lanes[m], CP) }));
  LIVE.sets = {};
  for (const n of SETS) {
    progress(`replaying ${n}`);
    await tick();
    LIVE.sets[n] = Model.replay(cfgOf(n), VEC.sets[n].in, VEC.sets[n].out, CP);
  }
  LIVE.faults = [];
  for (const f of Model.FAULTS) {
    progress(`fault: ${f.name}`);
    await tick();
    const caught = SETS.filter((n) => !Model.replay(cfgOf(n), VEC.sets[n].in, VEC.sets[n].out, CP, f.f).pass);
    LIVE.faults.push({ ...f, caughtBy: caught, caught: caught.length > 0 });
  }
  LIVE.ms = performance.now() - t0;
}
const allPass = () => LIVE.sets && SETS.every((n) => LIVE.sets[n].pass) && LIVE.hashes.every((x) => x.ok) &&
  LIVE.consts.every((x) => x.ok) && LIVE.lanes.every((x) => x.pass) && LIVE.faults.every((x) => x.caught);

/* ---- hero -------------------------------------------------------------------------------- */
function renderHero() {
  const P = EV.paper;
  $('cite').append(`${P.authors}. ${P.title}. ${P.journal} ${P.volume}(${P.issue}), ${P.article} (${P.year}). `,
    h('a', { href: `https://doi.org/${P.doi}`, rel: 'noopener' }, `doi:${P.doi}`));
  const words = SETS.reduce((s, n) => s + MAN.sets[n].n_out, 0);
  const num = h('div', { class: 'hero-num', text: '…' });
  const ys = EV.implementation.yosys;
  const fft = EV.fft.rows;
  const pl = (m) => { const v = fft.filter((r) => r.mode === m && r.w >= 16).map((r) => r.snr).sort((x, y) => x - y); const k = v.length >> 1; return v.length % 2 ? v[k] : (v[k - 1] + v[k]) / 2; };
  const tiles = [
    ['vec', '…', 'golden vector sets replayed in this browser, every word on its clock'],
    ['flt', '…', 'deliberate faults caught by the vectors'],
    ['dsp', ys ? `${Math.max(...ys.map((r) => r.DSP48E1))} DSP` : '–', 'in every Yosys build, W = 8 to 24'],
    ['clk', `${EV.schedule.chunk_clocks.hann}`, 'clocks per 64-sample chunk, one shared CCSSI lane'],
  ].map(([id, v, label]) => h('div', { class: 'stat' }, h('b', { id: `stat-${id}`, text: v }), h('span', { text: label })));
  $('hero').append(h('div', {}, num, h('div', { class: 'hero-cap', text: `of ${int(words)} PSD words reproduced bit for bit by a model written for this page` })), ...tiles);
  const nb = countBasis('built'), nc = countBasis('ci'), np = countBasis('paper'), nm = countBasis('measured'), nq = countBasis('pending');
  $('hero-lede').textContent = `${EV.claims.length} claims, each with its evidence: ${nb} computed in this build, ${nc} established by flows outside Python (RTL, HLS, Octave, Yosys), ${np} quoted from the paper${nm ? `, ${nm} measured with Vivado` : ''}${nq ? `, ${nq} pending (the repository's own Vivado figures, in red)` : ''}. FFT SNR: ${fx(pl('paper'), 1)} dB with Table 1, ${fx(pl('fine'), 1)} dB with the fine constants.`;
  return () => {
    const ok = SETS.filter((n) => LIVE.sets[n].pass);
    num.textContent = int(ok.reduce((s, n) => s + MAN.sets[n].n_out, 0));
    $('stat-vec').textContent = `${ok.length} / ${SETS.length}`;
    $('stat-flt').textContent = `${LIVE.faults.filter((f) => f.caught).length} / ${LIVE.faults.length}`;
  };
}

/* ---- claims ------------------------------------------------------------------------------ */
function renderClaims() {
  const host = $('claims-card');
  const tbody = h('tbody');
  const liveCells = [];
  let cur = 'all';
  const fill = () => {
    tbody.replaceChildren();
    liveCells.length = 0;
    for (const c of EV.claims.filter((x) => cur === 'all' || x.basis === cur)) {
      const pend = c.basis === 'pending';
      const chips = [BASIS[c.basis] ? chip(c.basis) : status('fail', c.basis)];
      if (LIVE_OF[c.id]) { const cell = h('span'); liveCells.push(cell); chips.push(cell); }
      tbody.append(h('tr', {},
        h('td', { class: 'nowrap', text: c.id }),
        h('td', { class: `claim${pend ? ' pending-ink' : ''}`, text: c.claim }),
        h('td', {}, h('div', { class: 'row' }, chips)),
        h('td', { class: 'small', 'data-label': 'Evidence', text: c.evidence })));
    }
    paint();
  };
  const paint = () => {
    for (const cell of liveCells) {
      cell.replaceChildren(LIVE.sets ? (SETS.every((n) => LIVE.sets[n].pass) ? chip('live', 'replayed here') : status('fail', 'replay failed')) : status('run', 'running'));
    }
  };
  const keys = ['all', 'built', 'ci', 'paper', 'measured', 'pending'].filter((k) => k === 'all' || countBasis(k) > 0);
  const buttons = keys.map((k) => h('button', { class: 'btn', type: 'button', 'aria-pressed': String(k === 'all') },
    `${k === 'all' ? 'All' : BASIS[k][1]} (${k === 'all' ? EV.claims.length : countBasis(k)})`));
  buttons.forEach((b, i) => b.addEventListener('click', () => {
    cur = keys[i];
    buttons.forEach((x) => x.setAttribute('aria-pressed', String(x === b)));
    fill();
  }));
  host.append(h('header', {}, h('div', {}, h('h3', { text: 'Claims' }), h('div', { class: 'sub', text: 'Filter by basis' })),
    h('div', { class: 'seg' }, buttons)),
    h('div', { class: 'tw' }, h('table', { class: 'fixed' },
      h('thead', {}, h('tr', {}, h('th', { text: 'ID' }), h('th', { text: 'Claim' }), h('th', { text: 'Basis' }), h('th', { text: 'Evidence' }))), tbody)));
  fill();
  return paint;
}

/* ---- re-run in this browser -------------------------------------------------------------- */
function renderVerify() {
  const body = $('verify-body');
  const prog = h('span', { class: 'muted', text: 'waiting' });
  const sets = h('div'), lanes = h('div'), hashes = h('div'), faults = h('div'), consts = h('div');
  const btn = h('button', { class: 'btn', type: 'button' }, 'Run again');
  body.append(
    h('div', { class: 'card' }, h('header', {}, h('div', {}, h('h3', { text: 'Golden vector sets, replayed by the page model' }),
      h('div', { class: 'sub' }, 'Every PSD word, its bin and the clock at which the RTL shows it. ', prog)), btn), sets),
    h('div', { class: 'grid2' },
      h('div', { class: 'card' }, h('header', {}, h('h3', { text: 'Vector files: SHA-256' })), hashes),
      h('div', { class: 'card' }, h('header', {}, h('h3', { text: 'Constants recomputed here, lane products' })), consts, lanes)),
    h('div', { class: 'card' }, h('header', {}, h('div', {}, h('h3', { text: 'Deliberate faults in the page model' }),
      h('div', { class: 'sub', text: 'Each fault must make at least one set fail; the RTL has its own fault injection (below, in Verification).' }))), faults));
  const fill = () => {
    if (!LIVE.sets) return;
    prog.textContent = `${allPass() ? 'all checks pass' : 'SOME CHECKS FAIL'} (${fx(LIVE.ms / 1000, 1)} s)`;
    sets.replaceChildren(tableEl({
      head: ['set', 'W', 'constants', 'window', 'K', 'samples', 'words', 'value errors', 'clock errors', ''],
      num: [1, 4, 5, 6, 7, 8],
      rows: SETS.map((n) => { const e = MAN.sets[n], r = LIVE.sets[n]; return [code(n), e.w, MODE_NAME[e.mode], WIN_NAME[e.window], 1 << e.log2k,
        int(r.samples), `${int(r.words)} / ${int(r.expected)}`, r.value, r.clock, status(r.pass ? 'pass' : 'fail', r.pass ? 'pass' : 'fail')]; }),
    }, 'compact'));
    const okh = LIVE.hashes.filter((x) => x.ok).length;
    hashes.replaceChildren(h('p', { class: 'note' }, status(okh === LIVE.hashes.length ? 'pass' : 'fail', `${okh} of ${LIVE.hashes.length} files`),
      ' have the digest recorded in vectors/manifest.json; the page hashes the bytes it embeds.'),
      tableEl({ head: ['file', 'SHA-256 (first 16 hex digits)', ''], rows: LIVE.hashes.map((x) => [code(x.file), code(x.got.slice(0, 16)), status(x.ok ? 'pass' : 'fail', x.ok ? 'match' : 'differs')]) }, 'compact'));
    consts.replaceChildren(tableEl({ head: ['recomputed in the page', ''], rows: LIVE.consts.map((x) => [x.what + (x.detail ? ` (${x.detail})` : ''), status(x.ok ? 'pass' : 'fail', x.ok ? 'equal' : 'differs')]) }, 'compact'));
    lanes.replaceChildren(tableEl({ head: ['lane file', 'products', 'wrong', ''], num: [1, 2], rows: LIVE.lanes.map((x) => [code(`lane_${x.mode}.txt`), int(x.n), x.bad, status(x.pass ? 'pass' : 'fail', x.pass ? 'exact' : 'fail')]) }, 'compact'));
    faults.replaceChildren(tableEl({ head: ['fault', 'sets that fail', ''], num: [1],
      rows: LIVE.faults.map((f) => [f.name, `${f.caughtBy.length} / ${SETS.length}`, status(f.caught ? 'caught' : 'fail', f.caught ? 'caught' : 'missed')]) }, 'compact'));
  };
  btn.addEventListener('click', () => run());
  return { prog, fill };
}

/* ---- accuracy ---------------------------------------------------------------------------- */
function renderAccuracy() {
  const body = $('accuracy-body');
  const A = EV.accuracy, F = EV.fft;
  const st = { sig: 'ecog_like' };
  const WS = [...new Set(A.rows.map((r) => r.w))].sort((a, b) => a - b);
  const plot = h('div');
  const paint = () => {
    const rows = (m) => WS.map((w) => A.rows.find((r) => r.signal === st.sig && r.mode === m && r.w === w));
    const series = MODES.flatMap((m) => [
      { name: `${MODE_NAME[m]}, against the float model`, cls: `c${MODE_CLS[m]}`, values: rows(m).map((r) => r.sqnr_float), label: m === 'paper' ? 'paper, float' : 'fine, float' },
      { name: `${MODE_NAME[m]}, against exact Welch`, cls: `c${MODE_CLS[m]}`, dash: true, values: rows(m).map((r) => r.sqnr_exact), label: false }]);
    const all = series.flatMap((s) => s.values);
    const lim = A.merge_only[st.sig];
    plot.replaceChildren(card({
      title: `PSD SQNR against the word length: ${SIG[st.sig]}`,
      sub: `Hann, K = ${A.k}, ${A.chunks} chunks; dashed: against exact Welch; the grey line is the merge limit (${fx(lim, 1)} dB)`,
      legend: [legendKey('1', MODE_NAME.paper), legendKey('2', MODE_NAME.fine), legendKey('g', 'against exact Welch', null, true)],
      fig: figure(lineChart({ xs: WS, series, y: { min: 0, max: Math.ceil((Math.max(...all) + 5) / 10) * 10, fmt: String },
        xTitle: 'W', yTitle: 'SQNR (dB)', refs: [{ y: lim, label: `merge limit ${fx(lim, 1)} dB`, cls: 'cg', side: 'r' }], valFmt: (v) => `${fx(v, 1)} dB` })),
      table: { head: ['W', ...series.map((s) => s.name)], num: [0, 1, 2, 3, 4], rows: WS.map((w, i) => [w, ...series.map((s) => fx(s.values[i], 1))]) },
    }));
  };
  const ctl = h('div', { class: 'ctl' }, seg('Signal', Object.keys(A.merge_only).map((s) => [s, SIG[s] || s]), st.sig, (v) => { st.sig = v; paint(); }));
  const fws = [...new Set(F.rows.map((r) => r.w))].sort((a, b) => a - b);
  const fseries = MODES.map((m) => ({ name: MODE_NAME[m], cls: `c${MODE_CLS[m]}`, values: fws.map((w) => F.rows.find((r) => r.mode === m && r.w === w).snr) }));
  const fftCard = card({ title: 'The 64-point FFT alone', sub: 'SNR of the bit-accurate FFT against FFT(x)/64; Table 1 rotations cap it',
    legend: [legendKey('1', MODE_NAME.paper), legendKey('2', MODE_NAME.fine)],
    fig: figure(lineChart({ xs: fws, series: fseries, y: { min: 0, max: 60, fmt: String }, xTitle: 'W', yTitle: 'SNR (dB)', valFmt: (v) => `${fx(v, 2)} dB` })),
    table: { head: ['W', ...fseries.map((s) => s.name)], num: [0, 1, 2], rows: fws.map((w, i) => [w, ...fseries.map((s) => fx(s.values[i], 2))]) } });
  /* FD filter: odd-bin SNR against taps on white noise, with the paper's Table 2 quoted */
  const FD = EV.fd, taps = FD.bound.map((r) => r.taps);
  const kinds = [['sinc', '1', 'sinc taps (hardware)'], ['exact', 'k', 'exact kernel, truncated'], ['lagrange', '3', 'Lagrange'], ['unidirectional', '2', 'one-sided']];
  const fdSeries = kinds.map(([k, c, name]) => ({ name, cls: `c${c}`, values: taps.map((t) => FD.white.find((r) => r.kind === k && r.taps === t).snr_odd) }));
  fdSeries.push({ name: 'energy bound', cls: 'cg', dash: true, noMarkers: true, values: FD.bound.map((r) => r.bound_db), label: 'bound' });
  const t2 = EV.paper.table2;
  const fdCard = card({ title: 'Half-bin (FD) filter: SNR of the odd bins against its taps', sub: 'White noise; the table also lists the paper’s Table 2 (quoted)',
    legend: [...kinds.map(([, c, name]) => legendKey(c, name)), legendKey('g', 'energy bound', null, true)],
    fig: figure(lineChart({ xs: taps, series: fdSeries, y: { min: 0, max: 20, fmt: String }, xTitle: 'taps', yTitle: 'SNR (dB)', valFmt: (v) => `${fx(v, 2)} dB` })),
    table: { head: ['taps', ...fdSeries.map((s) => s.name), 'paper, Table 2 (quoted)'], num: [0, 1, 2, 3, 4, 5, 6],
      rows: taps.map((t, i) => [t, ...fdSeries.map((s) => fx(s.values[i], 2)), t2.taps.includes(t) ? fx(t2.snr_db[t2.taps.indexOf(t)], 2) : '–']) },
    note: h('span', {}, 'On white noise no kernel comes more than 0.06 dB above the energy bound −10 log₁₀(1 − kept energy), the expected SNR of the truncated kernel; Table 2 of the paper reports ', h('b', { text: `${fx(Math.max(...t2.snr_db), 2)} dB` }), ' for 8 taps.') });
  const W_ = EV.windows.rows;
  const winCard = card({ title: 'Windows applied in the frequency domain', sub: 'Taps of the paper’s Table 3 as 14-bit integers; SQNR of the ECoG-like signal at W = 16',
    extra: tableEl({ head: ['window', 'taps', 'h₀, h₁, h₂', 'clocks per bin', 'highest side lobe', 'paper vs float', 'paper vs exact', 'fine vs float', 'fine vs exact'], num: [1, 3, 4, 5, 6, 7, 8],
      rows: W_.map((r) => [WIN_NAME[r.window], r.taps, r.taps_int.map(mn).join(', '), r.clocks_per_bin, `${fxm(r.highest_sidelobe_db_realised, 1)} dB`,
        fx(r.accuracy['ecog_like/paper/w16'].float, 1), fx(r.accuracy['ecog_like/paper/w16'].exact, 1), fx(r.accuracy['ecog_like/fine/w16'].float, 1), fx(r.accuracy['ecog_like/fine/w16'].exact, 1)]) }, 'compact') });
  const AV = EV.averaging;
  const avCard = card({ title: 'Averaging in the Save/Add unit', sub: `Spread (std/mean) of a PSD bin, white noise, W = ${AV.w}; Welch's formula for Hann, 50 % overlap`,
    legend: [legendKey('k', 'exact Welch'), legendKey('1', 'hardware'), legendKey('g', 'formula', null, true)],
    fig: figure(lineChart({ xs: AV.rows.map((_, i) => i), xFmt: (i) => String(AV.rows[i].k), series: [
      { name: 'exact Welch', cls: 'ck', values: AV.rows.map((r) => r.nstd_exact), label: false },
      { name: 'hardware', cls: 'c1', values: AV.rows.map((r) => r.nstd_hw) },
      { name: 'formula', cls: 'cg', dash: true, noMarkers: true, values: AV.rows.map((r) => r.theory), label: false }],
      y: { min: 0, max: 1.1, fmt: (v) => fx(v, 1) }, xTitle: 'K', yTitle: 'std / mean', valFmt: (v) => fx(v, 4) })),
    table: { head: ['K', 'exact', 'hardware', 'formula', 'SQNR vs float (dB)'], num: [0, 1, 2, 3, 4], rows: AV.rows.map((r) => [r.k, fx(r.nstd_exact, 4), fx(r.nstd_hw, 4), fx(r.theory, 4), fx(r.sqnr_float, 1)]) } });
  body.append(ctl, plot, h('div', { class: 'grid2' }, fftCard, fdCard), winCard, avCard);
  paint();
}

/* ---- photographs and sizes --------------------------------------------------------------- */
function renderPhotos() {
  const body = $('photos-body');
  const PH = EV.photos, LD = EV.ladder;
  const st = { mode: 'paper', ref: 'float' };
  const box = h('div');
  const paint = () => {
    const rows = [...PH.rows].sort((a, b) => a.shape[0] * a.shape[1] - b.shape[0] * b.shape[1]);
    const vals = rows.flatMap((r) => PH.ws.map((w) => r.results[`${st.mode}/w${w}`][`sqnr_${st.ref}`]));
    const lo = Math.min(...vals), hi = Math.max(...vals);
    const head = h('tr', {}, h('th', { text: 'photograph' }), h('th', { class: 'n', text: 'size' }), h('th', { class: 'n', text: 'K' }),
      PH.ws.map((w) => h('th', { class: 'n', text: `W = ${w}` })), h('th', { class: 'n', text: 'merge limit' }), h('th', { class: 'n', text: 'merge lift' }), h('th', { class: 'n', text: 'slope α' }));
    const body_ = rows.map((r) => h('tr', {}, h('td', { text: nice(r.name) }), h('td', { class: 'n', text: `${r.shape[1]} × ${r.shape[0]}` }), h('td', { class: 'n', text: r.k }),
      PH.ws.map((w) => { const v = r.results[`${st.mode}/w${w}`]; const x = v[`sqnr_${st.ref}`];
        return heatCell((x - lo) / (hi - lo || 1), fx(x, 1), `${nice(r.name)}, ${MODE_NAME[st.mode]}, W = ${w}`,
          [{ name: 'against the float model', value: `${fx(v.sqnr_float, 2)} dB` }, { name: 'against exact Welch', value: `${fx(v.sqnr_exact, 2)} dB` }, { name: 'saturations', value: String(v.saturations) }]); }),
      h('td', { class: 'n', text: fx(r.merge_sqnr, 1) }), h('td', { class: 'n', text: `${fx(PH.merge_lift_db[r.name], 1)} dB` }),
      h('td', { class: 'n', text: fx(PH.slopes[r.name].slope_exact, 2) })));
    box.replaceChildren(h('div', { class: 'tw' }, h('table', { class: 'heat' }, h('thead', {}, head), h('tbody', {}, body_))));
  };
  const ctl = h('div', { class: 'ctl' },
    seg('Constants', MODES.map((m) => [m, MODE_NAME[m]]), st.mode, (v) => { st.mode = v; paint(); }),
    seg('Against', [['float', 'float model'], ['exact', 'exact Welch']], st.ref, (v) => { st.ref = v; paint(); }));
  body.append(h('div', { class: 'card' }, h('header', {}, h('div', {}, h('h3', { text: 'Twelve photographs at their own sizes: PSD SQNR (dB)' }),
    h('div', { class: 'sub', text: `Rows of pixels as records, ${PH.input}, Hann; merge limit: float model against exact Welch; merge lift: largest rise of a bin above exact Welch` }))), ctl, box));
  paint();
  /* ladder */
  const sizes = ['QCIF', 'CIF', 'VGA', '720p', '1080p'], srcs = [...new Set(LD.rows.map((r) => r.source))];
  const lst = { w: 12, key: 'sqnr_float' };
  const lbox = h('div');
  const lpaint = () => {
    const pick = (s, z) => LD.rows.find((r) => r.source === s && r.size === z && r.mode === 'paper' && r.w === lst.w);
    const series = srcs.map((s, i) => ({ name: nice(s), cls: `c${['1', '2', '3'][i]}`, values: sizes.map((z) => pick(s, z)[lst.key]), label: false }));
    const all = series.flatMap((s) => s.values);
    lbox.replaceChildren(card({ title: `Resolution ladder: ${lst.key === 'sqnr_float' ? 'SQNR against the float model' : lst.key === 'sqnr_exact' ? 'SQNR against exact Welch' : 'spectral slope'} (W = ${lst.w}, paper's constants)`,
      sub: 'Centre crop to the aspect ratio, Lanczos resampling; K grows with the row length',
      legend: series.map((s, i) => legendKey(['1', '2', '3'][i], s.name)),
      fig: figure(lineChart({ xs: sizes.map((_, i) => i), xFmt: (i) => sizes[i], series, y: { min: Math.floor(Math.min(...all) * 0.9), max: Math.ceil(Math.max(...all) * 1.08), fmt: String }, xTitle: '', yTitle: lst.key === 'slope_hw' ? 'α' : 'dB', valFmt: (v) => fx(v, 2) })),
      table: { head: ['source', 'size', 'K', 'segments', 'SQNR vs float', 'SQNR vs exact', 'α exact', 'α hardware', 'clocks per pixel'], num: [2, 3, 4, 5, 6, 7, 8],
        rows: srcs.flatMap((s) => sizes.map((z) => { const r = pick(s, z); return [nice(s), z, r.k, int(r.segments), fx(r.sqnr_float, 1), fx(r.sqnr_exact, 1), fx(r.slope_exact, 2), fx(r.slope_hw, 2), fx(r.clocks_per_pixel, 2)]; })) } }));
  };
  body.append(h('div', { class: 'ctl' }, seg('W', LD.ws.map((w) => [w, String(w)]), lst.w, (v) => { lst.w = v; lpaint(); }),
    seg('Show', [['sqnr_float', 'vs float'], ['sqnr_exact', 'vs exact'], ['slope_hw', 'slope']], lst.key, (v) => { lst.key = v; lpaint(); })), lbox);
  lpaint();
}

/* ---- architecture: schedule, memory, constants -------------------------------------------- */
function renderArchitecture() {
  const body = $('arch-body');
  const S = EV.schedule, B = S.budget;
  const ph = (w) => B[w].phases;
  body.append(h('div', { class: 'grid2' },
    card({ title: 'Clocks of one chunk', sub: `${S.chunk_clocks.hann} clocks (${S.chunk_clocks.blackman} with Blackman); first chunk of a record ${S.first_chunk_clocks}; output bin k at WIN clock ${S.out_offset}`,
      table: null, extra: tableEl({ head: ['phase', 'clocks (Hann)', 'clocks (Blackman)', 'lane operations', 'bank reads', 'bank writes'], num: [1, 2, 3, 4, 5],
        rows: ph('hann').map((p, i) => [p.phase, p.clocks, ph('blackman')[i].clocks, p.lane_ops, p.bank_reads, p.bank_writes]) }, 'compact'),
      note: `${fx(S.samples_per_clock.hann, 4)} samples per clock; the lane is busy ${pct(S.lane.hann.utilisation, 1)} of the clocks (Hann), ${pct(S.lane.blackman.utilisation, 1)} (Blackman).` }),
    card({ title: 'Memory', sub: 'Words of 2W bits',
      extra: tableEl({ head: ['W', ...Object.keys(B.memory[0].words), 'total'], num: [0, 1, 2, 3, 4, 5, 6],
        rows: B.memory.map((m) => [m.w, ...Object.keys(m.bits).map((k) => `${m.words[k]} × ${2 * m.w}`), `${fx(m.total_bits / 1024, 1)} kbit`]) }, 'compact') })));
  const ec = EV.constants;
  const consCard = (m) => card({ title: `CCSSI constants: ${MODE_NAME[m]}`, sub: 'G = a + jb (two signed digits each), N in units of 2⁻¹⁴ (four signed digits)',
    extra: tableEl({ head: ['r', 'angle', 'a + jb', 'N', 'angle error', 'rotation error'], num: [0, 1, 3, 4, 5],
      rows: ec.sets[m].rows.map((r) => [r.r, `${fx(r.r * 5.625, 3)}°`, `${r.a} + j${r.b}`, r.N, `${fxm(r.angle_error_deg, 3)}°`, sci(r.rotation_error)]) }, 'compact'),
    note: `Shift-and-add adders if each rotation had its own network: ${ec.sets[m].cost.rotation_adders} (rotations) + ${ec.sets[m].cost.normaliser_adders} (normalisers); worst rotation error ${sci(ec.sets[m].cost.max_error)}.` });
  const f5 = EV.ccssi.fig5;
  body.append(h('div', { class: 'grid2' }, consCard('paper'), consCard('fine')),
    card({ title: 'Fig. 5 of the paper, as drawn', sub: `Twiddle gain |G| × scaling of each angle: spread ${fx(f5.series_spread, 2)}× with the blocks in series, ${fx(f5.per_R_spread, 3)}× divided by the group radius`,
      extra: tableEl({ head: ['r', 'group', '|G|', 'blocks in series', 'divided by R'], num: [0, 2, 3, 4],
        rows: f5.gains.map((g) => [g.r, g.group, fx(g.radius, 3), fx(g.series, 3), fx(g.per_R, 4)]) }, 'compact'),
      note: 'The models use one normaliser per angle (four signed digits) instead.' }),
    card({ title: 'FD and window taps', sub: 'Best four-signed-digit integers, E = 14 fraction bits; recomputed in this page',
      extra: tableEl({ head: ['filter', 'taps (integers)', 'reals'], rows: [
        ['FD c₀..c₃ = 2/(π(2p+1))', ec.fd_c.join(', '), ec.fd_c.map((v) => fx(v / 16384, 5)).join(', ')],
        ...Object.keys(ec.win_h).map((w) => [`${WIN_NAME[w]} h₀, h₁, h₂`, ec.win_h[w].map(mn).join(', '), ec.win_real[w].map((v) => fxm(v, 2)).join(', ')])] }, 'compact') }));
}

/* ---- ordinary multiplication, CORDIC and CCSSI ------------------------------------------- */
function renderLanes() {
  const body = $('lanes-body');
  const M = EV.methods, L = EV.lanes || {};
  if (!M) { body.append(h('p', { class: 'muted', text: 'results/methods.json is not part of this build.' })); return; }
  const ni = M.cordic.ni;
  const NAME = { paper: 'CCSSI, Table 1', fine: 'CCSSI, fine', cordic: `CORDIC, NI = ${ni}`, mult: 'multiplier, DSP48E1', mult_lut: 'multiplier, LUTs' };
  const CLS = { paper: '1', fine: '2', cordic: '3', mult: '4' };
  const order = ['paper', 'fine', 'cordic', 'mult'];
  const SER = { paper: 'CCSSI, Table 1', fine: 'CCSSI, fine', cordic: `CORDIC, NI = ${ni}`, mult: 'multiplier' };
  const by = (arr, key) => Object.fromEntries((arr || []).map((x) => [x[key], x]));
  const l16 = by((L.lanes || []).filter((x) => x.w === 16), 'variant');
  const t16 = by((L.top || []).filter((x) => x.w === 16), 'variant');
  const act = by(L.activity ? L.activity.rows : [], 'variant');
  const psd = (m, w, key) => { const r = M.psd.find((x) => x.signal === 'ecog_like' && x.method === m && x.w === w); return r ? r[key] : null; };
  const dash = (v, f) => (v == null ? '–' : f(v));
  // the lanes side by side
  const rows = ['paper', 'fine', 'cordic', 'mult_lut', 'mult'].map((v) => {
    const m = v === 'mult_lut' ? 'mult' : v, s = l16[v] || {}, t = t16[v] || {};
    return [NAME[v], sci(M.rotation[m].max), fx(M.fft.find((r) => r.method === m && r.w === 16).snr, 1),
      dash(psd(m, 16, 'sqnr_float'), (x) => fx(x, 1)), dash(psd(m, 16, 'sqnr_exact'), (x) => fx(x, 1)),
      dash(s.LUT, int), dash(s.FF, int), dash(s.DSP48E1, String), dash(s.path_cells, String),
      dash(t.LUT, int), dash(act[v] && act[v].toggles_per_op, (x) => int(Math.round(x)))];
  });
  const tabCard = card({ title: 'The lanes side by side, W = 16',
    sub: `Python models (results/methods.json); Yosys synth_xilinx and Icarus Verilog (results/lanes.json${L.tools && L.tools.yosys ? ', ' + L.tools.yosys : ''})`,
    extra: tableEl({ head: ['lane', 'worst twiddle error', 'FFT SNR (dB)', 'PSD vs float (dB)', 'PSD vs exact (dB)', 'LUT', 'FF', 'DSP',
      'path cells', 'estimator LUT', 'toggles / op'], num: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], rows }),
    note: `FFT: ${M.fft_chunks} random chunks. PSD: ECoG-like, Hann, K = ${M.k}, ${M.chunks} chunks. LUT, FF, DSP and path cells: the lane alone; ` +
      `estimator LUT: mbw_top with that lane. A CORDIC needs ${M.cordic.equal_accuracy.paper} micro-rotations for the worst error of Table 1 and ` +
      `${M.cordic.equal_accuracy.fine} for that of the fine constants. Path cells: LUT, CARRY4 and MUXF cells between registers (Yosys ltp). ` +
      'Toggles: net toggles per lane operation in a zero-delay simulation of the mapped netlist (no glitches, nothing inside DSP slices). Yosys counts are technology mapping, not Vivado.' });
  // FFT and PSD against W
  const ws = [...new Set(M.fft.map((r) => r.w))].sort((a, b) => a - b);
  const fser = order.map((m) => ({ name: SER[m], cls: `c${CLS[m]}`, values: ws.map((w) => M.fft.find((r) => r.method === m && r.w === w).snr) }));
  const fftCard = card({ title: 'The 64-point FFT with each lane', sub: 'SNR against FFT(x)/64: the twiddle error of each lane sets its plateau',
    legend: order.map((m) => legendKey(CLS[m], SER[m])),
    fig: figure(lineChart({ xs: ws, series: fser, y: { min: 0, max: 100, fmt: String }, xTitle: 'W', yTitle: 'SNR (dB)', valFmt: (v) => `${fx(v, 1)} dB` })),
    table: { head: ['W', ...fser.map((x) => x.name)], num: [0, 1, 2, 3, 4], rows: ws.map((w, i) => [w, ...fser.map((x) => fx(x.values[i], 1))]) } });
  const pser = [];
  for (const m of order) {
    pser.push({ name: `${SER[m]}, vs float`, cls: `c${CLS[m]}`, values: ws.map((w) => psd(m, w, 'sqnr_float')) });
    pser.push({ name: `${SER[m]}, vs exact`, cls: `c${CLS[m]}`, dash: true, values: ws.map((w) => psd(m, w, 'sqnr_exact')) });
  }
  const psdCard = card({ title: 'The whole estimator with each lane', sub: 'PSD SQNR of the ECoG-like record against the float model (solid) and against exact Welch (dashed): the merge sets the second',
    legend: order.map((m) => legendKey(CLS[m], SER[m])),
    fig: figure(lineChart({ xs: ws, series: pser, y: { min: 20, max: 100, fmt: String }, xTitle: 'W', yTitle: 'SQNR (dB)', valFmt: (v) => `${fx(v, 1)} dB` })),
    table: { head: ['W', ...pser.map((x) => x.name)], num: [0, 1, 2, 3, 4, 5, 6, 7, 8], rows: ws.map((w, i) => [w, ...pser.map((x) => fx(x.values[i], 1))]) } });
  // design spaces
  const csw = by(L.cordic_sweep, 'NI');
  const nis = Object.keys(csw).length ? Object.keys(csw).map(Number).sort((a, b) => a - b) : M.cordic_sweep.map((x) => x.ni);
  const cm = by(M.cordic_sweep, 'ni');
  const dsCard = card({ title: 'CORDIC: micro-rotations', sub: 'Worst twiddle error, FFT SNR at W = 16 (100 random chunks), LUTs and path cells of the lane at W = 16',
    extra: tableEl({ head: ['micro-rotations', 'worst error', 'FFT SNR (dB)', 'LUT', 'path cells'], num: [0, 1, 2, 3, 4],
      rows: nis.map((n) => [n, sci(cm[n].max_error), fx(cm[n].fft_snr_w16, 1), dash(csw[n] && csw[n].LUT, int), dash(csw[n] && csw[n].path_cells, String)]) }) });
  const msw = by(L.mult_sweep, 'cb');
  if (l16.mult_lut) msw[M.mult_cb] = msw[M.mult_cb] || l16.mult_lut;
  const cbs = Object.keys(msw).length ? Object.keys(msw).map(Number).sort((a, b) => a - b) : M.mult_sweep.map((x) => x.cb);
  const mm = by(M.mult_sweep, 'cb');
  const msCard = card({ title: 'Multiplier in LUTs: coefficient bits', sub: `Yosys synth_xilinx -nodsp at W = 16; ${M.mult_cb} bits is the multiplier lane of the estimator`,
    extra: tableEl({ head: ['coefficient bits', 'worst error', 'FFT SNR (dB)', 'LUT', 'path cells'], num: [0, 1, 2, 3, 4],
      rows: cbs.map((b) => [b, sci(mm[b].max_error), fx(mm[b].fft_snr_w16, 1), dash(msw[b] && msw[b].LUT, int), dash(msw[b] && msw[b].path_cells, String)]) }),
    note: `On the same chunks the CCSSI lane gives ${fx(M.ccssi_points.paper.fft_snr_w16, 1)} dB (Table 1, ${dash(l16.paper && l16.paper.LUT, int)} LUT) and ` +
      `${fx(M.ccssi_points.fine.fft_snr_w16, 1)} dB (fine, ${dash(l16.fine && l16.fine.LUT, int)} LUT).` });
  body.append(tabCard, h('div', { class: 'grid2' }, fftCard, psdCard), h('div', { class: 'grid2' }, dsCard, msCard));
}

/* ---- verification beyond the page --------------------------------------------------------- */
function renderFlows() {
  const body = $('flows-body');
  const V = EV.verification, F = V.flows || {};
  const NAME = { python: 'Python model and unit tests', rtl: 'Verilog RTL, Icarus Verilog (LP = 1)', lp0: 'Verilog RTL, low-power measures off (LP = 0)',
                 lint: 'Verilator lint -Wall', hls: 'HLS C++ kernel, g++ C simulation', hls_official: 'HLS C++, official ap_int.h', octave: 'MATLAB model, GNU Octave', js: 'this page’s model under Node' };
  body.append(card({ title: 'Flows recorded by scripts/verify_all.py', sub: V.tools ? Object.entries(V.tools).map(([k, v]) => `${k}: ${v}`).join(' · ') : '',
    extra: tableEl({ head: ['flow', 'checks', 'passed', ''], num: [1, 2], rows: Object.entries(F).map(([k, f]) => [NAME[k] || k, f.checks, f.passed,
      f.ok === null ? h('span', { class: 'muted', text: f.note || 'not run' }) : status(f.ok ? 'pass' : 'fail', f.ok ? 'pass' : 'fail')]) }, 'compact') }));
  const M = V.mutations;
  if (M) {
    body.append(card({ title: 'Fault injection into the RTL (scripts/mutation_test.py)', sub: 'Number of PSD words that differ in each set; a mutant that passes a set is blind there',
      extra: tableEl({ head: ['mutation of rtl/mbw_top.v', ...M.sets.map((s) => s.replace(/_/g, ' ')), ''], num: [1, 2, 3, 4],
        rows: M.mutants.map((m) => [m.mutation, ...M.sets.map((s) => { const r = m.results[s]; if (r.startsWith('PASS')) return 'pass';
          const n = r.split(', ').slice(0, 3).map((t) => parseInt(t, 10)); return n[1] > n[0] ? `${n[1]} (clock)` : String(n[0]); }),
          status(m.as_expected ? (m.expected === 'fail' ? 'caught' : 'pass') : 'fail', m.expected === 'fail' ? 'caught' : 'equivalent')]) }, 'compact') }));
  }
}

/* ---- FPGA figures ------------------------------------------------------------------------ */
function renderHardware() {
  const body = $('hardware-body');
  const T5 = EV.paper.table5, ys = EV.implementation.yosys || [];
  const rows = T5.map((r) => ({ cells: [r[0], r[1], int(r[2]), int(r[3]), r[4], r[5], chip('paper')], hl: r[0].startsWith('Proposed') }));
  for (const r of ys.filter((x) => x.mode === 'paper')) {
    rows.push({ cells: [`This repository's RTL, W = ${r.w}, Yosys (not Vivado)`, r.DSP48E1, int(r.LUT), int(r.FF), '–', '–', chip('ci')] });
  }
  const pend = h('span', { class: 'pending-ink', text: 'pending' });
  if (FPGA) rows.push({ cells: [`This repository's RTL, W = ${FPGA.wl}, ${FPGA.tool} (${FPGA.device})`, FPGA.dsp, int(FPGA.lut), int(FPGA.ff), '–', fx(FPGA.power_mw, 0), chip('measured')], hl: true });
  else rows.push({ cells: ["This repository's RTL, Vivado (Artix-7)", pend, pend.cloneNode(true), pend.cloneNode(true), pend.cloneNode(true), pend.cloneNode(true), chip('pending')], hl: true });
  const S = EV.schedule;
  body.append(card({ title: 'Resources', sub: 'Table 5 of the paper (quoted) beside this repository’s RTL',
    extra: tableEl({ head: ['design', 'DSP', 'LUT', 'FF', 'Msps', 'mW', 'basis'], num: [1, 2, 3, 4, 5], rows }, 'compact'),
    note: h('span', {}, `Yosys synth_xilinx counts are not Vivado results. The single-lane RTL takes ${S.chunk_clocks.hann} clocks per 64-sample chunk (${fx(S.samples_per_clock.hann, 4)} samples per clock), so its rate in Msps is ${fx(S.samples_per_clock.hann, 4)} × the clock in MHz once the maximum clock is measured; `,
      h('code', { text: 'scripts/vivado_synth.tcl' }), ' writes the reports, and ', h('code', { text: 'artifact/data/fpga_measured.json' }), ' replaces the red cells.') }));
  const A = EV.implementation.activity;
  if (A) {
    body.append(card({ title: 'Switching activity of the registers (Icarus Verilog)', sub: `${A.set}: toggles of every register bit, low-power measures on and off`,
      extra: tableEl({ head: ['block', 'bits', 'LP = 1', 'LP = 0', 'change'], num: [1, 2, 3, 4],
        rows: [...Object.entries(A.blocks).map(([b, v]) => [b, v.bits, int(v.total), int(v.total_without_lp), v.total_without_lp ? pct(v.total / v.total_without_lp - 1, 1) : '–']),
          { cells: ['total', '', int(A.total), int(A.total_without_lp), pct(A.total / A.total_without_lp - 1, 1)], hl: true }] }, 'compact') }));
  }
  if (ys.length) {
    body.append(card({ title: 'Yosys synth_xilinx (7-series) at every word length', sub: ys[0].tool,
      extra: tableEl({ head: ['W', 'constants', 'LUT', 'of which the lane', 'FF', 'CARRY4', 'LUTRAM', 'RAMB18', 'DSP'], num: [0, 2, 3, 4, 5, 6, 7, 8],
        rows: ys.map((r) => [r.w, MODE_NAME[r.mode], int(r.LUT), int(r.lane_lut), int(r.FF), r.CARRY4, r.LUTRAM_cells, r.RAMB18E1, r.DSP48E1]) }, 'compact') }));
  }
}

/* ---- reproduce --------------------------------------------------------------------------- */
function renderReproduce() {
  const cmds = [
    ['smoke test (every flow whose tool is installed)', 'bash scripts/smoke_test.sh'],
    ['Python model, unit tests', 'cd python && python -m pytest -q'],
    ['experiments behind every chart', 'cd python && python -m mbwelch experiments'],
    ['every implementation against the vectors', 'python3 scripts/verify_all.py'],
    ['RTL simulation', 'python3 scripts/run_rtl.py'],
    ['HLS C simulation', 'python3 scripts/run_hls_csim.py'],
    ['MATLAB / Octave', "octave --no-gui --eval \"addpath('matlab'); run_tests\""],
    ['fault injection', 'python3 scripts/mutation_test.py'],
    ['Yosys synthesis', 'python3 scripts/yosys_synth.py'],
    ['ordinary multiplication, CORDIC and CCSSI compared', 'python3 scripts/compare_lanes.py --synth --activity --full'],
    ['figures', 'python3 scripts/make_figures.py'],
    ['this page', 'python3 scripts/make_artifact.py'],
    ['this page’s checks under Node', 'node artifact/tests/selfcheck.js'],
  ];
  $('reproduce-body').append(card({ title: 'Commands', extra: tableEl({ head: ['what', 'command'], rows: cmds.map(([a, b]) => [a, code(b)]) }, 'compact'),
    note: `Build record: source digest ${EV.meta.source.sha256.slice(0, 16)} (${EV.meta.source.files} files), vectors manifest ${EV.meta.vectors.manifest_sha256.slice(0, 16)}, Python ${EV.meta.environment.python}, NumPy ${EV.meta.environment.numpy}.` }));
}

/* ================================================================================= start */
function seg(label, options, cur, onChange) {
  const btns = options.map(([v, t]) => h('button', { class: 'btn', type: 'button', 'aria-pressed': String(v === cur) }, t));
  btns.forEach((b, i) => b.addEventListener('click', () => {
    btns.forEach((x, j) => x.setAttribute('aria-pressed', String(j === i)));
    onChange(options[i][0]);
  }));
  return h('span', { class: 'row', style: 'gap:8px' }, h('span', { text: label }), h('span', { class: 'seg', role: 'group', 'aria-label': label }, btns));
}
function hoverable(el, head, rows) {
  el.addEventListener('pointermove', (ev) => tipShow(ev.clientX, ev.clientY, head, rows));
  el.addEventListener('pointerleave', tipHide);
  el.addEventListener('focus', () => tipAtEl(el, head, rows));
  el.addEventListener('blur', tipHide);
  return el;
}
function heatCell(t, text, head, rows) {
  const td = h('td', { class: `cell ${t > 0.55 ? 'hi' : 'lo'}`, text, tabindex: 0,
    style: `background: color-mix(in oklab, var(--seq-hi) ${(Math.max(0, Math.min(1, t)) * 100).toFixed(0)}%, var(--seq-lo))` });
  return hoverable(td, head, rows);
}
const themeBtn = $('theme');
const THEMES = ['auto', 'light', 'dark'];
let theme = 'auto';
try { theme = localStorage.getItem('mbw-theme') || 'auto'; } catch (e) { /* storage may be unavailable */ }
const applyTheme = () => {
  if (theme === 'auto') document.documentElement.removeAttribute('data-theme'); else document.documentElement.setAttribute('data-theme', theme);
  themeBtn.textContent = `Theme: ${theme}`;
};
themeBtn.addEventListener('click', () => {
  theme = THEMES[(THEMES.indexOf(theme) + 1) % THEMES.length];
  try { localStorage.setItem('mbw-theme', theme); } catch (e) { /* ignore */ }
  applyTheme();
});
applyTheme();

const heroUpdate = renderHero();
const paintClaims = renderClaims();
const verify = renderVerify();
renderAccuracy();
renderPhotos();
renderArchitecture();
renderLanes();
renderFlows();
renderHardware();
renderReproduce();
$('foot').append(`Built from source digest ${EV.meta.source.sha256.slice(0, 12)} · `,
  h('a', { href: `https://doi.org/${EV.paper.doi}`, rel: 'noopener' }, `doi:${EV.paper.doi}`));
async function run() {
  verify.prog.textContent = 'running …';
  await runLive((s) => { verify.prog.textContent = `${s} …`; });
  heroUpdate(); paintClaims(); verify.fill();
  document.body.dataset.live = allPass() ? 'pass' : 'fail';
}
run();
})();
