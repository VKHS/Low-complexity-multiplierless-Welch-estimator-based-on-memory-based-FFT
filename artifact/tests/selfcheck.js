#!/usr/bin/env node
/* Self-check of the results page, without a browser:
 *
 *   node artifact/tests/selfcheck.js [artifact/index.html]
 *
 * - SHA-256 (the page's own implementation) against Node's crypto and against the digests in
 *   vectors/manifest.json
 * - the constants that the page model recomputes against the build record
 * - the page model against both lane files and every golden vector set (every word, its bin and
 *   its clock), and deliberate faults that the vectors must catch
 * - freshness of evidence.json (source digest recomputed here) and, if present, that index.html
 *   embeds exactly these data and loads nothing from the network
 *
 * Output: one line per check, "PASS <name> <detail>" or "FAIL <name> <detail>"; exit status 1 if
 * any check fails.
 */
'use strict';
const fs = require('fs');
const path = require('path');
const crypto = require('crypto');

const ROOT = path.resolve(__dirname, '..', '..');
const ART = path.join(ROOT, 'artifact');
const Sha256 = require(path.join(ART, 'src', 'sha256.js'));
const Model = require(path.join(ART, 'src', 'model.js'));

let failures = 0;
function check(name, fn) {
  let ok = false, detail = '';
  try {
    const r = fn();
    ok = r === true || (r && r.ok === true);
    detail = (r && r.detail) || '';
  } catch (e) {
    detail = String(e.message || e);
  }
  if (!ok) failures++;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${detail}`.trimEnd());
}
const read = (...p) => fs.readFileSync(path.join(ROOT, ...p), 'utf8');
const sha = (b) => crypto.createHash('sha256').update(b).digest('hex');

const evidence = JSON.parse(fs.readFileSync(path.join(ART, 'data', 'evidence.json'), 'utf8'));
const manifest = JSON.parse(read('vectors', 'manifest.json'));
const SETS = Object.keys(manifest.sets);
const files = {};
for (const n of SETS) for (const k of ['in', 'out']) files[`${n}_${k}.txt`] = read('vectors', `${n}_${k}.txt`);
for (const m of Object.keys(manifest.lanes)) files[manifest.lanes[m].file] = read('vectors', manifest.lanes[m].file);

check('sha256', () => {
  const bad = Object.entries(files).filter(([, t]) => Sha256.hex(t) !== sha(Buffer.from(t, 'ascii')));
  const probe = ['', 'abc', 'a'.repeat(1000)].every((t) => Sha256.hex(t) === sha(Buffer.from(t, 'ascii')));
  return { ok: bad.length === 0 && probe, detail: `${Object.keys(files).length} files and 3 probes agree with Node crypto` };
});
check('vector_digests', () => {
  const bad = [];
  for (const n of SETS) for (const k of ['in', 'out']) {
    const f = `${n}_${k}.txt`;
    if (Sha256.hex(files[f]) !== manifest.sets[n].files[f]) bad.push(f);
  }
  for (const m of Object.keys(manifest.lanes)) if (Sha256.hex(files[manifest.lanes[m].file]) !== manifest.lanes[m].sha256) bad.push(m);
  return { ok: bad.length === 0, detail: bad.length ? `differ: ${bad.join(', ')}` : 'every file matches vectors/manifest.json' };
});

const C = Model.constants();
check('constants', () => {
  const ec = evidence.constants, bad = [];
  for (const m of ['paper', 'fine']) {
    C.N[m].forEach((v, r) => { if (v !== ec.sets[m].rows[r].N) bad.push(`N${r} ${m}`); });
    Model.G[m].forEach(([a, b], r) => { if (a !== ec.sets[m].rows[r].a || b !== ec.sets[m].rows[r].b) bad.push(`G${r} ${m}`); });
    ec.sets[m].rows.forEach((row, r) => { if (Math.abs(Model.rotationError(m, r, C) - row.rotation_error) > 1e-6) bad.push(`error r=${r} ${m}`); });
    C.scale[m].forEach((v, i) => { if (v !== ec.sets[m].scale_table[i]) bad.push(`scale ${i} ${m}`); });
  }
  C.fd.forEach((v, i) => { if (v !== ec.fd_c[i]) bad.push(`c${i}`); });
  if (ec.mult) C.coef.forEach(([c, s], i) => { if (c !== ec.mult.rom[i][0] || s !== ec.mult.rom[i][1]) bad.push(`mult rom ${i}`); });
  if (ec.cordic) {
    C.cordic.theta.forEach((v, i) => { if (v !== ec.cordic.theta[i]) bad.push(`cordic theta ${i}`); });
    C.cordic.atan.forEach((v, i) => { if (v !== ec.cordic.atan[i]) bad.push(`cordic atan ${i}`); });
    if (C.cordic.k !== ec.cordic.k || C.cordic.ni !== ec.cordic.ni || C.cordic.g !== ec.cordic.guard) bad.push('cordic K / NI / guard');
    C.scale.cordic.forEach((v, i) => { if (v !== ec.cordic.scale_table[i]) bad.push(`cordic scale ${i}`); });
  }
  for (const w of Model.WINDOWS) C.win[w].forEach((v, i) => { if (v !== ec.win_h[w][i]) bad.push(`${w} h${i}`); });
  return { ok: bad.length === 0, detail: bad.length ? `differ: ${bad.join(', ')}` : 'normalisers, Gaussian integers, FD and window taps, multiplier coefficients and CORDIC tables equal the build record' };
});
for (const m of Object.keys(manifest.lanes)) {
  check(`lane_${m}`, () => {
    const r = Model.laneCheck(m, files[manifest.lanes[m].file], C);
    return { ok: r.pass, detail: `${r.n} lane products, ${r.bad} wrong` };
  });
}
const cfgOf = (n) => { const e = manifest.sets[n]; return { w: e.w, mode: e.mode, window: e.window, log2k: e.log2k }; };
for (const n of SETS) {
  check(n, () => {
    const r = Model.replay(cfgOf(n), files[`${n}_in.txt`], files[`${n}_out.txt`], C);
    return { ok: r.pass, detail: `${r.samples} samples, ${r.words}/${r.expected} PSD words, ${r.value} value / ${r.clock} clock / ${r.bin} bin errors` };
  });
}
for (const f of Model.FAULTS) {
  check(`fault_${f.id}`, () => {
    const caught = SETS.filter((n) => !Model.replay(cfgOf(n), files[`${n}_in.txt`], files[`${n}_out.txt`], C, f.f).pass);
    return { ok: caught.length > 0, detail: `${f.name}: caught by ${caught.length} of ${SETS.length} sets` };
  });
}

/* the source digest of evidence.json, recomputed: sorted files of the globs, path NUL bytes */
function sourceDigest(globs) {
  const list = [];
  for (const g of globs) {
    const dir = path.join(ROOT, path.dirname(g)), pat = path.basename(g);
    if (!fs.existsSync(dir)) continue;
    const re = new RegExp('^' + pat.replace(/\./g, '\\.').replace(/\*/g, '.*') + '$');
    for (const f of fs.readdirSync(dir)) {
      const p = path.join(dir, f);
      if (re.test(f) && fs.statSync(p).isFile()) list.push(path.relative(ROOT, p).split(path.sep).join('/'));
    }
  }
  const uniq = [...new Set(list)].sort();
  const hsh = crypto.createHash('sha256');
  for (const rel of uniq) { hsh.update(rel); hsh.update(Buffer.from([0])); hsh.update(fs.readFileSync(path.join(ROOT, rel))); }
  return { sha256: hsh.digest('hex'), files: uniq.length };
}
check('evidence_fresh', () => {
  const s = evidence.meta.source, d = sourceDigest(s.globs);
  const m = sha(fs.readFileSync(path.join(ROOT, 'vectors', 'manifest.json')));
  return { ok: d.sha256 === s.sha256 && d.files === s.files && m === evidence.meta.vectors.manifest_sha256,
           detail: d.sha256 === s.sha256 ? `source digest ${d.sha256.slice(0, 12)} (${d.files} files) and the vectors manifest match` : 'sources changed since evidence.json was built: run python3 scripts/make_artifact.py' };
});
const pagePath = process.argv[2] || path.join(ART, 'index.html');
if (fs.existsSync(pagePath)) {
  check('page', () => {
    const html = fs.readFileSync(pagePath, 'utf8');
    const grab = (id) => {
      const m = html.match(new RegExp(`<script type="application/json" id="${id}">([\\s\\S]*?)</script>`));
      return m ? JSON.parse(m[1]) : undefined;
    };
    const ev = grab('evidence'), vec = grab('vectors');
    const same = JSON.stringify(ev) === JSON.stringify(evidence);
    const vecOk = vec && SETS.every((n) => vec.sets[n].in === files[`${n}_in.txt`] && vec.sets[n].out === files[`${n}_out.txt`]);
    const remote = /<(script|link|img|iframe)[^>]+(src|href)\s*=\s*["']?https?:/i.test(html) || /@import\s+url\(\s*["']?https?:/i.test(html);
    return { ok: same && vecOk && !remote, detail: `${(html.length / 1024).toFixed(0)} kB; embeds this evidence${vecOk ? ' and these vectors' : ' (VECTORS DIFFER)'}${remote ? '; LOADS REMOTE RESOURCES' : '; loads nothing from the network'}` };
  });
}
console.log(failures ? `\n${failures} check(s) failed` : '\nall checks pass');
process.exit(failures ? 1 : 0);
