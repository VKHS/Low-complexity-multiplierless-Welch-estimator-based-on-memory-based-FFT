/* Page model of the Welch estimator, written for the results page.
   It shares no code and no tables with python/mbwelch: the Gaussian integers are transcribed from
   Table 1 of the paper (mode "paper") and from the README (mode "fine"); every normaliser,
   filter tap and window tap is recomputed here as the best four-signed-digit value; the data path
   and the clock schedule follow the description in the README.  The comparison lanes are rebuilt
   from their definitions too: the multiplier lane's coefficients cos / sin(r pi/32) with 14 fraction
   bits, the CORDIC lane's angles and arctangents (16 fraction bits), its 10 micro-rotations, 4 guard
   bits and gain K as the best four-signed-digit value.  Integers stay exact in doubles
   (|values| < 2^50 for W <= 24). */
const Model = (() => {
  'use strict';
  const N = 64, L = 128, E = 14, P2 = (s) => Math.pow(2, s);

  /* ---------------------------------------------------------------- constants -------- */
  const G = {
    paper: [[1, 0], [10, 1], [10, 2], [10, 3], [12, 5], [2, 1], [10, 6], [10, 7], [2, 2]],      // Table 1
    fine: [[1, 0], [30, 3], [15, 3], [56, 17], [80, 33], [15, 8], [3, 2], [17, 14], [9, 9]],
  };
  /* integer closest to x 2^14 with at most t signed digits on shifts 0..15; ties: smaller |v| */
  function bestTerms(x, tMax = 4, e = E, maxShift = 15) {
    const target = x * P2(e);
    let bestErr = Infinity, best = 0;
    const shifts = [];
    const rec = (start, t) => {
      if (shifts.length === t) {
        for (let m = 0; m < (1 << t); m++) {
          let v = 0;
          for (let i = 0; i < t; i++) v += ((m >> (t - 1 - i)) & 1 ? -1 : 1) * P2(shifts[i]);
          const err = Math.abs(v - target);
          if (err < bestErr || (err === bestErr && Math.abs(v) < Math.abs(best))) { bestErr = err; best = v; }
        }
        return;
      }
      for (let s = start; s <= maxShift; s++) { shifts.push(s); rec(s + 1, t); shifts.pop(); }
    };
    for (let t = 1; t <= tMax; t++) rec(0, t);
    return best;
  }
  const WIN_REAL = { rect: [1, 0, 0], hann: [0.5, -0.25, 0], hamming: [0.54, -0.23, 0], blackman: [0.42, -0.25, 0.04] };
  const WINDOWS = ['rect', 'hann', 'hamming', 'blackman'];
  const rhu = (x) => Math.floor(x + 0.5);                                   // round half up
  const CORDIC = { ni: 10, g: 4, aw: 16 };
  function constants() {
    const out = { G, N: {}, fd: [], win: {} };
    for (const mode of ['paper', 'fine']) {
      out.N[mode] = G[mode].map(([a, b], r) => (r === 0 ? P2(E) : bestTerms(1 / Math.sqrt(a * a + b * b))));
    }
    for (let p = 0; p < 4; p++) out.fd.push(bestTerms(2 / (Math.PI * (2 * p + 1))));
    for (const w of WINDOWS) out.win[w] = WIN_REAL[w].map((c) => (c ? bestTerms(c) : 0));
    out.scale = {};
    for (const mode of ['paper', 'fine']) {
      out.scale[mode] = [...out.N[mode], ...out.fd, ...WINDOWS.flatMap((w) => out.win[w])];
    }
    const taps = [...out.fd, ...WINDOWS.flatMap((w) => out.win[w])];
    /* multiplier lane: C + jS, idx 0..8 cos / sin(idx pi/32), idx 9..24 the taps (S = 0) */
    out.coef = [...Array(9)].map((_, r) => [rhu(Math.cos((r * Math.PI) / 32) * P2(E)), rhu(Math.sin((r * Math.PI) / 32) * P2(E))])
      .concat(taps.map((t) => [t, 0]));
    out.scale.mult = out.coef.map(([c]) => c);
    /* CORDIC lane: angle ROM, arctangents, gain K_n = prod 1/sqrt(1 + 2^-2i) */
    let gain = 1;
    for (let i = 0; i < CORDIC.ni; i++) gain /= Math.sqrt(1 + P2(-2 * i));
    out.cordic = { ...CORDIC, theta: [...Array(9)].map((_, r) => rhu(((r * Math.PI) / 32) * P2(CORDIC.aw))),
                   atan: [...Array(16)].map((_, i) => rhu(Math.atan(P2(-i)) * P2(CORDIC.aw))), k: bestTerms(gain) };
    out.scale.cordic = [P2(E), ...Array(8).fill(out.cordic.k), ...taps];
    return out;
  }
  function rotationError(mode, r, C) {
    const [a, b] = G[mode][r], n = C.N[mode][r] / P2(E), th = (r * Math.PI) / 32;
    return Math.hypot(a * n - Math.cos(th), b * n - Math.sin(th));
  }

  /* ---------------------------------------------------------------- arithmetic -------- */
  const RULES = {
    vnh: (v) => { const f = Math.floor(v / 2); return v - 2 * f === 1 ? (f % 2 === 0 ? f + 1 : f) : f; }, // (v>>1)|(v&1)
    rnd: (p, e) => (e === 0 ? p : Math.floor((p + P2(e - 1)) / P2(e))),                                 // half up
  };
  const sat = (v, w) => Math.max(-P2(w - 1), Math.min(P2(w - 1) - 1, v));
  function twCtl(e) {
    e &= 63;
    const Q = e >> 4, r16 = e & 15;
    return r16 > 8 ? { q: (Q + 1) & 3, r: 16 - r16, s: 1 } : { q: Q, r: r16, s: -1 };
  }
  const trivial = (vr, vi, q) => [[vr, vi], [vi, -vr], [-vr, -vi], [-vi, vr]][q & 3];
  /* exact CCSSI lane product ((-j)^q (a + j s b) v) n; r = 0 is the identity of every lane */
  function lane(vr, vi, q, r, s, n, mode) {
    const [ur, ui] = trivial(vr, vi, q);
    const [a, b] = r === 0 ? [1, 0] : G[mode][r], sb = s * b;
    return [(a * ur - sb * ui) * n, (a * ui + sb * ur) * n];
  }
  /* the output of any lane for rotation (q, r, s) and constant index idx */
  function laneAt(vr, vi, q, r, s, idx, mode, C) {
    if (mode === 'paper' || mode === 'fine') return lane(vr, vi, q, r, s, C.scale[mode][idx], mode);
    const [ur, ui] = trivial(vr, vi, q);
    if (mode === 'mult') {
      const [c, sv] = C.coef[idx], ss = s * sv;
      return [ur * c - ss * ui, ui * c + ss * ur];
    }
    const K = C.cordic, g = P2(K.g);
    let x = ur * g, y = ui * g;
    if (r !== 0) {
      let z = s * K.theta[r];
      for (let i = 0; i < K.ni; i++) {
        const d = z >= 0 ? 1 : -1, xs = Math.floor(x / P2(i)), ys = Math.floor(y / P2(i));
        x -= d * ys; y += d * xs; z -= d * K.atan[i];
      }
    }
    const n = C.scale.cordic[idx];
    return [Math.floor((x * n) / g), Math.floor((y * n) / g)];
  }

  /* ---------------------------------------------------------------- data path ---------- */
  function makeEstimator(cfg, C, fault = {}) {
    const { w, mode } = cfg, Nn = C.N[mode];
    const fd = fault.fd || C.fd, win = (fault.win || C.win)[cfg.window];
    const vnh = fault.vnh || RULES.vnh, rnd = RULES.rnd;
    const NN = fault.N && Nn ? fault.N(Nn.slice()) : Nn;
    const ccssi = mode === 'paper' || mode === 'fine';
    const rot = (yr, yi, e) => {
      const t = twCtl(e), sgn = fault.twSign ? -t.s : t.s;
      const [pr, pi] = ccssi ? lane(yr, yi, t.q, t.r, sgn, NN[t.r], mode) : laneAt(yr, yi, t.q, t.r, sgn, t.r, mode, C);
      return [sat(rnd(pr, E), w), sat(rnd(pi, E), w)];
    };
    function fft(xr, xi) {                               // natural index order, in place, radix-2^2 DIF
      const re = xr.slice(), im = xi.slice();
      for (let p = 0; p < 3; p++) {
        for (let t = 0; t < 16; t++) {
          let idx, ex;
          if (p === 0) { idx = [t, t + 16, t + 32, t + 48]; ex = [0, t, 2 * t, 3 * t]; }
          else {
            const u = t >> 2, v = t & 3;
            idx = p === 1 ? [16 * u + v, 16 * u + v + 4, 16 * u + v + 8, 16 * u + v + 12]
                          : [16 * u + 4 * v, 16 * u + 4 * v + 1, 16 * u + 4 * v + 2, 16 * u + 4 * v + 3];
            ex = p === 1 ? [0, 4 * v, 8 * v, 12 * v] : [0, 0, 0, 0];
          }
          const a = idx.map((i) => [re[i], im[i]]);
          const h = (x, y, sg) => [vnh(x[0] + sg * y[0]), vnh(x[1] + sg * y[1])];
          const b0 = h(a[0], a[2], 1), b2 = h(a[0], a[2], -1), b1 = h(a[1], a[3], 1), b3 = h(a[1], a[3], -1);
          const b3j = fault.bfSign ? [-b3[1], b3[0]] : [b3[1], -b3[0]];
          const y = [h(b0, b1, 1), h(b2, b3j, 1), h(b0, b1, -1), h(b2, b3j, -1)];
          for (let q = 0; q < 4; q++) {
            const z = q > 0 && p < 2 ? rot(y[q][0], y[q][1], ex[q]) : y[q];
            re[idx[q]] = z[0]; im[idx[q]] = z[1];
          }
        }
      }
      const Xr = new Array(N), Xi = new Array(N);
      for (let k = 0; k < N; k++) {                    // digit reversal
        const pos = 16 * (k & 3) + 4 * ((k >> 2) & 3) + ((k >> 4) & 3);
        Xr[k] = re[pos]; Xi[k] = im[pos];
      }
      return [Xr, Xi];
    }
    function merge(X1, X2) {
      const Er = [], Ei = [], Dr = [], Di = [];
      for (let n = 0; n < N; n++) {
        Er.push(vnh(X1[0][n] + X2[0][n])); Ei.push(vnh(X1[1][n] + X2[1][n]));
        Dr.push(vnh(X1[0][n] - X2[0][n])); Di.push(vnh(X1[1][n] - X2[1][n]));
      }
      const Yr = new Array(L), Yi = new Array(L);
      for (let n = 0; n < N; n++) {
        let ar = 0, ai = 0;
        for (let p = 0; p < 4; p++) {
          if (fault.fdTaps && p >= fault.fdTaps) break;
          const a = (n - p + N) % N, b = (n + 1 + p) % N;
          const [pr, pi] = lane(Dr[a] - Dr[b], Di[a] - Di[b], 0, 0, 1, fd[p], mode);
          ar += pr; ai += pi;
        }
        const ur = rnd(ar, E), ui = rnd(ai, E);
        const vr = fault.fdPlusJ ? -ui : ui, vi = fault.fdPlusJ ? ur : -ur;       // -j u
        Yr[2 * n] = Er[n]; Yi[2 * n] = Ei[n];
        Yr[2 * n + 1] = sat(vr, w); Yi[2 * n + 1] = sat(vi, w);
      }
      return [Yr, Yi];
    }
    function window(Y) {
      const [Yr, Yi] = Y, Zr = new Array(L), Zi = new Array(L);
      const at = (a, k) => a[((k % L) + L) % L];
      const sh = fault.winLate ? 1 : 0;
      for (let k0 = 0; k0 < L; k0++) {
        const k = k0 + sh;
        let ar = 0, ai = 0;
        const terms = [[at(Yr, k), at(Yi, k)], [at(Yr, k - 1) + at(Yr, k + 1), at(Yi, k - 1) + at(Yi, k + 1)],
                       [at(Yr, k - 2) + at(Yr, k + 2), at(Yi, k - 2) + at(Yi, k + 2)]];
        for (let d = 0; d < 3; d++) {
          if (!win[d]) continue;
          const [pr, pi] = lane(terms[d][0], terms[d][1], 0, 0, 1, win[d], mode);
          ar += pr; ai += pi;
        }
        Zr[k0] = sat(rnd(ar, E), w); Zi[k0] = sat(rnd(ai, E), w);
      }
      return [Zr, Zi];
    }
    /* one record: samples [re[], im[]] -> PSD words, groups of K */
    function record(xr, xi) {
      const chunks = Math.floor(xr.length / N), K = 1 << cfg.log2k, out = [];
      let prev = null, acc = null, seg = 0;
      for (let c = 0; c < chunks; c++) {
        const X = fft(xr.slice(c * N, c * N + N), xi.slice(c * N, c * N + N));
        if (prev) {
          const [Zr, Zi] = window(merge(fault.noM5 ? [new Array(N).fill(0), new Array(N).fill(0)] : prev, X));
          if (!acc || (seg % K === 0 && !fault.noClear)) acc = new Array(L).fill(0);
          for (let k = 0; k < L; k++) {
            const p = Zr[k] * Zr[k] + Zi[k] * Zi[k];
            acc[k] += fault.noRound ? Math.floor(p / P2(cfg.log2k)) : rnd(p, cfg.log2k);
          }
          seg++;
          if (seg % K === 0) out.push(...acc);
        }
        if (!fault.noM5 || !prev) prev = X;
      }
      return out;
    }
    return { fft, merge, window, record };
  }

  /* ---------------------------------------------------------------- clock schedule ----- */
  const LOAD = 64, FFT = 2 * (3 * 15 + 9) + (16 + 3), M1 = 66, FD = 8 + 1 + 4 * 64 + 3;
  const cpb = (win) => (win === 'blackman' ? 3 : 2);
  const winLen = (win) => 13 + 128 * cpb(win);
  /* clock of every output word for an input stream with gaps and record starts */
  function clocks(gaps, firsts, log2k, win, extraFd = 0) {
    const kmask = (1 << log2k) - 1, out = [];
    let t = 0, lcnt = 0, hasPrev = false, seg = 0, prevAccept = -1;
    for (let j = 0; j < gaps.length; j++) {
      const a = Math.max(t, prevAccept + 1 + gaps[j]);
      prevAccept = a;
      if (firsts[j]) { hasPrev = false; seg = 0; lcnt = 0; }
      lcnt++;
      if (lcnt < N) { t = a + 1; continue; }
      let nxt = a + 1 + FFT + M1;
      if (hasPrev) {
        const win0 = nxt + FD + extraFd;
        if ((seg & kmask) === kmask) for (let k = 0; k < L; k++) out.push(win0 + 12 + cpb(win) + cpb(win) * k);
        seg = (seg & kmask) === kmask ? 0 : seg + 1;
        nxt = win0 + winLen(win);
      } else hasPrev = true;
      lcnt = 0;
      t = nxt;
    }
    return out;
  }

  /* ---------------------------------------------------------------- vector files ------- */
  const lines = (text) => text.split('\n').filter((l) => l.trim().length > 0);
  const ints = (l) => l.trim().split(/\s+/).map(Number);
  function parseIn(text) {
    const g = [], f = [], re = [], im = [];
    for (const l of lines(text)) { const v = ints(l); g.push(v[0]); f.push(v[1]); re.push(v[2]); im.push(v[3]); }
    return { gaps: g, firsts: f, re, im };
  }
  function parseOut(text) {
    const bin = [], psd = [], clk = [];
    for (const l of lines(text)) { const v = ints(l); bin.push(v[0]); psd.push(v[1]); clk.push(v[2]); }
    return { bin, psd, clk };
  }
  const WINDOW_OF = ['rect', 'hann', 'hamming', 'blackman'];
  /* replay one set: every word, its bin and its clock */
  function replay(cfg, inText, outText, C, fault = {}) {
    const x = parseIn(inText), y = parseOut(outText);
    const est = makeEstimator(cfg, C, fault);
    const words = [];
    let start = 0;
    for (let j = 1; j <= x.firsts.length; j++) {
      if (j === x.firsts.length || x.firsts[j]) {
        words.push(...est.record(x.re.slice(start, j), x.im.slice(start, j)));
        start = j;
      }
    }
    const clk = clocks(x.gaps, x.firsts, cfg.log2k, cfg.window, fault.fdLate ? 1 : 0);
    let value = 0, clock = 0, bin = 0;
    const n = Math.max(words.length, y.psd.length);
    for (let i = 0; i < n; i++) {
      if (words[i] !== y.psd[i]) value++;
      if (clk[i] !== y.clk[i]) clock++;
      if (y.bin[i] !== i % L) bin++;
    }
    return { words: words.length, expected: y.psd.length, value, clock, bin, samples: x.re.length,
             pass: value === 0 && clock === 0 && bin === 0 && words.length === y.psd.length };
  }
  /* lane file: vr vi q r s idx pr pi (s: 0 -> -1, 1 -> +1) */
  function laneCheck(mode, text, C) {
    let bad = 0, n = 0;
    for (const l of lines(text)) {
      const [vr, vi, q, r, s, idx, pr, pi] = ints(l);
      const [a, b] = laneAt(vr, vi, q, r, 2 * s - 1, idx, mode, C);
      if (a !== pr || b !== pi) bad++;
      n++;
    }
    return { n, bad, pass: bad === 0 && n > 0 };
  }
  /* deliberate faults: each must make at least one set fail */
  const FAULTS = [
    { id: 'trunc', name: 'safe scaling truncates instead of von Neumann rounding', f: { vnh: (v) => Math.floor(v / 2) } },
    { id: 'bfsign', name: 'BF2-2 multiplies by +j instead of -j', f: { bfSign: true } },
    { id: 'twsign', name: 'twiddles rotate the wrong way', f: { twSign: true } },
    { id: 'n7', name: "Table 1 normaliser N7 = 1346 instead of the best four-digit value", f: { N: (n) => { n[7] = 1346; return n; } } },
    { id: 'fd6', name: 'FD filter with six taps instead of eight', f: { fdTaps: 3 } },
    { id: 'fdj', name: 'FD filter multiplies by +j instead of -j', f: { fdPlusJ: true } },
    { id: 'winlate', name: 'window register one bin late', f: { winLate: true } },
    { id: 'noround', name: 'Save/Add truncates instead of rounding', f: { noRound: true } },
    { id: 'noclear', name: 'Save/Add never clears between groups', f: { noClear: true } },
    { id: 'nom5', name: 'M5 never holds the previous chunk', f: { noM5: true } },
    { id: 'fdlate', name: 'FD phase one clock longer', f: { fdLate: true } },
  ];
  return { N, L, E, G, WINDOWS, WINDOW_OF, bestTerms, constants, rotationError, twCtl, lane, laneAt, makeEstimator,
           clocks, replay, laneCheck, parseIn, parseOut, FAULTS, RULES };
})();
if (typeof module !== 'undefined') module.exports = Model;
