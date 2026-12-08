# Implementation

This document describes the estimator as it is built in `rtl/`, `hls/`, `matlab/` and
`python/mbwelch/`: the arithmetic, the memories, the shared CCSSI lane, the controller and its
clock schedule, the low-power measures, and where this repository departs from the paper. Every
implementation is bit-exact with the others; `vectors/` holds the words they must reproduce.

## 1. What is computed

A record x(n) (complex, W-bit two's complement) is cut into 64-sample chunks. Two consecutive
chunks form a 128-sample segment (50 % overlap), and K = 2^log2k segments are averaged into one PSD
of 128 bins:

```
X_c   = FFT64(chunk c) / 64                                 memory-based radix-2² FFT, safe scaling
E(n)  = (X_{c-1}(n) + X_c(n)) / 2                           -> Y(2n)        (Eq. 7)
D(n)  = (X_{c-1}(n) - X_c(n)) / 2
O(n)  = -j Σ_{p=0..3} c_p [D(n-p) - D(n+1+p)]               -> Y(2n+1)      (Eq. 8, 8-tap FD filter)
Yw(k) = h0 Y(k) + h1 [Y(k-1) + Y(k+1)] + h2 [Y(k-2) + Y(k+2)]               (window, Table 3)
P(k)  = Σ_{K segments} round(|Yw(k)|² / K)                                  (square, Save/Add)
```

Y = DFT128(segment)/128 holds exactly for the even bins; the odd bins are the half-bin values
D(n + ½), which need every bin of D: the exact kernel is K(d) = (1 + j cot(π(d − ½)/64))/64, and
the hardware keeps eight taps, d = −3 … 4, in their sinc form c_p = 2/(π(2p + 1)), as four-digit
integers ×2⁻¹⁴: 10432, 3472, 2086, 1488. The eight largest taps of the kernel hold 94.96 % of its
energy; the rest is the error of the merge, the same at every word length (`results/fd.json`,
figure `fd_merge.png`).

## 2. Arithmetic: three narrowing operations

Everything else is exact integer arithmetic.

| Operation | Definition | Where |
|---|---|---|
| safe scaling | `(v >> 1) \| (v & 1)`: halve with von Neumann rounding (unbiased, one OR gate; a half-sum of two W-bit words always fits W bits) | both radix-2 stages of every butterfly; E and D of the merge |
| rounding | `(p + 2^(e−1)) >> e`, half up | lane products (E = 14), Save/Add terms (e = log2k) |
| saturation | clamp to W bits | twiddled FFT words, FD outputs, window outputs |

The FFT returns X/64 because every one of its six radix-2 stages halves; E and D halve once more.
No saturation fired in any experiment or vector set (`saturations` columns in `docs/results.md`),
including the full-scale step input of `w16_fine_rect_k2_stress`.

## 3. The CCSSI lane

One lane (`rtl/mbw_lane.v`) multiplies a complex word v by

```
(-j)^q · (a_r + j s b_r) · N_idx / 2^14
```

and returns the exact product (W + 25 bits); the consumer rounds once.

* **Stage 1** (register `en1`): the trivial rotation (−j)^q is a swap and a negation; four
  branches form a_r·u_re, a_r·u_im, b_r·u_re, b_r·u_im, each the sum of **two** shifted copies of
  u (Gaussian term ROM `mbw_grom`, shifts 0 … 7); two adders combine them into
  g = (a + j s b) u.
* **Stage 2** (register `en2`): the normaliser or filter tap, **four** shifted copies of each
  component of g, added or subtracted (term ROM `mbw_nrom`, shifts 0 … 15).

The 25 entries of `mbw_nrom` are the twiddle normalisers N_0 … N_8, the FD taps c_0 … c_3 (index
9 … 12) and the window taps h_0, h_1, h_2 of the four windows (index 13 + 3·window + d). Every
constant is the best value with at most two (Gaussian coefficients) or four (normalisers, taps)
signed power-of-two digits; `python -m mbwelch emit` writes the ROMs for the RTL
(`rtl/mbw_consts.vh`), the HLS kernel (`hls/src/mbw_consts.h`) and MATLAB (`matlab/mbw_consts.m`).

Twiddle control for W64^e: with e = 16Q + e′, the lane uses q = Q, r = e′, s = −1 when e′ ≤ 8 and
q = Q + 1, r = 16 − e′, s = +1 otherwise, so nine Gaussian integers (r = 0 … 8, angles r·5.625°)
cover all 64 twiddles.

| r | angle | paper (Table 1) | N | fine | N |
|---:|---:|---:|---:|---:|---:|
| 0 | 0° | 1 | 16384 | 1 | 16384 |
| 1 | 5.625° | 10 + j1 | 1632 | 30 + j3 | 543 |
| 2 | 11.25° | 10 + j2 | 1608 | 15 + j3 | 1071 |
| 3 | 16.875° | 10 + j3 | 1569 | 56 + j17 | 280 |
| 4 | 22.5° | 12 + j5 | 1260 | 80 + j33 | 189 |
| 5 | 28.125° | 2 + j1 | 7328 | 15 + j8 | 964 |
| 6 | 33.75° | 10 + j6 | 1404 | 3 + j2 | 4544 |
| 7 | 39.375° | 10 + j7 | 1342 | 17 + j14 | 744 |
| 8 | 45° | 2 + j2 | 5824 | 9 + j9 | 1287 |

The paper's Gaussian integers place r = 5, 6 and 7 at 26.57°, 30.96° and 34.99°, 1.56°, 2.79° and
4.38° from their angles; the worst rotation error is 0.0765 and caps the SNR of the FFT at 31.4 dB.
The fine set (two signed digits per coefficient, radius ≤ 160, found by `ccssi.search_fine`) has
a worst error of 0.0023 for the same 50 shift-add adders (counted as if every rotation had its own
network) and reaches 55.7 dB.

Fig. 5 of the paper draws radius blocks ×0.625/×10, ×0.625/×10, ×0.5/×2, ×0.375/×12 and
×1.5/×3. Taken as drawn they do not give one gain for all angles (spread 36.3× with the blocks in
series, 1.38× when each is divided by its group radius), so every model here uses one four-digit
normaliser per angle instead (`ccssi.fig5_gains`).

## 4. Memories

| Memory | Words | Width | Role |
|---|---:|---:|---|
| M_1 … M_4 | 4 × 16 | 2W | the chunk being transformed: sample i = 16n₂ + 4n₁ + n₀ in bank (n₀ + n₁ + n₂) mod 4, address 4n₂ + n₁ |
| M_5 | 64 | 2W | X of the previous chunk (natural order) |
| D buffer | 64 | 2W | D(n) for the FD filter |
| Y buffer | 128 | 2W | Y(k): E in the even words, O in the odd words |
| Save/Add | 128 | 2W | the running sum of round(\|Yw\|²/K) |

All are `rtl/mbw_ram.v`: one write port, one synchronous read port with a read enable (the read
register holds when no word is needed). With the bank map, every butterfly of every pass reads one
word from each bank, so the four operands come in one clock; a barrel shifter rotates them by the
digit sum of the first operand (figure `memory_fft.png`). The FFT output is digit-reversed; the
merge reads X_c(k) at bank/address of digitrev(k).

## 5. Controller and schedule

Five phases per chunk (`rtl/mbw_top.v`, `python/mbwelch/schedule.py`); c = 3 clocks per bin for
the Blackman window (five taps), 2 otherwise:

| Phase | Clocks | Lane | What happens |
|---|---:|---|---|
| LOAD | 64 | idle | one sample per clock into the banks (`in_ready` = 1 only here) |
| FFT | 127 | 96 products | CH-1 and CH-2: one butterfly per three clocks, its outputs 1, 2, 3 through the lane on three consecutive clocks, the four words written back in place 8 clocks after the read (3·15 + 9 = 54 clocks each); CH-3: one butterfly per clock, no twiddles (16 + 3 = 19) |
| M1 | 66 | idle | E and D from M_5 and the banks; M_5 ← X_c |
| FD | 268 | 256 products | 8-word shift register filled (8), read latency (1), one tap per clock, four per odd bin, last write (3) |
| WIN | 13 + 128c | 256 or 384 products | 5-word window register, c taps per bin through the lane, square unit, Save/Add; bin k of a completed group leaves on `out_*` at WIN clock 12 + c + c·k |

A chunk takes 794 clocks (922 with Blackman). The first chunk of a record only fills M_5
(LOAD, FFT, M1: 257 clocks). The steady-state input rate is 64/794 = 0.0806 samples per clock, and
the lane is busy 76.6 % of the clocks (79.8 % with Blackman). Input pauses (`in_valid` = 0) only
stretch LOAD; every word of every vector set appears at the clock the cycle model predicts
(the RTL test bench checks it; figure `schedule.png` shows a trace).

Pipeline of one CH-1/CH-2 butterfly, from the RTL: read (clock 0), BF2-1 (1), −j and BF2-2 (2),
lane stage 1 for y₁, y₂, y₃ (3, 4, 5), stage 2 (4, 5, 6), round and saturate (5, 6, 7), write
of the four words (8).

## 6. Low-power measures (`LP` parameter)

| Measure | Effect (w16_paper_hann_k4, 14 chunks, Icarus Verilog) |
|---|---|
| read enables on every memory | bank read registers −9.8 % toggles; M_5, D and Y buffers −34.3 % |
| clock enables of the lane registers (en1, en2) and operand isolation (an idle lane sees zero operands) | lane registers −3.4 % |
| total over all listed registers | 1,709,560 toggles with LP = 1 against 1,918,543 with LP = 0: −10.9 % |

These are register-bit toggle counts from simulation (`scripts/rtl_activity.py`), a measure that
relates to dynamic power; they are not a power measurement. LP = 0 gives bit-identical words at
identical clocks (`scripts/run_rtl.py --lp 0`).

## 7. HLS kernel

`hls/src/mbw_top.cpp`: `mbw_top(stream<mbw_in>&, stream<mbw_out>&, window, log2k)` consumes one
chunk per call (AXI-Stream in and out, AXI-Lite for the configuration) and writes the 128 PSD words
of a group when the chunk completes one. `#pragma HLS ALLOCATION function instances=lane limit=1`
keeps one lane, as in the RTL; the banks are partitioned so a butterfly reads its four operands in
one clock; the FFT passes with twiddles are pipelined with II = 3 (one lane product per clock), the
other loops with II = 1. The word length and the constant set are compile-time (`MBW_W`,
`MBW_MODE`). `scripts/run_hls_csim.py` compiles the kernel and its test bench with g++ for every
vector set, with stand-in `ap_int.h`/`hls_stream.h` (`hls/csim_compat/`) or the official headers
(`--ap-include`); `vitis_hls -f hls/run_hls.tcl` runs C simulation, synthesis and IP export.

## 8. Differences from the paper

* **One lane, phases in sequence.** The paper shares "the micro-rotation resources of the CCSSI
  unit" among the FFT, the FD filter and the window filter. Here one lane does every product, so
  the phases of a chunk run one after the other: 0.0806 samples per clock. Table 5 reports
  120 Msps; with this schedule that rate would take a 1.49 GHz clock, so reaching it at an Artix-7
  clock takes overlapping phases or more than one lane. The Vivado clock of this RTL is pending.
* **Normalisers.** One four-digit normaliser per angle instead of the radius blocks of Fig. 5
  (section 3).
* **Second constant set.** Every result is also given for the fine constants, to show where the
  datapath's accuracy ends.
* **FD filter accuracy.** On white noise the expected odd-bin SNR of any 8-tap kernel is at most
  12.98 dB (energy bound); Table 2 reports up to 51.46 dB (8 taps). The odd/even pattern of
  Table 2 (8.14, 37.86, 15.21, 50.08, 20.67, 51.46) does not appear for any kernel tried here; the
  Lagrange kernel alternates by about 0.1 dB (`results/fd.json`).
* **Test signals.** The paper's ECoG and fNIR records (BNCI) are not redistributed here; the
  experiments use synthetic ECoG-like and fNIRS-like signals, noise, tones and photographs.
  `signals.load_record` reads a record from a `.mat`/`.csv` file if you have one.
