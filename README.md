# Low-complexity multiplierless Welch estimator based on a memory-based FFT

[![ci](https://github.com/VKHS/Low-complexity-multiplierless-welch-estimator-based-on-memory-based-FFT/actions/workflows/ci.yml/badge.svg)](https://github.com/VKHS/Low-complexity-multiplierless-welch-estimator-based-on-memory-based-FFT/actions/workflows/ci.yml)
[![paper](https://img.shields.io/badge/doi-10.1142%2FS0218126622200031-blue)](https://doi.org/10.1142/S0218126622200031)
[![license](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Bit-accurate and cycle-accurate models, synthesizable Verilog, Vitis HLS C++ and MATLAB code of the
Welch power-spectral-density estimator of

> AbdolVahab Khalili Sadaghiani, Samad Sheikhaei, Behjat Forouzandeh. **Low Complexity
> Multiplierless Welch Estimator Based on Memory-Based FFT.** *Journal of Circuits, Systems and
> Computers* 31(15), 2220003 (2022). [doi:10.1142/S0218126622200031](https://doi.org/10.1142/S0218126622200031)

The estimator computes a 128-point Welch PSD with 50 % overlap from 64-sample chunks: each chunk
goes once through a memory-based radix-2² FFT, two consecutive chunk spectra are merged into the
spectrum of their 128-sample segment (even bins exactly, odd bins with an 8-tap half-bin
fractional-delay filter), a window is applied in the frequency domain, and K segments are averaged
by a Save/Add unit. Every product, the FFT twiddles, the FD filter taps and the window taps,
is a shift-and-add in **one lane of the combined coefficient selection and shift-and-add
implementation (CCSSI)**: there is no multiplier and no DSP slice. This repository builds the estimator in five implementations that
agree bit for bit, measures its accuracy against the word length on synthetic biomedical signals
and on twelve photographs at their own sizes plus a resolution ladder from QCIF to 1080p, and gives
every result for the constants of the paper (Table 1) and for a second, finer constant set. It also
builds the estimator with an ordinary-multiplier lane and a CORDIC lane in place of the CCSSI lane
and compares the three in accuracy, area, logic depth and switching activity.

**Results page:** [`artifact/index.html`](artifact/index.html) is a self-contained page with every
number of this README, the evidence behind each one, and checks that re-run in the browser: an
independent JavaScript model of the estimator replays all golden vectors, clock by clock (download
the file and open it; no network access needed). The full tables are in
[`docs/results.md`](docs/results.md); the design is described in
[`docs/implementation.md`](docs/implementation.md).

## At a glance

| | Value | Basis |
|---|---|---|
| Estimator | 128-point Welch PSD, 50 % overlap, 64-sample chunks, rectangular / Hann / Hamming / Blackman window (1, 3, 3, 5 taps in frequency, Table 3), K = 2^log2k segments per PSD (4-bit log2k) | all implementations |
| Multipliers | **none**: one CCSSI lane (two signed digits per Gaussian coefficient, four per normaliser or tap); Yosys maps it to **0 DSP48E1** at every word length | RTL, Yosys |
| Multiplier and CORDIC lanes | drop into the same estimator (`MODE` = 2, 3). At equal accuracy CCSSI is smaller and 3.5× shallower than the CORDIC (fine set against 10 micro-rotations, W = 16: 2,594 against 3,014 LUT, 21 against 73 cells on the longest path); the DSP multiplier lane takes 176 LUT + 4 DSP48E1; against exact Welch all lanes agree within 0.2 dB on four of five signals | Yosys, Icarus Verilog, `scripts/compare_lanes.py` |
| Schedule | **794 clocks** per chunk (922 with Blackman), 257 for the first chunk of a record: 0.0806 samples per clock; the lane is busy 76.6 % of the clocks | cycle model = RTL, word by word |
| FFT alone | SNR **31.4 dB** with the paper's constants (Table 1 places r = 5, 6, 7 up to 4.38° off), **55.7 dB** with the fine constants, the same 50 shift-add adders | 400 random chunks, W = 8 … 24 |
| PSD against exact Welch | levels off at the limit of the 8-tap merge: ECoG-like **34.8 dB**, fNIRS-like 63.9 dB, pink 34.8 dB, white 20.2 dB; the merge also lifts weak high-frequency bins by up to 9.4 dB (ECoG-like) | float model of the algorithm against exact Welch |
| PSD against the float model | ECoG-like at W = 16: 67.2 dB (paper's constants), 73.1 dB (fine); about 6 dB per bit up to W = 12 | the cost of the word length alone |
| Half-bin filter | 8 taps keep 94.96 % of the kernel energy, which bounds the expected odd-bin SNR on white noise at **12.98 dB** for any 8-tap kernel (the truncated kernel measures 12.99 dB on the test record); Table 2 of the paper reports 51.46 dB | energy bound, four kernels measured |
| 12 photographs | 384 × 191 to 1411 × 1411 pixels, every row a record: 47.6 to 67.7 dB against the float model at W = 12; against exact Welch each reaches its merge limit at W = 16, 21.8 to 57.7 dB | `results/photos.json` |
| Resolution ladder | QCIF to 1080p of three photographs at W = 12 and 16: larger frames allow larger K and reach higher SQNR; W = 16 adds 1.7 to 15.5 dB against the float model and changes the SQNR against exact Welch by ≤ 0.3 dB | `results/ladder.json` |
| Low-power measures | read enables, lane clock enables and operand isolation: **10.9 %** fewer register toggles at identical outputs | Icarus Verilog, LP = 1 against LP = 0 |
| Verification | 15 vector sets (4 with the multiplier and CORDIC lanes), 5,248 PSD words, 2,816 lane outputs: Python, RTL (LP = 1 and LP = 0), HLS C simulation, Octave and the page's JavaScript model all pass; 15 of 15 RTL mutants fail the vectors | `scripts/verify_all.py`, `scripts/mutation_test.py` |
| FPGA, the paper | 0 DSP, 2448 LUT, 2474 FF, 120 Msps, 96 mW (Artix-7, Table 5) | quoted |
| FPGA, this repository's RTL | Yosys (W = 16, paper's constants): 4,968 LUT, 1,825 FF, 2 RAMB18, 0 DSP; Vivado: ${\color{red}\textsf{pending}}$ | `scripts/vivado_synth.tcl` not run yet |

## Architecture

![Architecture](figures/architecture.png)

**One shared CCSSI lane.** The input commutator writes sample i = 16n₂ + 4n₁ + n₀ of a chunk to
bank (n₀ + n₁ + n₂) mod 4 at address 4n₂ + n₁; the barrel shifter brings the four operands of a
butterfly into order; the radix-2² butterfly halves after each of its two radix-2 stages with von
Neumann rounding (`(v ≫ 1) | (v & 1)`), so the FFT returns X/64 and never overflows. Butterfly
outputs y₁, y₂, y₃ go through the CCSSI lane for their twiddles and are written back in place. After
the FFT, the BF selector forms E = (X₁ + X₂)/2 (the even bins of the segment) and D = (X₁ − X₂)/2
from the previous chunk's spectrum in M_5 and the current one; the FD filter (an 8-word shift
register folded onto the lane, four taps per odd bin) gives O(n) = −j Σ c_p [D(n − p) − D(n + 1 + p)];
the window filter (a 5-word register, also on the lane), the squarer and the Save/Add memory
produce one PSD word per bin after K segments. The controller runs the five phases of a chunk one
after the other, because they share the lane.

### Memory-based FFT

![Memory-based FFT](figures/memory_fft.png)

(a) The bank map: every sample of a chunk and the bank and address that hold it. (b) In each of
the three radix-4 passes, the four operands of every butterfly lie in four different banks: one
read and one write per bank per butterfly, no conflict. (c) The radix-2² butterfly with safe
scaling. (d) CH-1 and CH-2 issue a butterfly every three clocks, because the lane rotates its
three twiddled outputs on three consecutive clocks; the offsets are those of `rtl/mbw_top.v`
(read, BF2-1, BF2-2, two lane stages, rounding, write eight clocks after the read).

### The CCSSI lane

![CCSSI lane](figures/ccssi_lane.png)

The lane computes ((−j)^q (a_r + j s b_r) v) · N_idx exactly. Stage 1: the trivial rotation
(−j)^q (a swap and a negation) and four micro-rotation branches, each two shifted copies of its
operand; stage 2: the normaliser or filter tap, four shifted copies. The term ROMs hold the nine
Gaussian integers of a constant set and 25 normalisers and taps (twiddles, FD filter, four windows);
`python -m mbwelch emit` writes them for the RTL, the HLS kernel and MATLAB from one source.

### Schedule and an RTL trace

![Schedule](figures/schedule.png)

(a) Clocks and lane operations of each phase of a chunk. (b) An Icarus Verilog trace of `mbw_top`
(W = 16, Hann, K = 4) over five chunks: the first chunk of the record only fills M_5; each further
chunk forms one segment; after four segments the PSD leaves during the WIN phase. (c) The first PSD
words, clock by clock: bin k appears at WIN clock 12 + c + c·k (c = 2), one word every two clocks.

### Constants

![CCSSI constants](figures/ccssi_constants.png)

(a) The twiddles the lane realises for r = 0 … 8: the Gaussian integers of Table 1 put r = 5, 6, 7
at 26.57°, 30.96° and 34.99° instead of 28.125°, 33.75° and 39.375°. (b) Rotation error per angle.
(c) The fine set (two signed digits per coefficient, radius ≤ 160, `ccssi.search_fine`) has a 34×
smaller worst error for the same 50 adders and lies below the curve of the common-radius sets;
Table 1 lies far above it. (d) Fig. 5 of the paper taken as drawn does not give one twiddle gain:
the gains spread 36.3× (blocks in series) or 1.38× (each divided by its group radius), so the
models use one four-digit normaliser per angle.

| r | angle | paper (Table 1) | N (×2⁻¹⁴) | rotation error | fine | N (×2⁻¹⁴) | rotation error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5.625° | 10 + j1 | 1632 | 1.8·10⁻³ | 30 + j3 | 543 | 1.7·10⁻³ |
| 2 | 11.25° | 10 + j2 | 1608 | 1.4·10⁻³ | 15 + j3 | 1071 | 1.0·10⁻³ |
| 3 | 16.875° | 10 + j3 | 1569 | 3.1·10⁻³ | 56 + j17 | 280 | 2.6·10⁻⁴ |
| 4 | 22.5° | 12 + j5 | 1260 | 2.1·10⁻³ | 80 + j33 | 189 | 2.3·10⁻³ |
| 5 | 28.125° | 2 + j1 | 7328 | 2.7·10⁻² | 15 + j8 | 964 | 9.5·10⁻⁴ |
| 6 | 33.75° | 10 + j6 | 1404 | 4.9·10⁻² | 3 + j2 | 4544 | 1.0·10⁻³ |
| 7 | 39.375° | 10 + j7 | 1342 | 7.6·10⁻² | 17 + j14 | 744 | 1.7·10⁻³ |
| 8 | 45° | 2 + j2 | 5824 | 5.4·10⁻³ | 9 + j9 | 1287 | 1.9·10⁻⁴ |

## Accuracy

![Accuracy against word length](figures/accuracy.png)

Two references separate the two sources of error. *Against the float model* (solid) compares the
hardware with the same algorithm in double precision (8-tap merge, exact twiddles and taps): the
cost of the word length and the constants. *Against exact Welch* (dashed) compares with a
time-domain window and a 128-point FFT: the cost of the algorithm as well. (a) The FFT alone:
Table 1's rotation errors cap the SNR at 31.4 dB. (b–f) PSD SQNR of five signals: against exact
Welch every curve levels off by W = 10 to 14, at the merge limit (grey) for the ECoG-like,
fNIRS-like, pink and white signals and 5 to 8 dB below it for the three-tone signal, where the
error of the constants adds to that of the merge; against the float model the fine constants gain
about 6 dB per bit and level off at 54 to 106 dB, the paper's constants between 37 and 84 dB.

| Signal | merge limit | W = 8 | W = 10 | W = 12 | W = 16 | W = 24 |
|---|---:|---:|---:|---:|---:|---:|
| ECoG-like (fs = 1 kHz) | 34.8 | 32.2 / 32.7 | 46.9 / 45.8 | 58.6 / 58.7 | 67.2 / 73.1 | 67.4 / 72.9 |
| fNIRS-like (fs = 10 Hz) | 63.9 | 38.0 / 37.9 | 51.0 / 52.3 | 60.9 / 61.4 | 81.9 / 86.2 | 83.6 / 106.3 |
| pink noise | 34.8 | 23.6 / 23.8 | 38.6 / 37.9 | 51.8 / 50.2 | 59.7 / 71.7 | 59.8 / 73.4 |
| white noise | 20.2 | 18.0 / 18.3 | 31.8 / 33.5 | 36.7 / 45.3 | 37.4 / 54.3 | 37.4 / 54.4 |
| three tones | 58.9 | 29.1 / 29.1 | 44.6 / 45.9 | 50.0 / 55.3 | 52.0 / 54.9 | 52.1 / 54.8 |

PSD SQNR in dB against the float model, paper's / fine constants (Hann, K = 8, 129 chunks); the
merge limit is the float model against exact Welch. All values against exact Welch are in
[`docs/results.md`](docs/results.md).

![PSD examples](figures/psd_examples.png)

The SQNR weighs bins by their power, so the per-bin picture matters as well. (a) ECoG-like: the
8-tap merge lifts the weak bins above 60 Hz by 3.3 to 9.4 dB in the float model and by up to
11.0 dB in the hardware; the word length sets the floor of one PSD word (dotted). (b) fNIRS-like: at
W = 12, 14 of the 65 one-sided bins fall below one PSD word and read 0 (triangles); at W = 16 every
bin is resolved. The merge lifts the trough between 0.4 and 1 Hz by up to 14.4 dB.

![Half-bin merge](figures/fd_merge.png)

(a) The exact half-bin kernel and the eight taps the hardware keeps (94.96 % of its energy).
(b) SNR of the odd bins on white noise for four kernels and the energy bound
−10 log₁₀(1 − kept energy): 12.98 dB for 8 taps, which the truncated kernel reaches (12.99 dB on the
test record); the paper's Table 2 (grey diamonds, quoted) reports up to 51.46 dB and alternates
between odd and even tap counts. (c) The PSD SQNR after the merge depends on the signal: steep
spectra score higher because the SQNR weighs the strong bins, whose distant neighbours carry
little power.

![Windows](figures/windows.png)

![Averaging](figures/averaging.png)

The windows are applied in the frequency domain with their 14-bit taps (the highest side lobes of
the realised windows are within 0.21 dB of the ideal ones). With each window the SQNR of the
ECoG-like record against exact Welch is the same at W = 12 and W = 16 and with either constant set
(30.3 to 34.6 dB from Blackman to rectangular): the merge sets it, not the taps or the word length. The Save/Add unit rounds each term by log₂K bits before adding it: the
spread of a PSD bin follows Welch's formula for Hann with 50 % overlap within 2.1 % for
K = 1 … 64, and the SQNR against the float model even rises with K.

## Photographs at several sizes

![Twelve photographs](figures/photographs.png)

Twelve photographs from the scikit-image sample data at their own sizes, from 384 × 191 (page) to
1411 × 1411 (retina), drawn to one scale and converted to 8-bit luma (ITU-R BT.601). Every row of
pixels is a record of the estimator: x = (luma − 128)·2^(W−8), cut into 64-pixel chunks, with K the
largest power of two ≤ 16 that fits a row. The mean of the PSD words of all rows is the horizontal
power spectrum of the photograph.

![Row spectra](figures/photo_spectra.png)

The hardware spectra follow the float model of the algorithm. In nine photographs the float model
stays within 2.5 dB of exact Welch at every frequency; where a smooth photograph (cell, clock,
retina) has little high-frequency power, the 8-tap merge lifts those bins by 12 to 14 dB, at
W = 12 and W = 16 alike; only cell shows a W = 12 rounding floor on top.

![SQNR of the photographs](figures/photo_sqnr.png)

| Photograph | Size | K | W = 8 | W = 10 | W = 12 | W = 16 | W = 16, fine | vs exact (W = 16) | merge limit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| page | 384 × 191 | 4 | 32.3 | 44.1 | 53.1 | 55.3 | 72.5 | 35.2 | 35.1 |
| coins | 384 × 303 | 4 | 33.8 | 45.8 | 55.0 | 57.8 | 67.5 | 37.9 | 37.8 |
| clock | 400 × 300 | 4 | 28.0 | 42.9 | 54.8 | 69.3 | 73.7 | 31.7 | 31.7 |
| chelsea | 451 × 300 | 4 | 23.0 | 37.3 | 47.6 | 51.5 | 60.3 | 21.8 | 21.8 |
| coffee | 600 × 400 | 8 | 35.7 | 48.0 | 58.8 | 63.3 | 71.6 | 32.4 | 32.3 |
| camera | 512 × 512 | 4 | 35.6 | 47.9 | 58.9 | 63.5 | 71.9 | 32.4 | 32.4 |
| immunohistochemistry | 512 × 512 | 4 | 31.4 | 44.1 | 55.8 | 61.6 | 73.2 | 33.5 | 33.4 |
| rocket | 640 × 427 | 8 | 36.2 | 48.6 | 60.4 | 70.8 | 79.1 | 38.3 | 38.3 |
| cell | 550 × 660 | 4 | 32.8 | 45.2 | 57.4 | 82.6 | 82.8 | 57.7 | 57.7 |
| motorcycle | 741 × 500 | 8 | 32.2 | 44.9 | 54.8 | 57.6 | 67.3 | 29.0 | 29.0 |
| hubble_deep_field | 1000 × 872 | 8 | 39.8 | 51.5 | 64.4 | 75.4 | 84.7 | 46.9 | 46.9 |
| retina | 1411 × 1411 | 16 | 37.8 | 56.1 | 67.7 | 81.8 | 86.4 | 50.0 | 50.0 |

PSD SQNR in dB against the float model with the paper's constants (and the fine constants at
W = 16), against exact Welch, and the merge limit (float model against exact Welch).

![Resolution ladder](figures/resolution_ladder.png)

(a) The same photograph at QCIF, CIF, VGA, 720p and 1080p (centre crop to the aspect ratio,
Lanczos resampling), drawn to one scale; retina and Hubble deep field were run the same way.
(b) Against the float model, W = 16 adds 1.7 to 15.5 dB, the more the larger the frame and K.
(c) Against exact Welch the word length changes the SQNR by ≤ 0.3 dB; larger frames reach higher
SQNR through larger K and steeper spectra. (d) The spectra steepen as the frame grows (α of exact
Welch up to 4.5 at 1080p, where the frames are upsampled); the merge flattens the hardware slope to
2.1 to 2.9 at 720p and 1080p, and W moves it by at most 0.08. (e) Clocks per pixel approach
794/64 = 12.4 as the rows grow.

| Source | Size | W | K | SQNR vs float | SQNR vs exact | α exact | α hardware |
|---|---|---:|---:|---:|---:|---:|---:|
| retina | QCIF | 12 | 1 | 40.5 | 14.2 | 1.71 | 1.52 |
| retina | 1080p | 12 | 16 | 59.9 | 38.6 | 3.31 | 2.21 |
| retina | 1080p | 16 | 16 | 70.1 | 38.7 | 3.31 | 2.15 |
| hubble_deep_field | QCIF | 12 | 1 | 57.7 | 39.1 | 1.14 | 1.16 |
| hubble_deep_field | 1080p | 12 | 16 | 65.0 | 51.1 | 3.50 | 2.88 |
| hubble_deep_field | 1080p | 16 | 16 | 80.5 | 51.4 | 3.50 | 2.80 |
| motorcycle | QCIF | 12 | 1 | 44.1 | 21.8 | 1.45 | 1.43 |
| motorcycle | 1080p | 12 | 16 | 60.1 | 34.9 | 4.47 | 2.91 |
| motorcycle | 1080p | 16 | 16 | 66.1 | 34.9 | 4.47 | 2.90 |

## Implementation details

![Implementation](figures/implementation.png)

(a) Yosys `synth_xilinx -family xc7` cell counts against W for both constant sets: no DSP slice at
any W; the paper's Vivado figures (Table 5) are drawn for reference. (b) With the paper's
constants the one CCSSI lane takes 41 to 47 % of the LUTs (45 to 51 % with the fine constants).
(c) Register-bit toggles per block, measured in Icarus Verilog with the low-power measures on and
off: read enables, clock enables of the lane and operand isolation remove 10.9 % of the toggles
(34 % in the merge buffers). (d) 448 words of 2W bits hold the chunk, the previous chunk spectrum,
the merge buffers and the averages.

| W | Constants | LUT | of which the lane | FF | CARRY4 | LUTRAM cells | Block RAM | DSP |
|---:|---|---:|---:|---:|---:|---:|---|---:|
| 8 | paper | 3,313 | 1,543 | 1,153 | 318 | 48 | – | 0 |
| 10 | paper | 3,782 | 1,693 | 1,337 | 345 | 58 | – | 0 |
| 12 | paper | 4,220 | 1,819 | 1,473 | 402 | 32 | 2 RAMB18 | 0 |
| 16 | paper | 4,968 | 2,089 | 1,825 | 480 | 46 | 2 RAMB18 | 0 |
| 16 | fine | 5,365 | 2,450 | 1,830 | 492 | 46 | 2 RAMB18 | 0 |
| 24 | paper | 6,393 | 2,619 | 2,529 | 654 | 64 | 2 RAMB36 | 0 |

Yosys 0.33 technology-mapping counts, not Vivado results (all ten builds are in
[`docs/results.md`](docs/results.md)).

| Phase | Clocks | Lane operations | Bank reads | Bank writes |
|---|---:|---:|---:|---:|
| LOAD | 64 | 0 | 0 | 64 |
| FFT (CH-1, CH-2, CH-3) | 127 (54 + 54 + 19) | 96 | 192 | 192 |
| M1 (merge: E, D, M_5) | 66 | 0 | 64 | 0 |
| FD (8-tap filter) | 268 | 256 | 0 | 0 |
| WIN (window, square, Save/Add) | 269 (397 Blackman) | 256 (384) | 0 | 0 |
| chunk | **794** (922) | 608 (736) | 256 | 256 |

### FPGA figures

| Design (Artix-7) | DSP | LUT | FF | Throughput (Msps) | Power (mW) |
|---|---:|---:|---:|---:|---:|
| Proposed Welch estimator, the paper (Table 5, quoted) | 0 | 2448 | 2474 | 120 | 96 |
| Welch estimator with the radix-2-4 FFT, the paper (Table 5, quoted) | 64 | 2443 | 2575 | 85 | 188 |
| Welch estimator with the FFT based on single CORDIC, the paper (Table 5, quoted) | 0 | 2486 | 2648 | 75 | 119 |
| This repository's RTL, W = 16, Vivado | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ |

`vivado -mode batch -source scripts/vivado_synth.tcl -tclargs 16 0` (W = 16, paper's constants;
xc7a35tcpg236-1 and a 10 ns clock unless two more arguments say otherwise) synthesises, places and
routes `mbw_top` out of context and writes the utilisation, timing and power reports;
[`artifact/data/fpga_measured.template.json`](artifact/data/fpga_measured.template.json) says how
to carry them to the results page. The throughput of the single-lane RTL is 0.0806 samples per
clock times its clock frequency.

### Notes on the paper

These follow from the models and are reproduced by the scripts named.

* **Table 1 angles.** The Gaussian integers 2 + j1, 10 + j6 and 10 + j7 lie 1.56°, 2.79° and
  4.38° from 5π/32, 3π/16 and 7π/32; this rotation error (0.0765) caps the FFT at 31.4 dB whatever
  the word length (`results/fft.json`, `results/ccssi.json`).
* **Fig. 5.** The radius blocks as drawn give twiddle gains that differ by 36.3× between angles
  (1.38× even when each is divided by its group radius); the models use one normaliser per angle.
* **Table 2.** With 8 taps the expected odd-bin SNR on white noise is at most 12.98 dB for any
  kernel, and no kernel tried here shows the odd/even swing of Table 2 (8.14 to 51.46 dB); the
  merge, not the word length, sets the accuracy against exact Welch (`results/fd.json`,
  `results/accuracy.json`).
* **Throughput.** With one lane the phases of a chunk run one after the other: 64 samples per 794
  clocks. The 120 Msps of Table 5 would need a 1.49 GHz clock with this schedule; reaching it at an
  Artix-7 clock takes overlapping phases or more than one lane.
* **Table 4.** The SQNR values of the paper (10.6 dB and 24.7 dB at WL = 10 for the BNCI ECoG and
  fNIR records) are not compared here: the records are not redistributed, and the experiments use
  synthetic ECoG-like and fNIRS-like signals instead (`signals.load_record` reads a record file).

## Ordinary multiplication, CORDIC and CCSSI

Every product of the estimator runs through one lane: the 96 twiddles of each FFT and the 512 FD
and window taps of each segment (640 with Blackman). To compare CCSSI with the usual alternatives,
the repository builds that lane in two more ways, a complex multiplication by coefficients from a
ROM and a CORDIC rotation, and runs the same estimator, the same schedule and the same tests with
each. The three lanes are plug-compatible: the same ports, two register stages and an exact
product with E = 14 fraction bits that the consumer rounds once and saturates. The controller, the
794-clock schedule, the memories and the merge do not change, so every difference below is the
arithmetic of the lane. One parameter selects the lane everywhere: `MODE` = 0 and 1 the CCSSI lane with the
paper's or the fine constants, 2 the multiplier, 3 the CORDIC (`Config(mode=...)` in Python,
`-DMBW_MODE` in the HLS kernel, `mbw_cfg(w, mode, ...)` in MATLAB).

![Three lanes](figures/lane_methods.png)

| | Ordinary multiplication (`rtl/mbw_lane_mult.v`) | CORDIC (`rtl/mbw_lane_cordic.v`) | CCSSI (`rtl/mbw_lane.v`) |
|---|---|---|---|
| twiddle W64^e | (−j)^q · (C_r + j s S_r) | (−j)^q, then NI = 10 micro-rotations by ±atan 2⁻ⁱ, then K₁₀ | (−j)^q · (a_r + j s b_r) · N_r |
| constants | C_r = round(2¹⁴ cos rπ/32), S_r = round(2¹⁴ sin rπ/32): 16-bit integers | angles round(2¹⁶ rπ/32), arctangents round(2¹⁶ atan 2⁻ⁱ), K₁₀ = 9952 · 2⁻¹⁴ (four signed digits) | Gaussian integers with two signed digits per coefficient, normalisers with four |
| stage 1 | four (W + 3) × 16-bit products | 10 add-subtract stages on x, y (W + 8 bits, 4 guard bits) steered by z (18 bits); bypassed for r = 0 and taps | four branches of two shifted copies, two adders |
| stage 2 | two adders: u_re C ∓ u_im S, u_im C ± u_re S | four-term shift-and-add normaliser (K₁₀, 2¹⁴ or the tap), drop 4 guard bits | four-term shift-and-add normaliser or tap |
| ROM | 25 × (16 + 16) bits | 9 angles, 10 arctangents, 25 normalisers and taps | 9 Gaussian integers, 25 normalisers and taps |
| adders / multipliers | 2 / 4 | 36 / 0 | 12 / 0 |
| FD and window taps | C = tap, S = 0 | no rotation, the normaliser is the tap | r = 0, the normaliser is the tap |

The filter taps are the same integers (×2⁻¹⁴) in every lane, so the FD filter and the window give
identical outputs; only the twiddles differ, and each lane takes its error from a different place.
The multiplier's only error is the rounding of its coefficients, at most 2⁻¹⁵ per component
(√2 · 2⁻¹⁵ = 4.3·10⁻⁵ in magnitude; the worst twiddle is 3.3·10⁻⁵ off). After ten micro-rotations the
CORDIC's residual angle is at most atan 2⁻⁹ = 1.95·10⁻³, and its worst error is 1.9·10⁻³; from
fourteen micro-rotations on, the four-digit K (9952 · 2⁻¹⁴ = 0.607422 against 0.607253) sets a floor
of 2.8·10⁻⁴. CCSSI multiplies exactly by integers, so its error is the angle of its Gaussian
integers: 7.6·10⁻² for Table 1, 2.3·10⁻³ for the fine set. A CORDIC needs 5 micro-rotations to
match the worst error of Table 1 (6 to match its FFT SNR) and 10 to match the fine set; NI = 10 is
the CORDIC lane of the estimator.

![Accuracy of the three lanes](figures/lane_accuracy.png)

(a) The twiddle error per angle; r = 0 is exact in every lane. (b) Accuracy against LUTs at
W = 16: the CORDIC with 4 … 16 micro-rotations, the multiplier with 4 … 14 coefficient bits mapped
to LUTs, the two CCSSI sets and the DSP multiplier. (c) The FFT alone: the twiddle error of each
lane sets its plateau; the multiplier gains about 6 dB per bit up to W = 18 and levels off at
92.9 dB. (d) The whole estimator on the ECoG-like signal against the float model (solid) and
against exact Welch (dashed).

| Lane | worst twiddle error | FFT SNR, W = 16 | FFT SNR, W = 24 |
|---|---:|---:|---:|
| CCSSI, Table 1 | 7.6·10⁻² | 31.3 | 31.4 |
| CCSSI, fine | 2.3·10⁻³ | 55.6 | 55.7 |
| CORDIC, NI = 10 | 1.9·10⁻³ | 57.3 | 57.5 |
| multiplier, 14-bit coefficients | 3.3·10⁻⁵ | 71.0 | 92.9 |

SNR in dB of the 64-point FFT against FFT(x)/64, 400 random chunks (`results/methods.json`).

| Signal | merge limit | CCSSI, Table 1 | CCSSI, fine | CORDIC, NI = 10 | multiplier |
|---|---:|---:|---:|---:|---:|
| ECoG-like | 34.8 | 67.2 / 34.8 | 73.1 / 34.7 | 79.0 / 34.8 | 81.7 / 34.8 |
| fNIRS-like | 63.9 | 81.9 / 64.0 | 86.2 / 64.1 | 85.3 / 64.1 | 85.7 / 64.2 |
| pink noise | 34.8 | 59.7 / 34.9 | 71.7 / 34.8 | 76.2 / 34.8 | 76.4 / 34.8 |
| white noise | 20.2 | 37.4 / 20.2 | 54.3 / 20.2 | 60.8 / 20.2 | 68.4 / 20.2 |
| three tones | 58.9 | 52.0 / 51.2 | 54.9 / 53.5 | 66.8 / 58.3 | 84.1 / 58.9 |

PSD SQNR in dB at W = 16, against the float model / against exact Welch (Hann, K = 8, 129
chunks); W = 12 and W = 24 are in [`docs/results.md`](docs/results.md).

![Cost of the three lanes](figures/lane_cost.png)

(a) LUTs of each lane alone against W (Yosys `synth_xilinx -family xc7`; the multiplier once in
DSP48E1 slices and once in LUTs with `-nodsp`). (b) The whole estimator at W = 16: everything but
the lane takes 2,875 to 2,915 LUT in every build. (c) Cells on the longest register-to-register
path (LUT, CARRY4 and MUXF cells, Yosys `ltp`): each micro-rotation adds about 7. (d) Net toggles
per lane operation of the mapped lanes on the 1,312 lane operations of an estimator run
(ECoG-like, W = 16, three chunks), simulated in Icarus Verilog with Yosys's cell models.

| Lane, W = 16 | LUT | FF | CARRY4 | MUXF7/8 | DSP48E1 | cells on the longest path | net toggles per operation |
|---|---:|---:|---:|---:|---:|---:|---:|
| CCSSI, Table 1 | 2,112 | 156 | 192 | 586 | 0 | 21 | 2,001 |
| CCSSI, fine | 2,594 | 161 | 204 | 798 | 0 | 21 | 2,457 |
| CORDIC, NI = 10 | 3,014 | 148 | 392 | 839 | 0 | 73 | 3,353 |
| multiplier, LUTs | 2,742 | 213 | 82 | 504 | 0 | 23 | 1,180 |
| multiplier, DSP48E1 | 176 | 73 | 46 | 0 | 4 | 12 | 355 |

| Estimator (`mbw_top`) | W = 16: LUT | of which the lane | FF | CARRY4 | DSP48E1 | W = 24: LUT | DSP48E1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| CCSSI, Table 1 | 4,968 | 2,089 | 1,825 | 480 | 0 | 6,393 | 0 |
| CCSSI, fine | 5,365 | 2,450 | 1,830 | 492 | 0 | 6,844 | 0 |
| CORDIC, NI = 10 | 5,901 | 3,014 | 1,817 | 680 | 0 | 7,617 | 0 |
| multiplier, LUTs | 5,928 | 3,047 | 1,882 | 370 | 0 | 7,733 | 0 |
| multiplier, DSP48E1 | 3,051 | 176 | 1,742 | 334 | 4 | 3,981 | 8 |

Every build has the same memories (2 RAMB18 at W = 16, 2 RAMB36 at W = 24). Yosys 0.33
technology mapping, not Vivado; W = 8 … 24 are in [`docs/results.md`](docs/results.md).

| CORDIC micro-rotations | worst twiddle error | FFT SNR, W = 16 | FFT SNR, W = 24 | LUT | cells on the longest path |
|---:|---:|---:|---:|---:|---:|
| 4 | 1.0·10⁻¹ | 22.0 | 22.1 | 2,514 | 34 |
| 5 | 5.9·10⁻² | 28.6 | 28.7 | 2,601 | 40 |
| 6 | 2.7·10⁻² | 35.4 | 35.3 | 2,689 | 46 |
| 8 | 7.6·10⁻³ | 44.8 | 44.9 | 2,855 | 59 |
| 10 | 1.9·10⁻³ | 57.3 | 57.5 | 3,014 | 73 |
| 12 | 5.4·10⁻⁴ | 64.5 | 65.7 | 3,177 | 88 |
| 14 | 3.0·10⁻⁴ | 66.3 | 68.1 | 3,344 | 104 |
| 16 | 2.8·10⁻⁴ | 66.5 | 68.3 | 3,515 | 121 |

| Multiplier coefficient bits (LUTs) | worst twiddle error | FFT SNR, W = 16 | FFT SNR, W = 24 | LUT | cells on the longest path |
|---:|---:|---:|---:|---:|---:|
| 4 | 3.0·10⁻² | 32.2 | 32.2 | 1,583 | 22 |
| 6 | 9.7·10⁻³ | 41.8 | 41.8 | 1,833 | 22 |
| 8 | 1.9·10⁻³ | 56.6 | 56.8 | 1,946 | 22 |
| 10 | 5.7·10⁻⁴ | 67.6 | 70.3 | 2,406 | 21 |
| 12 | 1.3·10⁻⁴ | 70.3 | 77.8 | 2,517 | 24 |
| 14 | 3.3·10⁻⁵ | 71.1 | 93.0 | 2,742 | 23 |

The lane alone at W = 16; FFT SNR on 100 random chunks. On the same chunks the CCSSI lane gives
31.4 dB at W = 16 and 24 with Table 1 (2,112 LUT) and 55.7 and 55.8 dB with the fine set
(2,594 LUT); both have 21 cells on the longest path.

What the comparison shows:

* **Against the CORDIC, CCSSI is smaller and much shallower at equal accuracy.** For Table 1's
  worst error a CORDIC needs 5 micro-rotations: 2,601 LUT and 40 cells on the longest path against
  2,112 LUT and 21 cells. For the fine set's it needs 10: 3,014 LUT and 73 cells against 2,594 LUT
  and 21 cells. The micro-rotations form one chain of add-subtract stages within a clock, about
  7 cells each; pipelining it would lengthen the lane's latency and change the schedule.
* **The DSP multiplier is the smallest lane in fabric and the most accurate one.** 176 LUT and
  4 DSP48E1 (8 at W = 24, where the 27-bit operand exceeds the 25-bit input of a slice) make the
  estimator 3,051 LUT instead of 4,968, with a worst twiddle error 68× smaller than the fine set's.
  The LUTs of the CCSSI lane are the price of using no DSP slice.
* **Without DSP slices, a multiplier with fewer coefficient bits is smaller than CCSSI at equal
  FFT SNR in this mapping.** The 14-bit LUT multiplier (2,742 LUT) lies between the two CCSSI
  sets; with 8 coefficient bits it reaches 56.6 dB with 1,946 LUT (fine CCSSI: 55.7 dB,
  2,594 LUT), with 4 bits 32.2 dB with 1,583 LUT (Table 1: 31.4 dB, 2,112 LUT). The CCSSI lane has
  few adders (12), but each of its 16 shifted copies takes its shift amount from a term ROM and is
  therefore a barrel shifter (8 positions in stage 1; 16 positions, 41 bits wide, in stage 2 at
  W = 16).
* **The merge, not the lane, sets the accuracy of the estimator.** Against exact Welch the four
  lanes agree within 0.2 dB on the ECoG-like, fNIRS-like, pink and white signals at W = 16; only
  the three-tone signal, where the merge error is small, separates them (51.2, 53.5, 58.3 and
  58.9 dB, merge limit 58.9 dB). Against the float model they span 67.2 to 81.7 dB (ECoG-like).
* **The CORDIC switches the most.** On the same 1,312 lane operations the CORDIC lane makes 3,353
  net toggles per operation, the CCSSI lanes 2,001 and 2,457, the LUT multiplier 1,180 and the DSP
  multiplier 355 (its slices not counted). These are zero-delay counts without glitches: they rank
  the fabric logic, they are not a power figure.
* **The paper's Table 5** compares the proposed estimator with estimators built around other FFTs
  (a single-CORDIC FFT with 0 DSP and 2,486 LUT, a radix-2-4 FFT with 64 DSP). Here only the lane
  changes inside one estimator.

| `mbw_top`, W = 16, Vivado (xc7a35t) | `-tclargs` | LUT | FF | DSP | WNS at 10 ns | power |
|---|---|---:|---:|---:|---:|---:|
| CCSSI, Table 1 | `16 0` | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ |
| CCSSI, fine | `16 1` | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ |
| multiplier | `16 2` | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ |
| CORDIC, NI = 10 | `16 3` | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ | ${\color{red}\textsf{pending}}$ |

`vivado -mode batch -source scripts/vivado_synth.tcl -tclargs 16 M` synthesises, places and routes
`mbw_top` with lane M and writes the utilisation, timing and power reports.

**Running the comparison.**

```bash
make compare         # smoke test, about a minute: python3 scripts/compare_lanes.py --synth --quick
make compare-full    # every number of this section, about half an hour -> results/lanes.json
```

`scripts/compare_lanes.py` exits with an error unless every lane reproduces its lane file in Icarus
Verilog bit for bit (`vectors/lane_<mode>.txt`, the same 704 inputs in each), the filter taps give
the same outputs in every lane, the worst errors are ordered multiplier < CORDIC ≤ fine < Table 1
with 5 and 10 micro-rotations as the equal-accuracy CORDICs, and Yosys puts DSP48E1 slices only
into the multiplier lane. `bash scripts/smoke_test.sh` runs it as its last step and the CI job
`lanes` on every push. Four golden vector sets use the new lanes (`w16_mult_hann_k4`,
`w16_cordic_hann_k4`, `w24_mult_blackman_k2`, `w8_cordic_hann_k1`) and pass in every
implementation, like the others.

## Verification

![Verification](figures/verification.png)

(a) The Python model writes the golden vectors (`vectors/`, 15 sets, 5,248 PSD words, the clock of
every word, 2,816 lane outputs of the four lanes, SHA-256 manifest); four further implementations
must reproduce them. (b) Every set passes in every implementation. (c) Fifteen faults injected into the RTL,
from rounding rules and signs to the bank map and one clock of delay, each fail at least three of
four vector sets; one equivalent mutant (another bijective address map) passes, as it must.

| Implementation | Check | Where |
|---|---|---|
| Python, bit-accurate and cycle-accurate | writes the vectors; FFT, merge, window and estimator against double-precision references; generated ROMs and vectors equal a rebuild | `pytest python/tests`, `python -m mbwelch check` |
| RTL | Icarus Verilog: every PSD word, its bin and its clock, every lane product; again with LP = 0; Verilator lint `-Wall` | CI jobs `rtl`, `smoke`; `scripts/run_rtl.py` |
| HLS | g++ C simulation of every set, with the stand-in and the official `ap_int` headers | CI job `hls-csim`; `scripts/run_hls_csim.py` |
| MATLAB | `run_tests` under GNU Octave: every word and every lane product | CI job `octave` |
| Results page | a JavaScript model of the estimator, written for the page, replays every set clock by clock and recomputes every constant; eleven faults in it are caught | CI job `artifact`; `node artifact/tests/selfcheck.js` |
| Synthesis | Yosys `synth_xilinx`: no DSP48E1 | CI job `synth`; `scripts/yosys_synth.py` |
| Lane comparison | the four lanes in Icarus Verilog against their lane files; identical taps; the order of the twiddle errors; the equal-accuracy CORDICs; DSP48E1 only in the multiplier lane | CI job `lanes`; `scripts/compare_lanes.py` |

`python3 scripts/verify_all.py` runs every flow whose tool is installed and records the outcome in
`results/verification.json`; `python3 scripts/make_artifact.py --check` reruns every experiment and
compares it with the committed build record.

## Quick start

```bash
git clone https://github.com/VKHS/Low-complexity-multiplierless-welch-estimator-based-on-memory-based-FFT.git
cd Low-complexity-multiplierless-welch-estimator-based-on-memory-based-FFT
pip install -e "python[test,figures]"

bash scripts/smoke_test.sh            # everything the installed tools can run (Python, g++, Icarus, Verilator, Octave, Node)
cd python && python -m mbwelch info   # constants, Fig. 5 note, clocks per chunk, SQNR at a few word lengths
```

```python
import numpy as np
from mbwelch import estimator, reference, signals
from mbwelch.config import Config

x = signals.quantize(signals.make("ecog_like", 64 * 129, seed=3), w=12)    # 12-bit samples
r = estimator.welch_fixed(x, None, Config(w=12, mode="paper", window="hann", log2k=3))
print(r.psd.shape)                                                            # (16, 128): 16 PSDs of K = 8 segments
print(reference.sqnr_db(reference.welch_exact(x, "hann", 8), r.psd))         # about 34.9 dB against exact Welch
```

| Command | Does |
|---|---|
| `make test` | unit tests; generated files and vectors equal a rebuild |
| `make rtl` / `make rtl-lp0` / `make lint` | every vector set through Icarus Verilog (LP = 1 / LP = 0); Verilator lint |
| `make hls` / `make matlab` | HLS C simulation / Octave against every vector set |
| `make verify` | every flow → `results/verification.json` |
| `make experiments` | `results/*.json` of the Python experiments (about two minutes) |
| `make synth` / `make activity` / `make mutants` | Yosys counts / switching activity / RTL fault injection |
| `make compare` / `make compare-full` | ordinary multiplication, CORDIC and CCSSI: smoke test, about a minute / every number of the comparison → `results/lanes.json` |
| `make figures` / `make report` / `make artifact` | `figures/*.png` / `docs/results.md` / the results page |
| `make check` | rerun the experiments; compare the build record and `docs/results.md` with what is committed |
| `vitis_hls -f hls/run_hls.tcl` | HLS C simulation, synthesis and IP export of `mbw_top` |
| `vivado -mode batch -source scripts/vivado_synth.tcl` | FPGA resources, timing and power of `mbw_top` |

## Repository layout

```
python/mbwelch/   bit-accurate models (fft64, merge, window, estimator), CCSSI constants (ccssi),
                  multiplier and CORDIC lanes (rotators), cycle-accurate schedule, references,
                  signals, photographs, experiments (analysis), code generation (emit), golden
                  vectors, build record (evidence)
python/tests/     unit tests
rtl/              Verilog: mbw_top, mbw_lane (CCSSI), mbw_lane_mult (multiplier), mbw_lane_cordic
                  (CORDIC), mbw_ram, generated constants (mbw_consts.vh)
sim/              self-checking test benches (Icarus Verilog)
hls/              Vitis HLS kernel, C test bench, stand-in headers, run_hls.tcl
matlab/           bit-accurate MATLAB / Octave functions and run_tests
vectors/          golden vectors and manifest
results/          experiment results (JSON) and the RTL trace
artifact/         results page (index.html), its sources, data and self-check
figures/          figures of this README (scripts/make_figures.py)
docs/             results.md (generated), implementation.md
scripts/          runners (RTL, HLS, all flows), synthesis, activity, fault injection, lane comparison,
                  figures, page, report, smoke test, Vivado flow
```

## Citation

```bibtex
@article{KhaliliSadaghiani2022Welch,
  author  = {Khalili Sadaghiani, AbdolVahab and Sheikhaei, Samad and Forouzandeh, Behjat},
  title   = {Low Complexity Multiplierless {Welch} Estimator Based on Memory-Based {FFT}},
  journal = {Journal of Circuits, Systems and Computers},
  volume  = {31},
  number  = {15},
  pages   = {2220003},
  year    = {2022},
  doi     = {10.1142/S0218126622200031}
}
```

The test photographs are the sample images of [scikit-image](https://scikit-image.org) (`skimage.data`),
loaded at run time; see its documentation for their sources and licences.

## License

MIT, see [LICENSE](LICENSE).
