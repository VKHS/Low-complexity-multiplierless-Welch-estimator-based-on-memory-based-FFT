# Golden vectors

Written by `python -m mbwelch vectors` from the bit-accurate and cycle-accurate Python model; the
RTL, HLS, MATLAB test benches and the results page all read these files. `python -m mbwelch check`
compares them with a rebuild.

| Set | W | Constants | Window | K | Input |
|---|---:|---|---|---:|---|
| `w16_paper_hann_k4` | 16 | paper | Hann | 4 | ECoG-like, two records (9 + 5 chunks) |
| `w16_fine_hann_k4` | 16 | fine | Hann | 4 | the same |
| `w10_paper_hamming_k2` | 10 | paper | Hamming | 2 | fNIRS-like (7 chunks) |
| `w10_fine_blackman_k2` | 10 | fine | Blackman | 2 | white noise (7 chunks) |
| `w12_paper_rect_k1` | 12 | paper | rectangular | 1 | three tones (5 chunks) |
| `w12_fine_hamming_k8` | 12 | fine | Hamming | 8 | pink noise (9 chunks) |
| `w24_fine_blackman_k2` | 24 | fine | Blackman | 2 | ECoG-like (5 chunks) |
| `w8_paper_hann_k1` | 8 | paper | Hann | 1 | three tones (4 chunks) |
| `w16_paper_blackman_k4_iq` | 16 | paper | Blackman | 4 | complex tones and noise (9 chunks) |
| `w16_fine_rect_k2_stress` | 16 | fine | rectangular | 2 | full-scale steps and alternation (5 chunks) |
| `w14_paper_hann_k2_gaps` | 14 | paper | Hann | 2 | AR(2) + pink, two records, random input pauses |
| `w16_mult_hann_k4` | 16 | multiplier lane | Hann | 4 | the input of `w16_paper_hann_k4` |
| `w16_cordic_hann_k4` | 16 | CORDIC lane | Hann | 4 | the input of `w16_paper_hann_k4` |
| `w24_mult_blackman_k2` | 24 | multiplier lane | Blackman | 2 | the input of `w24_fine_blackman_k2` |
| `w8_cordic_hann_k1` | 8 | CORDIC lane | Hann | 1 | the input of `w8_paper_hann_k1` |

The last four sets reuse the inputs of earlier sets, so that the same record goes through every
lane: `w16_paper_hann_k4`, `w16_fine_hann_k4`, `w16_mult_hann_k4` and `w16_cordic_hann_k4` differ
only in the lane.

Files of a set `<name>`:

| File | Format |
|---|---|
| `<name>_in.txt` | one sample per line: `gap first re im` (decimal); `gap` = idle clocks before the source offers the sample, `first` = first sample of a record |
| `<name>_in.hex` | the same packed in 64 bits: `gap << (2W+1) \| first << 2W \| re << W \| im` (two's complement fields) |
| `<name>_out.txt` | one PSD word per line: `bin psd clock`, clock = cycle at which `out_valid` shows the word |
| `<name>_out.hex` | the PSD words in hex (2W bits) |

`lane_<mode>.txt` holds 704 lane outputs per lane, `paper`, `fine`, `mult` and `cordic`
(`vr vi q r s idx pr pi`, s: 0 → −1, 1 → +1): every rotation (q, r, s) with its constant and every
FD and window tap, each with the two extreme and six random 26-bit operands. The four files hold
the same inputs; the outputs of the 128 filter-tap lines are equal in all of them. `manifest.json` lists the
configuration of every set, the clock of its first and last output and the SHA-256 of every file.
