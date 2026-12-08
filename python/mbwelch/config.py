"""Configuration and the fixed parameters of the estimator.

The estimator of the paper computes a 128-point Welch power spectral density with 50 % overlap
from 64-sample *chunks*: every chunk is transformed once by a memory-based 64-point FFT, and two
consecutive chunk spectra are merged into the spectrum of one 128-sample *segment*.

Fixed parameters
----------------
``N = 64``    points of the chunk FFT (three radix-4 passes of a radix-2^2 butterfly)
``L = 128``   points of a Welch segment (two chunks, hop 64 = 50 % overlap)
``E = 14``    fraction bits of every shift-add constant (CCSSI normalisers, FD taps, window taps)
``P_FINE``    radius 2^P_FINE of the fine CCSSI constant set
``FD_TAPS``   taps of the fractional-delay (half-bin) filter of the hardware (Fig. 6, Eq. 8)

Run-time parameters (:class:`Config`)
-------------------------------------
``w``       word length W of the data path (8 ... 24): input samples, banks M_1 ... M_5, butterfly,
            FD filter and window outputs are W-bit two's complement; the PSD words are 2W bits
``mode``    data path of the lane: the CCSSI constant set ``"paper"`` (Gaussian integers of
            Table 1 / Fig. 4) or ``"fine"``, or one of the comparison lanes ``"mult"`` (ordinary
            multiplication) and ``"cordic"`` (CORDIC), see ``rotators``
``window``  ``"rect"``, ``"hann"``, ``"hamming"`` or ``"blackman"`` (applied in the frequency
            domain, Table 3 and Eq. 10)
``log2k``   the PSD is the average of K = 2^log2k segments (Save/Add unit, Eq. 11)
"""
from __future__ import annotations

from dataclasses import dataclass, replace

N = 64
L = 128
HOP = 64
E = 14
P_FINE = 12
FD_TAPS = 8
W_MIN, W_MAX = 8, 24
LOG2K_MAX = 15

MODES = ("paper", "fine")                     # the two CCSSI constant sets
METHODS = MODES + ("mult", "cordic")          # every lane: CCSSI (two sets), multiplier, CORDIC
WINDOWS = ("rect", "hann", "hamming", "blackman")
MODE_ID = {m: i for i, m in enumerate(METHODS)}
WINDOW_ID = {w: i for i, w in enumerate(WINDOWS)}


@dataclass(frozen=True)
class Config:
    w: int = 16
    mode: str = "paper"
    window: str = "hann"
    log2k: int = 3

    def __post_init__(self):
        if not W_MIN <= self.w <= W_MAX:
            raise ValueError(f"word length must be {W_MIN}..{W_MAX}, got {self.w}")
        if self.mode not in METHODS:
            raise ValueError(f"mode must be one of {METHODS}")
        if self.window not in WINDOWS:
            raise ValueError(f"window must be one of {WINDOWS}")
        if not 0 <= self.log2k <= LOG2K_MAX:
            raise ValueError(f"log2k must be 0..{LOG2K_MAX}")

    @property
    def k(self) -> int:
        return 1 << self.log2k

    @property
    def mode_id(self) -> int:
        return MODE_ID[self.mode]

    @property
    def window_id(self) -> int:
        return WINDOW_ID[self.window]

    def with_(self, **kw) -> "Config":
        return replace(self, **kw)

    def tag(self) -> str:
        return f"w{self.w}_{self.mode}_{self.window}_k{self.k}"
