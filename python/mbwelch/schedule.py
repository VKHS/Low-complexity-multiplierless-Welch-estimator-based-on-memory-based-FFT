"""Cycle-accurate model of the controller of ``rtl/mbw_top.v``.

One CCSSI lane is the processing element of every multiplication, so the phases of a chunk
run one after the other (clocks; LOAD without input pauses; c = 3 clocks per bin for the
Blackman window, 2 otherwise):

    LOAD   64        one sample per clock into the four banks
    FFT   127        CH-1, CH-2: 16 butterflies, one per three clocks (the lane rotates
                     outputs 1, 2, 3 on three clocks), 8 clocks from the last read to its
                     write: 3*15 + 9 = 54 each; CH-3: one butterfly per clock, no
                     twiddles, write three clocks after the read: 16 + 3 = 19
    M1     66        64 bins + 2 (read, E/D, write)
    FD    268        8 reads fill the 8-tap shift register, 1 clock of read latency, then
                     4 clocks per bin (one tap per clock) and 3 clocks to the last write
    WIN   13+128c    5 reads fill the window register, c clocks per bin, 12 clocks from
                     the first tap of bin k to its Save/Add write

The first chunk of a record stops after M1 (it only fills M_5).  Bin k of a PSD leaves the
estimator at WIN clock 12 + c + c k of the segment that completes the group of K.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List

from . import config

LOAD = config.N
FFT_PASS_TW = 3 * 15 + 9          # CH-1, CH-2
FFT_PASS_NT = 16 + 3              # CH-3
FFT = 2 * FFT_PASS_TW + FFT_PASS_NT
M1 = 64 + 2
FD_FILL = 8
FD = FD_FILL + 1 + 4 * 64 + 3


def win_clocks_per_bin(window: str) -> int:
    return 3 if window == "blackman" else 2


def win_len(window: str) -> int:
    return 13 + 128 * win_clocks_per_bin(window)


def out_offset(window: str, k: int) -> int:
    c = win_clocks_per_bin(window)
    return 12 + c + c * k


def phases(window: str = "hann"):
    return [("LOAD", LOAD), ("FFT", FFT), ("M1", M1), ("FD", FD), ("WIN", win_len(window))]


def chunk_clocks(window: str = "hann") -> int:
    """Clocks per chunk with a previous chunk (no input pauses)."""
    return LOAD + FFT + M1 + FD + win_len(window)


CHUNK_FIRST = LOAD + FFT + M1               # 257 clocks for the first chunk of a record
CHUNK = chunk_clocks("hann")                # 794 clocks (922 with the Blackman window)


@dataclass
class Timeline:
    accept: List[int] = field(default_factory=list)       # clock at which sample j is accepted
    out_cycle: List[int] = field(default_factory=list)    # clock of every output word
    out_bin: List[int] = field(default_factory=list)
    phases: List[tuple] = field(default_factory=list)     # (name, first clock, last clock, chunk)
    end: int = 0


def simulate(gaps, firsts, log2k: int, window: str = "hann") -> Timeline:
    """Clock-by-clock schedule for an input stream.

    ``gaps[j]``: idle clocks the source waits after sample j-1 was accepted before it offers
    sample j; ``firsts[j]``: sample j starts a record (``in_first``)."""
    kmask = (1 << log2k) - 1
    tl = Timeline()
    t = 0                         # first clock of the current LOAD phase
    load_start = 0
    lcnt, has_prev, seg = 0, False, 0
    prev_accept = -1
    chunk = 0
    for j, (g, f) in enumerate(zip(gaps, firsts)):
        avail = prev_accept + 1 + int(g)
        a = max(t, avail)
        tl.accept.append(a)
        prev_accept = a
        if f:
            has_prev, seg, lcnt = False, 0, 0
        lcnt += 1
        if lcnt < config.N:
            t = a + 1
            continue
        # chunk complete at the end of clock a
        tl.phases.append(("LOAD", load_start, a, chunk))
        T = a + 1
        tl.phases.append(("FFT", T, T + FFT - 1, chunk))
        tl.phases.append(("M1", T + FFT, T + FFT + M1 - 1, chunk))
        nxt = T + FFT + M1
        if has_prev:
            fd0 = nxt
            win0 = fd0 + FD
            wl = win_len(window)
            tl.phases.append(("FD", fd0, win0 - 1, chunk))
            tl.phases.append(("WIN", win0, win0 + wl - 1, chunk))
            if (seg & kmask) == kmask:
                for k in range(config.L):
                    tl.out_cycle.append(win0 + out_offset(window, k))
                    tl.out_bin.append(k)
            seg = 0 if (seg & kmask) == kmask else seg + 1
            nxt = win0 + wl
        else:
            has_prev = True
        lcnt = 0
        t = nxt
        load_start = nxt
        chunk += 1
    tl.end = t
    return tl


def chunk_budget(window: str = "hann") -> list:
    """Clocks per phase of a chunk and the operations of the lane, the banks and the buffers."""
    c = win_clocks_per_bin(window)
    taps = 3 if window == "blackman" else 2
    return [
        {"phase": "LOAD", "clocks": LOAD, "lane_ops": 0, "bank_reads": 0, "bank_writes": 64},
        {"phase": "FFT", "clocks": FFT, "lane_ops": 2 * 16 * 3, "bank_reads": 192, "bank_writes": 192},
        {"phase": "M1", "clocks": M1, "lane_ops": 0, "bank_reads": 64, "bank_writes": 0},
        {"phase": "FD", "clocks": FD, "lane_ops": 4 * 64, "bank_reads": 0, "bank_writes": 0},
        {"phase": "WIN", "clocks": win_len(window), "lane_ops": taps * 128, "bank_reads": 0, "bank_writes": 0,
         "clocks_per_bin": c},
    ]


def samples_per_clock(window: str = "hann") -> float:
    """Steady-state input rate: 64 new samples per chunk."""
    return config.N / chunk_clocks(window)


def clocks_for(n_samples: int, records: int = 1, window: str = "hann") -> int:
    """Clocks to process ``n_samples`` split into ``records`` records of whole chunks, no pauses."""
    chunks = n_samples // config.N
    return records * CHUNK_FIRST + (chunks - records) * chunk_clocks(window)


def lane_utilisation(window: str = "hann") -> dict:
    ops = sum(r["lane_ops"] for r in chunk_budget(window))
    clk = chunk_clocks(window)
    return {"lane_ops_per_chunk": ops, "clocks_per_chunk": clk, "utilisation": ops / clk}
