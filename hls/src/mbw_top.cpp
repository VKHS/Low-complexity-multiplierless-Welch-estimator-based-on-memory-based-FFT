// ============================================================================
// mbw_top.cpp -- Vitis HLS kernel: one chunk per call (see mbw_hls.h)
//
//   LOAD -> FFT (three radix-4 passes over four banks, radix-2^2 butterfly with
//   safe scaling, twiddles through the lane) -> M1 (E, D, M_5) -> FD filter
//   (folded, through the lane) -> window filter (through the lane) -> square unit
//   (shift-and-add) -> Save/Add unit -> 128 PSD words after K segments.
//
// The ALLOCATION pragma keeps a single instance of the lane, as in the RTL: the FFT,
// the FD filter and the window filter share one processing element.  All arithmetic
// is exact on 64-bit integers up to the roundings of the model (vnh, rnd, sat).
// ============================================================================
#include "mbw_hls.h"

namespace {

const int W = MBW_W;
const int E = MBW_E;

#if MBW_MODE == 0
#define MBW_TA MBW_A_PAPER
#define MBW_TB MBW_B_PAPER
#define MBW_TNN MBW_N_PAPER
#elif MBW_MODE == 1
#define MBW_TA MBW_A_FINE
#define MBW_TB MBW_B_FINE
#define MBW_TNN MBW_N_FINE
#endif
#ifndef MBW_NI
#define MBW_NI 10                     // CORDIC lane: micro-rotations (rtl/mbw_lane_cordic.v NI)
#endif
#ifndef MBW_GUARD
#define MBW_GUARD 4                   // CORDIC lane: guard bits (rtl/mbw_lane_cordic.v GG)
#endif

// ---------------------------------------------------------------- integer helpers
inline wide_t shl(wide_t x, int s) { return (wide_t)((unsigned long long)x << s); }
inline wide_t vnh(wide_t v) { return (v >> 1) | (v & 1); }                  // safe scaling /2
inline wide_t rnd(wide_t p, int e) { return e == 0 ? p : (p + shl(1, e - 1)) >> e; }
inline wide_t sat(wide_t v) {
    const wide_t hi = shl(1, W - 1) - 1, lo = -shl(1, W - 1);
    return v > hi ? hi : (v < lo ? lo : v);
}

template <int T>
inline wide_t shift_add(wide_t x, const mbw_term t[T]) {
    wide_t acc = 0;
    for (int i = 0; i < T; ++i) {
#pragma HLS UNROLL
        const wide_t y = shl(x, t[i].sh);
        if (t[i].sg > 0) acc += y;
        else if (t[i].sg < 0) acc -= y;
    }
    return acc;
}

// |a|^2 over the folded partial-product array (shift-and-add, no multiplier)
inline wide_t square(wide_t a) {
    if (a < 0) a = -a;
    wide_t acc = 0;
    for (int i = 0; i < W; ++i) {
#pragma HLS UNROLL
        if ((a >> i) & 1) acc += shl(a >> (i + 1), 2 * i + 2) | shl(1, 2 * i);
    }
    return acc;
}

// ---------------------------------------------------------------- the lane
// MBW_MODE 0 / 1: the CCSSI lane, exact ((-j)^q (a_r + j s b_r) v) N_idx
// MBW_MODE 2:     ordinary multiplication, exact ((-j)^q v) (C_idx + j s S_idx)
// MBW_MODE 3:     CORDIC: MBW_NI micro-rotations of (u << MBW_GUARD), then the four-term
//                 normaliser (K_NI, 2^14 or a tap) and >> MBW_GUARD
// s = 1: +angle, s = 0: -angle
inline void trivial(wide_t vr, wide_t vi, int q, wide_t& ur, wide_t& ui) {
    switch (q & 3) {
        case 0:  ur = vr;  ui = vi;  break;
        case 1:  ur = vi;  ui = -vr; break;
        case 2:  ur = -vr; ui = -vi; break;
        default: ur = -vi; ui = vr;  break;
    }
}

#if MBW_MODE == 2
void lane(wide_t vr, wide_t vi, int q, int r, int s, int idx, wide_t& pr, wide_t& pi) {
#pragma HLS INLINE off
    (void)r;                                                    // the coefficient follows idx
    wide_t ur, ui;
    trivial(vr, vi, q, ur, ui);
    const wide_t c = MBW_CROM[idx][0], sv = s ? (wide_t)MBW_CROM[idx][1] : -(wide_t)MBW_CROM[idx][1];
    pr = ur * c - sv * ui;
    pi = ui * c + sv * ur;
}
#elif MBW_MODE == 3
void lane(wide_t vr, wide_t vi, int q, int r, int s, int idx, wide_t& pr, wide_t& pi) {
#pragma HLS INLINE off
    wide_t ur, ui;
    trivial(vr, vi, q, ur, ui);
    wide_t x = shl(ur, MBW_GUARD), y = shl(ui, MBW_GUARD);
    if (r != 0) {
        wide_t z = s ? (wide_t)MBW_THETA[r] : -(wide_t)MBW_THETA[r];
        for (int i = 0; i < MBW_NI; ++i) {
#pragma HLS UNROLL
            const wide_t xs = x >> i, ys = y >> i;
            if (z >= 0) { x -= ys; y += xs; z -= MBW_ATAN[i]; }
            else        { x += ys; y -= xs; z += MBW_ATAN[i]; }
        }
    }
    const mbw_term* t = (idx >= 1 && idx <= 8) ? MBW_KTERMS[MBW_NI] : MBW_N_PAPER[idx];
    pr = shift_add<MBW_TN>(x, t) >> MBW_GUARD;
    pi = shift_add<MBW_TN>(y, t) >> MBW_GUARD;
}
#else
void lane(wide_t vr, wide_t vi, int q, int r, int s, int idx, wide_t& pr, wide_t& pi) {
#pragma HLS INLINE off
    wide_t ur, ui;
    trivial(vr, vi, q, ur, ui);
    const wide_t aur = shift_add<MBW_TG>(ur, MBW_TA[r]), aui = shift_add<MBW_TG>(ui, MBW_TA[r]);
    const wide_t bur = shift_add<MBW_TG>(ur, MBW_TB[r]), bui = shift_add<MBW_TG>(ui, MBW_TB[r]);
    const wide_t gr = s ? aur - bui : aur + bui;
    const wide_t gi = s ? aui + bur : aui - bur;
    pr = shift_add<MBW_TN>(gr, MBW_TNN[idx]);
    pi = shift_add<MBW_TN>(gi, MBW_TNN[idx]);
}
#endif

// W64^e = (-j)^q * rotation (r, s)
inline void twctl(int e, int& q, int& r, int& s) {
    e &= 63;
    const int Q = e >> 4, r16 = e & 15;
    if (r16 > 8) { q = (Q + 1) & 3; r = 16 - r16; s = 1; }
    else         { q = Q;           r = r16;      s = 0; }
}

// ---------------------------------------------------------------- memory map
inline int bank_of(int i) { return ((i & 3) + ((i >> 2) & 3) + ((i >> 4) & 3)) & 3; }
inline int addr_of(int i) { return ((i >> 4) << 2) | ((i >> 2) & 3); }
inline int digrev(int k) { return ((k & 3) << 4) | (k & 12) | ((k >> 4) & 3); }
inline int opnd(int p, int t, int m) {
    if (p == 0) return t + 16 * m;
    if (p == 1) return 16 * (t >> 2) + (t & 3) + 4 * m;
    return 16 * (t >> 2) + 4 * (t & 3) + m;
}
inline int expo(int p, int t, int q) {
    if (p == 0) return t * q;                     // q = 1, 2, 3: shift and add
    if (p == 1) return 4 * (t & 3) * q;
    return 0;
}

#ifndef __SYNTHESIS__
bool g_reset = true;
#endif

}  // namespace

#ifndef __SYNTHESIS__
void mbw_reset() { g_reset = true; }
#endif

void mbw_top(hls::stream<mbw_in>& in, hls::stream<mbw_out>& out, ap_uint<2> window, ap_uint<4> log2k) {
#pragma HLS INTERFACE mode=axis port=in
#pragma HLS INTERFACE mode=axis port=out
#pragma HLS INTERFACE mode=s_axilite port=window
#pragma HLS INTERFACE mode=s_axilite port=log2k
#pragma HLS INTERFACE mode=s_axilite port=return
#pragma HLS ALLOCATION function instances=lane limit=1

    // banks M_1..M_4, M_5, D and Y buffers, Save/Add memory, record state
    static wide_t bk_r[4][16], bk_i[4][16];
#pragma HLS ARRAY_PARTITION variable=bk_r complete dim=1
#pragma HLS ARRAY_PARTITION variable=bk_i complete dim=1
    static wide_t m5_r[64], m5_i[64];
    static wide_t db_r[64], db_i[64];
    static wide_t yb_r[128], yb_i[128];
    static wide_t acc[128];
    static bool has_prev = false;
    static int seg = 0;

#ifndef __SYNTHESIS__
    if (g_reset) {
        for (int i = 0; i < 64; ++i) { m5_r[i] = 0; m5_i[i] = 0; }
        for (int i = 0; i < 128; ++i) acc[i] = 0;
        has_prev = false;
        seg = 0;
        g_reset = false;
    }
#endif

    const int kk = (int)log2k;
    const int kmask = (1 << kk) - 1;

    // ------------------------------------------------------------ LOAD (input commutator)
LOAD:
    for (int i = 0; i < 64; ++i) {
#pragma HLS PIPELINE II=1
        const mbw_in s = in.read();
        if (i == 0 && s.first) { has_prev = false; seg = 0; }
        bk_r[bank_of(i)][addr_of(i)] = (wide_t)s.re;
        bk_i[bank_of(i)][addr_of(i)] = (wide_t)s.im;
    }

    // ------------------------------------------------------------ FFT: CH-1, CH-2, CH-3
FFT_PASS:
    for (int p = 0; p < 3; ++p) {
    FFT_BFLY:
        for (int t = 0; t < 16; ++t) {
#pragma HLS PIPELINE II=3
            int idx[4];
            wide_t ar[4], ai[4];
            for (int m = 0; m < 4; ++m) {
#pragma HLS UNROLL
                idx[m] = opnd(p, t, m);
                ar[m] = bk_r[bank_of(idx[m])][addr_of(idx[m])];
                ai[m] = bk_i[bank_of(idx[m])][addr_of(idx[m])];
            }
            // radix-2^2 butterfly with safe scaling
            const wide_t b0r = vnh(ar[0] + ar[2]), b0i = vnh(ai[0] + ai[2]);
            const wide_t b2r = vnh(ar[0] - ar[2]), b2i = vnh(ai[0] - ai[2]);
            const wide_t b1r = vnh(ar[1] + ar[3]), b1i = vnh(ai[1] + ai[3]);
            const wide_t b3r = vnh(ar[1] - ar[3]), b3i = vnh(ai[1] - ai[3]);
            wide_t yr[4], yi[4];
            yr[0] = vnh(b0r + b1r); yi[0] = vnh(b0i + b1i);
            yr[2] = vnh(b0r - b1r); yi[2] = vnh(b0i - b1i);
            yr[1] = vnh(b2r + b3i); yi[1] = vnh(b2i - b3r);      // b3' = -j b3
            yr[3] = vnh(b2r - b3i); yi[3] = vnh(b2i + b3r);
            for (int q = 1; q < 4; ++q) {
                if (p < 2) {                                       // twiddle through the lane
                    int tq, tr, ts;
                    twctl(expo(p, t, q), tq, tr, ts);
                    wide_t pr, pi;
                    lane(yr[q], yi[q], tq, tr, ts, tr, pr, pi);
                    yr[q] = sat(rnd(pr, E));
                    yi[q] = sat(rnd(pi, E));
                }
            }
            for (int m = 0; m < 4; ++m) {
#pragma HLS UNROLL
                bk_r[bank_of(idx[m])][addr_of(idx[m])] = yr[m];
                bk_i[bank_of(idx[m])][addr_of(idx[m])] = yi[m];
            }
        }
    }

    // ------------------------------------------------------------ M1: E, D and M_5
M1:
    for (int k = 0; k < 64; ++k) {
#pragma HLS PIPELINE II=1
        const int pos = digrev(k);
        const wide_t x2r = bk_r[bank_of(pos)][addr_of(pos)], x2i = bk_i[bank_of(pos)][addr_of(pos)];
        const wide_t x1r = m5_r[k], x1i = m5_i[k];
        yb_r[2 * k] = vnh(x1r + x2r);
        yb_i[2 * k] = vnh(x1i + x2i);
        db_r[k] = vnh(x1r - x2r);
        db_i[k] = vnh(x1i - x2i);
        m5_r[k] = x2r;
        m5_i[k] = x2i;
    }
    if (!has_prev) {                                       // first chunk of a record
        has_prev = true;
        return;
    }

    // ------------------------------------------------------------ FD filter, folded by four
FD:
    for (int n = 0; n < 64; ++n) {
        wide_t sr = 0, si = 0;
    FD_TAP:
        for (int d = 0; d < 4; ++d) {
#pragma HLS PIPELINE II=1
            const int a = (n - d) & 63, b = (n + 1 + d) & 63;
            wide_t pr, pi;
            lane(db_r[a] - db_r[b], db_i[a] - db_i[b], 0, 0, 1, MBW_IDX_FD + d, pr, pi);
            sr += pr;
            si += pi;
        }
        const wide_t ur = rnd(sr, E), ui = rnd(si, E);
        yb_r[2 * n + 1] = sat(ui);                         // -j u
        yb_i[2 * n + 1] = sat(-ur);
    }

    // ------------------------------------------------------------ window, square, Save/Add
    const int c = (window == 3) ? 3 : 2;
    const int base = MBW_IDX_WIN + 3 * (int)window;
    const bool first = (seg & kmask) == 0, last = (seg & kmask) == kmask;
WIN:
    for (int k = 0; k < 128; ++k) {
        wide_t sr = 0, si = 0;
    WIN_TAP:
        for (int d = 0; d < 3; ++d) {
#pragma HLS PIPELINE II=1
            if (d < c) {
                const int a = (k - d) & 127, b = (k + d) & 127;
                const wide_t vr = (d == 0) ? yb_r[k] : yb_r[a] + yb_r[b];
                const wide_t vi = (d == 0) ? yb_i[k] : yb_i[a] + yb_i[b];
                wide_t pr, pi;
                lane(vr, vi, 0, 0, 1, base + d, pr, pi);
                sr += pr;
                si += pi;
            }
        }
        const wide_t wr = sat(rnd(sr, E)), wi = sat(rnd(si, E));
        const wide_t pw = square(wr) + square(wi);
        const wide_t qterm = rnd(pw, kk);
        const wide_t sum = (first ? 0 : acc[k]) + qterm;
        acc[k] = sum;
        if (last) {
            mbw_out o;
            o.psd = (psd_t)sum;
            o.bin = k;
            o.last = (k == 127);
            out.write(o);
        }
    }
    seg = last ? 0 : seg + 1;
}
