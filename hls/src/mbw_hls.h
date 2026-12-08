// ============================================================================
// mbw_hls.h -- Vitis HLS kernel of the low-complexity multiplierless Welch estimator
//
// Bit-exact with the Python model (python/mbwelch), the RTL (rtl/mbw_top.v) and the
// MATLAB model (matlab/): the same banks, butterfly, CCSSI lane, merge, FD filter,
// window, square and Save/Add arithmetic.  One call of mbw_top() consumes one chunk
// of 64 samples from the input stream and, when the chunk completes a group of K
// segments, writes the 128 PSD words of the group to the output stream.
//
// Compile-time configuration: MBW_W (word length 8..24), MBW_MODE (the lane: 0 = CCSSI
// with the paper's constants, 1 = CCSSI with the fine constants, 2 = ordinary
// multiplication, 3 = CORDIC with MBW_NI micro-rotations and MBW_GUARD guard bits).  Run-time: window (0 rect, 1 Hann, 2 Hamming,
// 3 Blackman) and log2k (K = 2^log2k).  in.first on the first sample of a chunk
// starts a new record.
// ============================================================================
#ifndef MBW_HLS_H
#define MBW_HLS_H

#include <ap_int.h>
#include <hls_stream.h>

#include "mbw_consts.h"

#ifndef MBW_W
#define MBW_W 16
#endif
#ifndef MBW_MODE
#define MBW_MODE 0
#endif

typedef ap_int<MBW_W>      data_t;     // data word
typedef ap_uint<2 * MBW_W> psd_t;      // PSD word
typedef long long          wide_t;     // exact intermediate arithmetic (at most W + 27 bits)

struct mbw_in {
    data_t re;
    data_t im;
    bool   first;
};

struct mbw_out {
    psd_t       psd;
    ap_uint<7>  bin;
    bool        last;
};

void mbw_top(hls::stream<mbw_in>& in, hls::stream<mbw_out>& out, ap_uint<2> window, ap_uint<4> log2k);

#ifndef __SYNTHESIS__
void mbw_reset();                      // C simulation: clear the state between test sets
#endif

#endif
