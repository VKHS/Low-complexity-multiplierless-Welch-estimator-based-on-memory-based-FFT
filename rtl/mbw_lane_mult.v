// ============================================================================
// mbw_lane_mult -- the lane with ordinary multiplication (comparison design)
//
//   p = ( (-j)^q * v ) * ( C_idx + j s' S_idx )                 exact, no rounding
//
//   stage 1: trivial rotation (-j)^q (swap / negate); the four real products
//            u_re*C, u_im*S, u_im*C, u_re*S of the rotated operand and the
//            16-bit coefficients read from the ROM mbw_crom
//   stage 2: the two sums of the complex product
//
// s' = +1 for s = 1 (rotation by +angle), -1 for s = 0.  ROM: idx 0..8 hold
// cos(idx pi/32) and sin(idx pi/32) with E = 14 fraction bits, idx 9..24 the FD
// and window taps (S = 0), the same integers as in the CCSSI lane.  Ports,
// latency (two clocks), enables and output scale (E = 14, rounded once by the
// consumer) are those of mbw_lane, so mbw_top keeps its controller and its
// schedule (MODE = 2).  Synthesis maps the four products to DSP slices, or to
// LUTs when DSP slices are not used.  The twiddle angle comes with idx (= r).
// ============================================================================
`timescale 1ns / 1ps
`default_nettype none
// Operands are sign-extended on purpose; the ROM functions use blocking assignments.
/* verilator lint_off WIDTHEXPAND */
/* verilator lint_off WIDTHTRUNC */
/* verilator lint_off BLKSEQ */
/* verilator lint_off UNUSEDPARAM */
/* verilator lint_off UNUSEDSIGNAL */
/* verilator lint_off VARHIDDEN */

module mbw_lane_mult #(
    parameter W = 16
) (
    input  wire                 clk,
    input  wire                 en1,
    input  wire                 en2,
    input  wire signed [W+1:0]  vr,
    input  wire signed [W+1:0]  vi,
    input  wire [1:0]           q,
    input  wire [3:0]           r,       // not used: the coefficient follows idx
    input  wire                 s,
    input  wire [4:0]           idx,
    output reg  signed [W+24:0] pr,
    output reg  signed [W+24:0] pi
);
    localparam MODE = 0;                 // the shared tables of mbw_consts.vh

`include "mbw_consts.vh"

    localparam UW = W + 3;               // after the trivial rotation
    localparam MW = UW + 16;             // one product

    // ---------------------------------------------------------------- stage 1
    wire signed [UW-1:0] xr = vr;
    wire signed [UW-1:0] xi = vi;
    reg  signed [UW-1:0] ur, ui;
    always @* begin
        case (q)
            2'd0:    begin ur =  xr; ui =  xi; end
            2'd1:    begin ur =  xi; ui = -xr; end    // * (-j)
            2'd2:    begin ur = -xr; ui = -xi; end    // * (-1)
            default: begin ur = -xi; ui =  xr; end    // * (+j)
        endcase
    end

    wire [31:0]        c  = mbw_crom(idx);
    wire signed [15:0] cc = c[15:0];
    wire signed [15:0] cs = c[31:16];

    reg signed [MW-1:0] m_rc, m_is, m_ic, m_rs;     // the four products
    reg                 s1;

    // ---------------------------------------------------------------- stage 2
    always @(posedge clk) begin
        if (en1) begin
            m_rc <= ur * cc;
            m_is <= ui * cs;
            m_ic <= ui * cc;
            m_rs <= ur * cs;
            s1   <= s;
        end
        if (en2) begin
            pr <= s1 ? (m_rc - m_is) : (m_rc + m_is);
            pi <= s1 ? (m_ic + m_rs) : (m_ic - m_rs);
        end
    end
endmodule

/* verilator lint_on VARHIDDEN */
/* verilator lint_on UNUSEDSIGNAL */
/* verilator lint_on UNUSEDPARAM */
/* verilator lint_on BLKSEQ */
/* verilator lint_on WIDTHTRUNC */
/* verilator lint_on WIDTHEXPAND */
`default_nettype wire
