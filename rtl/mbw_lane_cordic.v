// ============================================================================
// mbw_lane_cordic -- the lane with a CORDIC rotator (comparison design)
//
//   stage 1: trivial rotation (-j)^q (swap / negate); NI unrolled CORDIC
//            micro-rotations of (u << GG) towards the angle s' r pi/32:
//              sigma_i = sign(z_i)
//              x_{i+1} = x_i - sigma_i (y_i >>> i)
//              y_{i+1} = y_i + sigma_i (x_i >>> i)
//              z_{i+1} = z_i - sigma_i atan(2^-i)
//            z_0 from the angle ROM mbw_theta, atan(2^-i) from mbw_atan (16
//            fraction bits); r = 0 (every filter tap, and W64^0) bypasses them
//   stage 2: the four-term shift-and-add normaliser of the CCSSI lane: N = K_NI
//            (mbw_kterms, undoes the CORDIC growth) for r = 1..8, 2^14 for r = 0,
//            the FD or window tap for idx 9..24; then GG guard bits are dropped
//            (arithmetic shift, E = 14 fraction bits remain)
//
// Ports, latency (two clocks), enables and output scale are those of mbw_lane,
// so mbw_top keeps its controller and its schedule (MODE = 3).  Keeping the two-
// clock latency puts all NI micro-rotations in stage 1: NI adders deep.
// ============================================================================
`timescale 1ns / 1ps
`default_nettype none
/* verilator lint_off WIDTHEXPAND */
/* verilator lint_off WIDTHTRUNC */
/* verilator lint_off BLKSEQ */
/* verilator lint_off UNUSEDPARAM */
/* verilator lint_off UNUSEDSIGNAL */
/* verilator lint_off VARHIDDEN */

module mbw_lane_cordic #(
    parameter W  = 16,
    parameter NI = 10,                   // micro-rotations, 1..16
    parameter GG = 4                     // guard bits of the x / y path
) (
    input  wire                 clk,
    input  wire                 en1,
    input  wire                 en2,
    input  wire signed [W+1:0]  vr,
    input  wire signed [W+1:0]  vi,
    input  wire [1:0]           q,
    input  wire [3:0]           r,
    input  wire                 s,
    input  wire [4:0]           idx,
    output reg  signed [W+24:0] pr,
    output reg  signed [W+24:0] pi
);
    localparam MODE = 0;                 // the shared tables of mbw_consts.vh

`include "mbw_consts.vh"

    localparam UW = W + 3;               // after the trivial rotation
    localparam XW = UW + GG + 1;         // x / y path: guard bits, growth 1/K < 2
    localparam ZW = 18;                  // angle path: 16 fraction bits (generated tables)
    localparam SW = XW + 17;             // normaliser sum before the guard bits drop
    localparam PW = W + 25;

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

    wire signed [XW-1:0] x0 = $signed(ur) <<< GG;
    wire signed [XW-1:0] y0 = $signed(ui) <<< GG;
    wire signed [ZW-1:0] th = mbw_theta(r);
    wire signed [ZW-1:0] z0 = s ? th : -th;

    // the iterations, one slice of xs / ys / zs per micro-rotation (each slice depends on the
    // previous one only; split_var tells Verilator to order the slices separately)
    wire [XW*(NI+1)-1:0] xs /*verilator split_var*/;
    wire [XW*(NI+1)-1:0] ys /*verilator split_var*/;
    wire [ZW*(NI+1)-1:0] zs /*verilator split_var*/;
    assign xs[XW-1:0] = x0;
    assign ys[XW-1:0] = y0;
    assign zs[ZW-1:0] = z0;

    genvar k;
    generate
        for (k = 0; k < NI; k = k + 1) begin : g_it
            wire signed [XW-1:0] x = xs[k*XW +: XW];
            wire signed [XW-1:0] y = ys[k*XW +: XW];
            wire signed [ZW-1:0] z = zs[k*ZW +: ZW];
            wire signed [ZW-1:0] a = mbw_atan(k);
            wire                 m = z[ZW-1];            // sigma = -1
            assign xs[(k+1)*XW +: XW] = m ? (x + (y >>> k)) : (x - (y >>> k));
            assign ys[(k+1)*XW +: XW] = m ? (y - (x >>> k)) : (y + (x >>> k));
            assign zs[(k+1)*ZW +: ZW] = m ? (z + a) : (z - a);
        end
    endgenerate

    wire byp = (r == 4'd0);
    reg signed [XW-1:0] cr, ci;
    reg [4:0]           idx1;

    // ---------------------------------------------------------------- stage 2
    function signed [SW-1:0] term;
        input signed [XW-1:0] x;
        input [5:0]           t;             // {en, minus, sh[3:0]}
        reg signed [SW-1:0] y;
        begin
            y = t[5] ? ($signed({{(SW-XW){x[XW-1]}}, x}) <<< t[3:0]) : {SW{1'b0}};
            term = t[4] ? -y : y;
        end
    endfunction

    function signed [SW-1:0] scale;
        input signed [XW-1:0] x;
        input [23:0]          t;
        scale = (term(x, t[5:0]) + term(x, t[11:6])) + (term(x, t[17:12]) + term(x, t[23:18]));
    endfunction

    wire [23:0] nt = (idx1 != 5'd0 && idx1 <= 5'd8) ? mbw_kterms(NI) : mbw_nrom(1'b0, idx1);
    wire signed [SW-1:0] nr = scale(cr, nt);
    wire signed [SW-1:0] ni = scale(ci, nt);

    always @(posedge clk) begin
        if (en1) begin
            cr   <= byp ? x0 : xs[NI*XW +: XW];
            ci   <= byp ? y0 : ys[NI*XW +: XW];
            idx1 <= idx;
        end
        if (en2) begin
            pr   <= nr >>> GG;
            pi   <= ni >>> GG;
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
