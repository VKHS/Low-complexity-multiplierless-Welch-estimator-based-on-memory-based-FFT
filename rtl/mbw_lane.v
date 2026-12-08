// ============================================================================
// mbw_lane -- the CCSSI processing element: one shift-and-add micro-rotation lane.
//
//   p = ( (-j)^q * (a_r + j s b_r) * v ) * N_idx                 exact, no rounding
//
//   stage 1: trivial rotation (-j)^q (swap / negate); four micro-rotation branches
//            a_r*u_re, a_r*u_im, b_r*u_re, b_r*u_im, each the sum of two shifted
//            copies of its operand (term ROM mbw_grom, combined coefficient
//            selection by r); the branches combine into the Gaussian product
//   stage 2: radius scaling / filter tap: four shifted copies of each product
//            component, added or subtracted (term ROM mbw_nrom, selected by idx)
//
// s = 1 rotates by +angle (a + jb), s = 0 by -angle (a - jb).  One lane serves
// the FFT twiddles (q, r, s, idx = r), the FD filter (idx 9..12) and the window
// filter (idx 13..24, q = r = 0).  The consumer rounds the product once.
// Latency: two clocks.  Output width W + 25 (>= W + GB + 18, GB <= 7).
// en1 / en2 load the registers of stage 1 / stage 2: an idle lane holds its
// registers (operand isolation for dynamic power).
// ============================================================================
`timescale 1ns / 1ps
`default_nettype none
// Operands are sign-extended on purpose; the ROM functions use blocking assignments.
/* verilator lint_off WIDTHEXPAND */
/* verilator lint_off WIDTHTRUNC */
/* verilator lint_off BLKSEQ */
/* verilator lint_off VARHIDDEN */

module mbw_lane #(
    parameter W    = 16,
    parameter MODE = 0           // 0 = paper constants, 1 = fine constants
) (
    input  wire                 clk,
    input  wire                 en1,
    input  wire                 en2,
    input  wire signed [W+1:0]  vr,      // W+2 bits: sums/differences of W-bit words
    input  wire signed [W+1:0]  vi,
    input  wire [1:0]           q,
    input  wire [3:0]           r,
    input  wire                 s,
    input  wire [4:0]           idx,
    output reg  signed [W+24:0] pr,
    output reg  signed [W+24:0] pi
);
    localparam [0:0] M = MODE[0:0];

`include "mbw_consts.vh"

    localparam UW = W + 3;               // after the trivial rotation
    localparam GW = UW + GB;             // Gaussian product
    localparam PW = W + 25;              // normalised product (>= GW + 15)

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

    wire [19:0] g = mbw_grom(M, r);

    // one micro-rotation branch: c * u with c = sum of two signed power-of-two terms
    function signed [GW-1:0] branch;
        input signed [UW-1:0] u;
        input [9:0]           t;             // {en1, minus1, sh1[2:0], en0, minus0, sh0[2:0]}
        reg signed [GW-1:0] x0, x1;
        begin
            x0 = t[4] ? ($signed({{GB{u[UW-1]}}, u}) <<< t[2:0]) : {GW{1'b0}};
            x1 = t[9] ? ($signed({{GB{u[UW-1]}}, u}) <<< t[7:5]) : {GW{1'b0}};
            case ({t[8], t[3]})
                2'b00:   branch =  x0 + x1;
                2'b01:   branch =  x1 - x0;
                2'b10:   branch =  x0 - x1;
                default: branch = -x0 - x1;
            endcase
        end
    endfunction

    wire signed [GW-1:0] a_ur = branch(ur, g[9:0]);
    wire signed [GW-1:0] a_ui = branch(ui, g[9:0]);
    wire signed [GW-1:0] b_ur = branch(ur, g[19:10]);
    wire signed [GW-1:0] b_ui = branch(ui, g[19:10]);

    reg signed [GW-1:0] gr, gi;
    reg [4:0]           idx1;

    // ---------------------------------------------------------------- stage 2
    function signed [PW-1:0] term;
        input signed [GW-1:0] x;
        input [5:0]           t;             // {en, minus, sh[3:0]}
        reg signed [PW-1:0] y;
        begin
            y = t[5] ? ($signed({{(PW-GW){x[GW-1]}}, x}) <<< t[3:0]) : {PW{1'b0}};
            term = t[4] ? -y : y;
        end
    endfunction

    function signed [PW-1:0] scale;
        input signed [GW-1:0] x;
        input [23:0]          t;
        scale = (term(x, t[5:0]) + term(x, t[11:6])) + (term(x, t[17:12]) + term(x, t[23:18]));
    endfunction

    wire [23:0] n = mbw_nrom(M, idx1);

    always @(posedge clk) begin
        if (en1) begin
            gr   <= s ? (a_ur - b_ui) : (a_ur + b_ui);
            gi   <= s ? (a_ui + b_ur) : (a_ui - b_ur);
            idx1 <= idx;
        end
        if (en2) begin
            pr   <= scale(gr, n);
            pi   <= scale(gi, n);
        end
    end
endmodule

/* verilator lint_on VARHIDDEN */
/* verilator lint_on BLKSEQ */
/* verilator lint_on WIDTHTRUNC */
/* verilator lint_on WIDTHEXPAND */
`default_nettype wire
