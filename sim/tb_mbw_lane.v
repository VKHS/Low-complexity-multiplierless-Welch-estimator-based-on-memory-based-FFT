// ============================================================================
// tb_mbw_lane -- every constant of a lane against the output of the Python model.
//
//   iverilog -g2005 -I rtl -P tb_mbw_lane.MODE=0 -o tbl sim/tb_mbw_lane.v \
//            rtl/mbw_lane.v rtl/mbw_lane_mult.v rtl/mbw_lane_cordic.v
//   vvp tbl +VEC=vectors/lane_paper.txt
//
// MODE 0 / 1: CCSSI lane (paper / fine constants), 2: multiplier lane, 3: CORDIC lane.
// Lines: vr vi q r s idx pr pi.  W = 24 (the widest data path): inputs are 26-bit
// extremes and random words; the outputs are compared after the two lane stages.
// ============================================================================
`timescale 1ns / 1ps

module tb_mbw_lane;
    parameter MODE = 0;
    localparam W  = 24;
    localparam PW = W + 34;

    reg clk = 1'b0;
    always #5 clk = ~clk;

    reg  signed [W+1:0] vr, vi;
    reg  [1:0] q;
    reg  [3:0] r;
    reg        s;
    reg  [4:0] idx;
    wire signed [PW-1:0] pr, pi;

    generate
        if (MODE == 2) begin : g_dut
            mbw_lane_mult #(.W(W)) dut (.clk(clk), .en1(1'b1), .en2(1'b1), .vr(vr), .vi(vi), .q(q), .r(r), .s(s),
                                        .idx(idx), .pr(pr), .pi(pi));
        end else if (MODE == 3) begin : g_dut
            mbw_lane_cordic #(.W(W)) dut (.clk(clk), .en1(1'b1), .en2(1'b1), .vr(vr), .vi(vi), .q(q), .r(r), .s(s),
                                          .idx(idx), .pr(pr), .pi(pi));
        end else begin : g_dut
            mbw_lane #(.W(W), .MODE(MODE)) dut (.clk(clk), .en1(1'b1), .en2(1'b1), .vr(vr), .vi(vi), .q(q), .r(r), .s(s),
                                                 .idx(idx), .pr(pr), .pi(pi));
        end
    endgenerate

    reg [1023:0] vec;
    integer fd, rc, n, nerr;
    reg signed [63:0] a_vr, a_vi, a_pr, a_pi;
    integer a_q, a_r, a_s, a_idx;

    initial begin
        if (!$value$plusargs("VEC=%s", vec)) begin $display("FAIL: +VEC missing"); $finish; end
        fd = $fopen(vec, "r");
        if (fd == 0) begin $display("FAIL: cannot open %0s", vec); $finish; end
        n = 0; nerr = 0;
        while (!$feof(fd)) begin
            rc = $fscanf(fd, "%d %d %d %d %d %d %d %d\n", a_vr, a_vi, a_q, a_r, a_s, a_idx, a_pr, a_pi);
            if (rc == 8) begin
                @(negedge clk);
                vr = a_vr; vi = a_vi; q = a_q; r = a_r; s = a_s; idx = a_idx;
                @(negedge clk); @(negedge clk);              // two pipeline stages
                if (pr !== a_pr[PW-1:0] || pi !== a_pi[PW-1:0]) begin
                    nerr = nerr + 1;
                    if (nerr < 10) $display("MISMATCH q=%0d r=%0d s=%0d idx=%0d: got (%0d, %0d) expected (%0d, %0d)",
                                            a_q, a_r, a_s, a_idx, pr, pi, a_pr, a_pi);
                end
                n = n + 1;
            end
        end
        $fclose(fd);
        if (nerr == 0 && n > 0) $display("PASS %0s: %0d lane outputs exact", vec, n);
        else $display("FAIL %0s: %0d of %0d lane outputs wrong", vec, nerr, n);
        $finish;
    end
endmodule
