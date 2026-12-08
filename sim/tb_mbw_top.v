// ============================================================================
// tb_mbw_top -- self-checking test bench of mbw_top against a golden vector set.
//
//   iverilog -g2005 -I rtl -P tb_mbw_top.W=16 -P tb_mbw_top.MODE=0 \
//            -o tb sim/tb_mbw_top.v rtl/mbw_top.v rtl/mbw_lane.v rtl/mbw_ram.v
//   vvp tb +VEC=vectors/w16_paper_hann_k4 +NIN=896 +NOUT=384 +WIN=1 +LOG2K=2
//
// The source offers sample j after waiting the gap of the vector (idle clocks after
// sample j-1 was accepted) and holds it until in_ready accepts it.  Every output
// word is compared with the model: value, bin and the clock at which it appears.
// ============================================================================
`timescale 1ns / 1ps

module tb_mbw_top;
    parameter W    = 16;
    parameter MODE = 0;
    localparam DW  = 2 * W;
    localparam MAXN = 4096;

    reg clk = 1'b0;
    always #5 clk = ~clk;
    reg rst = 1'b1;

    reg  [1:0]  cfg_window;
    reg  [3:0]  cfg_log2k;
    reg         in_valid = 1'b0, in_first = 1'b0;
    reg  signed [W-1:0] in_re = 0, in_im = 0;
    wire        in_ready;
    wire        out_valid, out_last;
    wire [6:0]  out_bin;
    wire [DW-1:0] out_psd;
    wire [2:0]  phase;

    mbw_top #(.W(W), .MODE(MODE)) dut (
        .clk(clk), .rst(rst), .cfg_window(cfg_window), .cfg_log2k(cfg_log2k),
        .in_valid(in_valid), .in_ready(in_ready), .in_first(in_first), .in_re(in_re), .in_im(in_im),
        .out_valid(out_valid), .out_bin(out_bin), .out_psd(out_psd), .out_last(out_last), .phase(phase));

    reg [63:0] vin  [0:MAXN-1];
    reg [63:0] eval [0:MAXN-1];
    reg [31:0] ebin [0:MAXN-1];
    reg [31:0] ecyc [0:MAXN-1];
    reg [1023:0] vec;
    integer nin, nout, win, log2k, fd, k, rc;
    reg [63:0] t_bin, t_val, t_cyc;

    integer cyc = 0;
    always @(posedge clk) cyc <= rst ? 0 : cyc + 1;

    // ---------------------------------------------------------------- source
    // At the negative edge of clock c the source sets the inputs of clock c; a sample
    // offered while in_ready is high is taken at the end of clock c.
    integer j = 0, wait_n = 0, accepted = 0;
    reg     pres = 1'b0, taken = 1'b0;
    reg [63:0] w;
    always @(negedge clk) if (!rst) begin
        if (taken) begin                       // retire the sample taken in the previous clock
            accepted = accepted + 1;
            j = j + 1;
            pres = 1'b0;
            if (j < nin) begin
                w = vin[j];
                wait_n = w[63:2*W+1] + 1;      // offered at clock (accept + 1 + gap)
            end
        end
        if (!pres && j < nin) begin
            if (wait_n > 0) wait_n = wait_n - 1;
            if (wait_n == 0) begin
                w = vin[j];
                in_first = w[2*W];
                in_re    = w[2*W-1:W];
                in_im    = w[W-1:0];
                pres     = 1'b1;
            end
        end
        in_valid = pres;
        if (!pres) in_first = 1'b0;
        taken = pres && in_ready;
    end

    // ---------------------------------------------------------------- sink
    integer nseen = 0, nerr = 0, ncyc = 0, nbin = 0;
    always @(negedge clk) if (!rst && out_valid) begin
        if (nseen >= nout) begin
            nerr = nerr + 1;
            if (nerr < 10) $display("EXTRA output at clock %0d: bin %0d psd %h", cyc, out_bin, out_psd);
        end else begin
            if (out_psd !== eval[nseen][DW-1:0]) begin
                nerr = nerr + 1;
                if (nerr < 10) $display("MISMATCH word %0d (bin %0d): got %0d expected %0d", nseen, out_bin,
                                        out_psd, eval[nseen][DW-1:0]);
            end
            if (out_bin !== ebin[nseen][6:0]) nbin = nbin + 1;
            if (cyc !== ecyc[nseen]) begin
                ncyc = ncyc + 1;
                if (ncyc < 5) $display("CLOCK word %0d: at %0d expected %0d", nseen, cyc, ecyc[nseen]);
            end
            if (out_last !== (ebin[nseen] == 127)) nbin = nbin + 1;
        end
        nseen = nseen + 1;
    end

    initial begin
        if (!$value$plusargs("VEC=%s", vec)) begin $display("FAIL: +VEC missing"); $finish; end
        if (!$value$plusargs("NIN=%d", nin)) nin = 0;
        if (!$value$plusargs("NOUT=%d", nout)) nout = 0;
        if (!$value$plusargs("WIN=%d", win)) win = 1;
        if (!$value$plusargs("LOG2K=%d", log2k)) log2k = 0;
        cfg_window = win[1:0];
        cfg_log2k  = log2k[3:0];
        $readmemh({vec, "_in.hex"}, vin, 0, nin - 1);
        fd = $fopen({vec, "_out.txt"}, "r");
        if (fd == 0) begin $display("FAIL: cannot open %0s_out.txt", vec); $finish; end
        for (k = 0; k < nout; k = k + 1) begin
            rc = $fscanf(fd, "%d %d %d\n", t_bin, t_val, t_cyc);
            ebin[k] = t_bin; eval[k] = t_val; ecyc[k] = t_cyc;
        end
        $fclose(fd);
        w = vin[0];
        wait_n = w[63:2*W+1] + 1;
        repeat (4) @(posedge clk);
        @(negedge clk) rst = 1'b0;
    end

    initial begin : finish
        wait (rst == 1'b0);
        wait (nseen >= nout && accepted >= nin);
        repeat (200) @(posedge clk);
        if (nerr == 0 && ncyc == 0 && nbin == 0 && nseen == nout && accepted == nin)
            $display("PASS %0s: %0d samples, %0d PSD words bit-exact, every word at its clock (last at %0d)",
                     vec, nin, nout, ecyc[nout-1]);
        else
            $display("FAIL %0s: %0d value errors, %0d clock errors, %0d bin errors, %0d/%0d words, %0d/%0d samples",
                     vec, nerr, ncyc, nbin, nseen, nout, accepted, nin);
        $finish;
    end

    initial begin
        #(64'd20_000_000);
        $display("FAIL: timeout (%0d of %0d words, %0d of %0d samples)", nseen, nout, accepted, nin);
        $finish;
    end
endmodule
