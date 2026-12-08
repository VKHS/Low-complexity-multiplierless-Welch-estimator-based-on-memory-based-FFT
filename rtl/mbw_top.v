// ============================================================================
// mbw_top -- low-complexity multiplierless Welch PSD estimator, memory-based FFT
//
// 128-point Welch PSD, 50 % overlap, from 64-sample chunks (Khalili Sadaghiani,
// Sheikhaei, Forouzandeh, JCSC 31(15) 2220003, 2022).  One CCSSI lane (mbw_lane)
// is the shared processing element of the FFT, the FD (approximate) filter and
// the window filter.  Per chunk the controller runs five phases (clocks without
// input pauses; c = 3 for the Blackman window, 2 otherwise):
//
//   LOAD   64        input commutator: x(i) -> bank (n0+n1+n2) mod 4, address 4 n2 + n1
//   FFT   127        radix-4 passes CH-1, CH-2 (54 clocks each: one butterfly per three
//                    clocks, its three twiddles through the lane) and CH-3 (19 clocks:
//                    one butterfly per clock, no twiddles); four reads, barrel shifter,
//                    radix-2^2 butterfly with safe scaling, four writes in place
//   M1     66        BF selector: X1 (M_5) and X2 (banks, digit-reversed) ->
//                    E = (X1+X2)/2 into Y(2n), D = (X1-X2)/2 into the D buffer, M_5 <- X2
//   FD    268        approximate filter folded by four: 8-word shift register, one tap
//                    per clock -> O(n) = -j sum_p c_p [D(n-p) - D(n+1+p)] into Y(2n+1)
//   WIN   13+128c    window filter folded by c (5-word shift register), square unit
//                    (one squarer, real then imaginary part), Save/Add unit:
//                    acc(k) += round(|Yw(k)|^2 / K); after K segments the PSD word of
//                    bin k leaves on out_* at WIN clock 12 + c + c k
//
// The first chunk of a record (in_first) only fills M_5 (LOAD, FFT, M1).
// Parameters: W = data word length (8..24), MODE = lane: CCSSI constant set
// (0 = paper, Table 1 / Fig. 4; 1 = fine, repository) or a comparison lane with the
// same ports and latency (2 = ordinary multiplication, mbw_lane_mult; 3 = CORDIC,
// mbw_lane_cordic), LP = 1 for the low-power
// measures (memory read enables, clock enables of the lane, operand isolation of
// an idle lane); LP = 0 gives the same results with free-running registers.
// ============================================================================
`timescale 1ns / 1ps
`default_nettype none
// Narrower operands are sign-extended into wider sums on purpose; loop variables
// of the register shifts use blocking assignments.
/* verilator lint_off WIDTHEXPAND */
/* verilator lint_off BLKSEQ */

module mbw_top #(
    parameter W    = 16,
    parameter MODE = 0,
    parameter LP   = 1
) (
    input  wire                clk,
    input  wire                rst,            // synchronous, active high
    input  wire [1:0]          cfg_window,     // 0 rect, 1 Hann, 2 Hamming, 3 Blackman
    input  wire [3:0]          cfg_log2k,      // K = 2^cfg_log2k segments per PSD
    input  wire                in_valid,
    output wire                in_ready,
    input  wire                in_first,       // first sample of a record
    input  wire signed [W-1:0] in_re,
    input  wire signed [W-1:0] in_im,
    output reg                 out_valid,
    output reg  [6:0]          out_bin,
    output reg  [2*W-1:0]      out_psd,
    output reg                 out_last,
    output wire [2:0]          phase
);
    localparam E  = 14;
    localparam PW = W + 25;                     // lane product width
    localparam DW = 2 * W;                      // complex word {re, im}

    localparam [2:0] S_LOAD = 3'd0, S_FFT = 3'd1, S_M1 = 3'd2, S_FD = 3'd3, S_WIN = 3'd4;
    localparam [1:0] K_FFT = 2'd1, K_FD = 2'd2, K_WIN = 2'd3;

    // ------------------------------------------------------------------ helpers
    function [1:0] bank_of;                     // (n0 + n1 + n2) mod 4
        input [5:0] i;
        bank_of = i[1:0] + i[3:2] + i[5:4];
    endfunction

    /* verilator lint_off UNUSEDSIGNAL */
    function [3:0] addr_of;                     // 4 n2 + n1 (n0 selects the bank)
        input [5:0] i;
        addr_of = {i[5:4], i[3:2]};
    endfunction
    /* verilator lint_on UNUSEDSIGNAL */

    function [5:0] digrev;                      // base-4 digit reversal
        input [5:0] k;
        digrev = {k[1:0], k[3:2], k[5:4]};
    endfunction

    function [5:0] opnd;                        // operand m of butterfly t in pass p
        input [1:0] p;
        input [3:0] t;
        input [1:0] m;
        case (p)
            2'd0:    opnd = {m, t};                         // t + 16 m
            2'd1:    opnd = {t[3:2], m, t[1:0]};            // 16 u + 4 m + v
            default: opnd = {t[3:2], t[1:0], m};            // 16 u + 4 v + m
        endcase
    endfunction

    function [5:0] expo;                        // twiddle exponent of output q (no multiplier)
        input [1:0] p;
        input [3:0] t;
        input [1:0] q;
        reg [5:0] base;
        begin
            base = (p == 2'd0) ? {2'b00, t} : (p == 2'd1) ? {2'b00, t[1:0], 2'b00} : 6'd0;
            case (q)
                2'd0:    expo = 6'd0;
                2'd1:    expo = base;
                2'd2:    expo = {base[4:0], 1'b0};
                default: expo = base + {base[4:0], 1'b0};
            endcase
        end
    endfunction

    function [6:0] twctl;                       // W64^e = (-j)^q (rotation r, direction s): {q, r, s}
        input [5:0] e;
        reg big;
        begin
            big = (e[3:0] > 4'd8);
            twctl = big ? {e[5:4] + 2'd1, 4'd0 - e[3:0], 1'b1} : {e[5:4], e[3:0], 1'b0};
        end
    endfunction

    // v/2 with von Neumann rounding (safe scaling).  Every use halves a sum or difference of
    // two W-bit words (or of a W-bit and a negated W-bit word), whose half fits W bits.
    /* verilator lint_off UNUSEDSIGNAL */
    function signed [W-1:0] vnh;
        input signed [W+1:0] v;                 // bit W+1 repeats bit W (the half fits W bits)
        vnh = {v[W:2], v[1] | v[0]};
    endfunction
    /* verilator lint_on UNUSEDSIGNAL */

    function signed [W-1:0] sat_w;              // clamp a W+2-bit value to W bits
        input signed [W+1:0] v;
        begin
            if (v > $signed({3'b000, {(W-1){1'b1}}}))       sat_w = {1'b0, {(W-1){1'b1}}};
            else if (v < $signed({3'b111, {(W-1){1'b0}}}))  sat_w = {1'b1, {(W-1){1'b0}}};
            else                                             sat_w = v[W-1:0];
        end
    endfunction

    function signed [W+1:0] rnd_e;              // round(p / 2^E) half up, kept to W+2 bits (saturating)
        input signed [PW+1:0] p;
        reg signed [PW+1:0] t;
        begin
            t = (p + (1 <<< (E - 1))) >>> E;
            if (t > $signed({1'b0, {(W+1){1'b1}}}))       rnd_e = {1'b0, {(W+1){1'b1}}};
            else if (t < $signed({1'b1, {(W+1){1'b0}}}))  rnd_e = {1'b1, {(W+1){1'b0}}};
            else                                          rnd_e = t[W+1:0];
        end
    endfunction

    // |a|^2 by shift-and-add over the folded partial-product array:
    // a^2 = sum_i a_i (2^(2i) + 2^(2i+2) (a >> (i+1)))   (half the rows of a multiplier)
    function [2*W-1:0] sq;
        input [W-1:0] a;
        integer i;
        reg [2*W-1:0] acc, ext;
        begin
            acc = {2*W{1'b0}};
            ext = {{W{1'b0}}, a};
            for (i = 0; i < W; i = i + 1)
                if (a[i]) acc = acc + (((ext >> (i + 1)) << (2 * i + 2)) | ({{(2*W-1){1'b0}}, 1'b1} << (2 * i)));
            sq = acc;
        end
    endfunction

    function [W-1:0] absw;                      // |v| of a W-bit value (2^(W-1) fits W bits)
        input signed [W-1:0] v;
        absw = v[W-1] ? (~v + 1'b1) : v;
    endfunction

    // ------------------------------------------------------------------ state
    reg [2:0]  st;
    reg [8:0]  pc;                              // clock within the phase
    reg [1:0]  pass;
    reg [5:0]  lcnt;                            // samples of the chunk loaded
    reg        has_prev;                        // M_5 holds the previous chunk of this record
    reg [14:0] seg;                             // segment within the group of K
    assign phase    = st;
    assign in_ready = (st == S_LOAD);

    wire [14:0] kmask    = (15'd1 << cfg_log2k) - 15'd1;
    wire        seg_first = ((seg & kmask) == 15'd0);
    wire        seg_last  = ((seg & kmask) == kmask);
    wire        blk       = (cfg_window == 2'd3);           // Blackman: three taps per bin
    wire [1:0]  wc        = blk ? 2'd3 : 2'd2;              // WIN clocks per bin
    wire [8:0]  win_len   = blk ? 9'd396 : 9'd268;          // last WIN clock: 12 + 128 c

    // ------------------------------------------------------------------ memories
    reg  [3:0]    bk_we;
    reg  [3:0]    bk_wa [0:3];
    reg  [DW-1:0] bk_wd [0:3];
    reg  [3:0]    bk_ra [0:3];
    wire          bk_re;
    wire [DW-1:0] bk_rd [0:3];
    genvar gb;
    generate
        for (gb = 0; gb < 4; gb = gb + 1) begin : g_bank       // banks M_1 .. M_4
            mbw_ram #(.AW(4), .DW(DW)) u_bank (
                .clk(clk), .we(bk_we[gb]), .waddr(bk_wa[gb]), .wdata(bk_wd[gb]),
                .re(bk_re), .raddr(bk_ra[gb]), .rdata(bk_rd[gb]));
        end
    endgenerate

    reg           m5_we;                        // M_5: spectrum of the previous chunk
    reg  [5:0]    m5_wa, m5_ra;
    reg  [DW-1:0] m5_wd;
    wire [DW-1:0] m5_rd;
    mbw_ram #(.AW(6), .DW(DW)) u_m5 (.clk(clk), .we(m5_we), .waddr(m5_wa), .wdata(m5_wd),
                                     .re(m_iss || LP == 0), .raddr(m5_ra), .rdata(m5_rd));
    reg           db_we;                        // D buffer: input of the FD filter
    reg  [5:0]    db_wa, db_ra;
    reg  [DW-1:0] db_wd;
    wire [DW-1:0] db_rd;
    mbw_ram #(.AW(6), .DW(DW)) u_db (.clk(clk), .we(db_we), .waddr(db_wa), .wdata(db_wd),
                                     .re(fd_rd || LP == 0), .raddr(db_ra), .rdata(db_rd));
    reg           yb_we;                        // Y buffer: segment spectrum (E even, O odd)
    reg  [6:0]    yb_wa, yb_ra;
    reg  [DW-1:0] yb_wd;
    wire [DW-1:0] yb_rd;
    mbw_ram #(.AW(7), .DW(DW)) u_yb (.clk(clk), .we(yb_we), .waddr(yb_wa), .wdata(yb_wd),
                                     .re(w_rd || LP == 0), .raddr(yb_ra), .rdata(yb_rd));
    reg           ac_we;                        // Save/Add memory: 128 accumulated PSD words
    reg  [6:0]    ac_wa, ac_ra;
    reg  [DW-1:0] ac_wd;
    wire [DW-1:0] ac_rd;
    mbw_ram #(.AW(7), .DW(DW)) u_ac (.clk(clk), .we(ac_we), .waddr(ac_wa), .wdata(ac_wd),
                                     .re(wy_v3 || LP == 0), .raddr(ac_ra), .rdata(ac_rd));

    // ------------------------------------------------------------------ CCSSI processing element
    reg  signed [W+1:0]  ln_vr, ln_vi;
    reg  [1:0]           ln_q;
    reg  [3:0]           ln_r;
    reg                  ln_s;
    reg  [4:0]           ln_ix;
    wire signed [PW-1:0] ln_pr, ln_pi;
    // the processing element: the CCSSI lane, or a comparison lane with the same ports and latency
    generate
        if (MODE == 2) begin : g_lane
            mbw_lane_mult #(.W(W)) u_lane (
                .clk(clk), .en1(lt_v0 || LP == 0), .en2(lt_v1 || LP == 0), .vr(ln_vr), .vi(ln_vi), .q(ln_q), .r(ln_r),
                .s(ln_s), .idx(ln_ix), .pr(ln_pr), .pi(ln_pi));
        end else if (MODE == 3) begin : g_lane
            mbw_lane_cordic #(.W(W)) u_lane (
                .clk(clk), .en1(lt_v0 || LP == 0), .en2(lt_v1 || LP == 0), .vr(ln_vr), .vi(ln_vi), .q(ln_q), .r(ln_r),
                .s(ln_s), .idx(ln_ix), .pr(ln_pr), .pi(ln_pi));
        end else begin : g_lane
            mbw_lane #(.W(W), .MODE(MODE)) u_lane (
                .clk(clk), .en1(lt_v0 || LP == 0), .en2(lt_v1 || LP == 0), .vr(ln_vr), .vi(ln_vi), .q(ln_q), .r(ln_r),
                .s(ln_s), .idx(ln_ix), .pr(ln_pr), .pi(ln_pi));
        end
    endgenerate
    // lane tags: what enters the lane this clock, and what leaves it two clocks later
    reg        lt_v0, lt_v1, lt_v2;
    reg [1:0]  lt_k0, lt_k1, lt_k2;             // K_FFT / K_FD / K_WIN
    reg [1:0]  lt_d0, lt_d1, lt_d2;             // twiddle output q-1, FD tap, window tap
    reg        lt_l0, lt_l1, lt_l2;             // last tap of an FD / WIN result
    reg [6:0]  lt_n0, lt_n1, lt_n2;             // FD bin n / WIN bin k
    // one accumulator and one rounding unit behind the lane, shared by every phase:
    // FFT words are rounded one by one; FD and window results sum their taps first
    reg  signed [PW+1:0] la_r, la_i;
    wire        la_first = (lt_k2 == K_FFT) || (lt_d2 == 2'd0);
    wire signed [PW+1:0] la0  = {(PW+2){1'b0}};
    wire signed [PW+1:0] ls_r = (la_first ? la0 : la_r) + ln_pr;     // signed zero: sign extension of ln_pr
    wire signed [PW+1:0] ls_i = (la_first ? la0 : la_i) + ln_pi;
    wire signed [W+1:0]  lr_r = rnd_e(ls_r);
    wire signed [W+1:0]  lr_i = rnd_e(ls_i);

    // ------------------------------------------------------------------ FFT datapath
    reg  [4:0] f_bn;                            // butterflies issued in this pass
    reg  [1:0] f_sub;                           // clock within the three-clock issue period
    reg        f1_v, f2_v, f3_v;
    reg [1:0]  f_rot1;
    reg [5:0]  f_i1 [0:3], f_i2 [0:3], f_i3 [0:3], f_iz [0:3];
    reg [6:0]  f_tw1 [1:3], f_tw2 [1:3], f_tw3 [1:3];
    reg signed [W-1:0] b_r [0:3], b_i [0:3];    // after BF2-1
    reg signed [W-1:0] y_r [0:3], y_i [0:3];    // after BF2-2
    reg signed [W-1:0] z_r [0:3], z_i [0:3];    // twiddled, waiting for the write
    reg [2:0]  f_ls;                            // one-hot: y1, y2, y3 enter the lane
    reg        f_wv;                            // write the four z words this clock

    wire       pass2  = (pass == 2'd2);
    wire       f_iss  = (st == S_FFT) && (f_bn < 5'd16) && (pass2 || f_sub == 2'd0);
    wire [3:0] f_t    = f_bn[3:0];
    wire [5:0] i0 = opnd(pass, f_t, 2'd0), i1 = opnd(pass, f_t, 2'd1);
    wire [5:0] i2 = opnd(pass, f_t, 2'd2), i3 = opnd(pass, f_t, 2'd3);

    wire signed [W-1:0] a_r [0:3];              // operands after the barrel shifter
    wire signed [W-1:0] a_i [0:3];
    genvar gm;
    generate
        for (gm = 0; gm < 4; gm = gm + 1) begin : g_bsh
            wire [1:0] src = gm[1:0] + f_rot1;
            assign a_r[gm] = bk_rd[src][DW-1:W];
            assign a_i[gm] = bk_rd[src][W-1:0];
        end
    endgenerate
    // BF2-1 (on F1), BF2-2 with -j on b3 (on F2)
    wire signed [W+1:0] s02r = a_r[0] + a_r[2], s02i = a_i[0] + a_i[2];
    wire signed [W+1:0] d02r = a_r[0] - a_r[2], d02i = a_i[0] - a_i[2];
    wire signed [W+1:0] s13r = a_r[1] + a_r[3], s13i = a_i[1] + a_i[3];
    wire signed [W+1:0] d13r = a_r[1] - a_r[3], d13i = a_i[1] - a_i[3];
    wire signed [W+1:0] t01r = b_r[0] + b_r[1], t01i = b_i[0] + b_i[1];
    wire signed [W+1:0] u01r = b_r[0] - b_r[1], u01i = b_i[0] - b_i[1];
    wire signed [W+1:0] t23r = b_r[2] + b_i[3], t23i = b_i[2] - b_r[3];
    wire signed [W+1:0] u23r = b_r[2] - b_i[3], u23i = b_i[2] + b_r[3];

    // ------------------------------------------------------------------ M1 datapath
    reg        m_v1, m_v2;
    reg [5:0]  m_k1, m_k2;
    reg [1:0]  m_b1;
    reg signed [W-1:0] e_r, e_i, d_r, d_i;
    reg [DW-1:0] x2_2;
    wire       m_iss = (st == S_M1) && (pc < 9'd64);
    wire [5:0] m_k   = pc[5:0];
    wire [5:0] m_pos = digrev(m_k);
    wire [DW-1:0] x2w = bk_rd[m_b1];
    wire signed [W-1:0] x2r = x2w[DW-1:W], x2i = x2w[W-1:0];
    wire signed [W-1:0] x1r = m5_rd[DW-1:W], x1i = m5_rd[W-1:0];
    wire signed [W+1:0] me_r = x1r + x2r, me_i = x1i + x2i;
    wire signed [W+1:0] md_r = x1r - x2r, md_i = x1i - x2i;

    // ------------------------------------------------------------------ FD datapath
    reg signed [W-1:0] sr_r [0:7], sr_i [0:7];  // D(n-3) .. D(n+4)
    reg        fd_rv;
    reg [1:0]  fd_d;                            // tap of the bin (one per clock)
    reg [6:0]  fd_n;                            // bin (64 = done)
    reg        fo_v;
    reg [5:0]  fo_n;
    reg signed [W-1:0] fo_r, fo_i;
    wire       fd_on  = (st == S_FD) && (pc >= 9'd9) && (fd_n < 7'd64);
    wire       fd_rd  = (st == S_FD) && ((pc <= 9'd7) || (fd_on && fd_d == 2'd2 && fd_n <= 7'd62));
    wire [5:0] fd_ra  = (pc <= 9'd7) ? (pc[5:0] - 6'd3) : (fd_n[5:0] + 6'd5);

    // ------------------------------------------------------------------ window, square, Save/Add
    reg signed [W-1:0] wr_r [0:4], wr_i [0:4];  // Y(k-2) .. Y(k+2)
    reg        w_rv;
    reg [1:0]  w_d;                             // tap of the bin (one per clock)
    reg [7:0]  w_k;                             // bin (128 = done)
    reg signed [W-1:0]  yw_r, yw_i;
    reg        wy_v1, wy_v2, wy_v3, wy_v4;      // Yw ready, square real, square imaginary, sum
    reg [6:0]  wy_k1, wy_k2, wy_k3, wy_k4;
    reg [2*W-1:0] sq_r, sq_i, q_term;
    wire       w_on   = (st == S_WIN) && (pc >= 9'd6) && (w_k < 8'd128);
    wire       w_rd   = (st == S_WIN) && ((pc <= 9'd4) || (w_on && w_d == wc - 2'd2 && w_k <= 8'd126));
    wire [6:0] w_ra   = (pc <= 9'd4) ? (pc[6:0] - 7'd2) : (w_k[6:0] + 7'd3);
    wire [4:0] w_base = 5'd13 + {2'b00, cfg_window, 1'b0} + {3'b000, cfg_window};   // 13 + 3 window
    wire [2*W-1:0] sq_out = sq(wy_v1 ? absw(yw_r) : absw(yw_i));     // one squarer, two clocks
    /* verilator lint_off UNUSEDSIGNAL */
    wire [2*W:0]   p_sum  = {1'b0, sq_r} + {1'b0, sq_i};
    wire [2*W:0]   p_rnd  = (cfg_log2k == 4'd0) ? p_sum
                          : ((p_sum + ({{2*W{1'b0}}, 1'b1} << (cfg_log2k - 4'd1))) >> cfg_log2k);
    /* verilator lint_on UNUSEDSIGNAL */
    wire [2*W-1:0] s_new  = (seg_first ? {2*W{1'b0}} : ac_rd) + q_term;

    // ------------------------------------------------------------------ CCSSI selector
    // operands A, B of the pre-adder in front of the lane: v = A + B or A - B
    reg signed [W-1:0] pa_r, pa_i, pb_r, pb_i;
    reg                p_sub;
    wire signed [W+1:0] pv_r = p_sub ? (pa_r - pb_r) : (pa_r + pb_r);
    wire signed [W+1:0] pv_i = p_sub ? (pa_i - pb_i) : (pa_i + pb_i);
    always @* begin
        pa_r = {W{1'b0}}; pa_i = {W{1'b0}}; pb_r = {W{1'b0}}; pb_i = {W{1'b0}}; p_sub = 1'b0;
        case (st)
            S_FFT: begin
                if (f_ls[0])      begin pa_r = y_r[1]; pa_i = y_i[1]; end
                else if (f_ls[1]) begin pa_r = y_r[2]; pa_i = y_i[2]; end
                else              begin pa_r = y_r[3]; pa_i = y_i[3]; end
            end
            S_FD: begin                         // D(n-d) - D(n+1+d)
                p_sub = 1'b1;
                case (fd_d)
                    2'd0:    begin pa_r = sr_r[3]; pa_i = sr_i[3]; pb_r = sr_r[4]; pb_i = sr_i[4]; end
                    2'd1:    begin pa_r = sr_r[2]; pa_i = sr_i[2]; pb_r = sr_r[5]; pb_i = sr_i[5]; end
                    2'd2:    begin pa_r = sr_r[1]; pa_i = sr_i[1]; pb_r = sr_r[6]; pb_i = sr_i[6]; end
                    default: begin pa_r = sr_r[0]; pa_i = sr_i[0]; pb_r = sr_r[7]; pb_i = sr_i[7]; end
                endcase
            end
            default: begin                      // window: Y(k), Y(k-1) + Y(k+1), Y(k-2) + Y(k+2)
                case (w_d)
                    2'd0:    begin pa_r = wr_r[2]; pa_i = wr_i[2]; end
                    2'd1:    begin pa_r = wr_r[1]; pa_i = wr_i[1]; pb_r = wr_r[3]; pb_i = wr_i[3]; end
                    default: begin pa_r = wr_r[0]; pa_i = wr_i[0]; pb_r = wr_r[4]; pb_i = wr_i[4]; end
                endcase
            end
        endcase
    end

    always @* begin
        ln_q = 2'd0; ln_r = 4'd0; ln_s = 1'b0; ln_ix = 5'd0;
        lt_v0 = 1'b0; lt_k0 = 2'd0; lt_d0 = 2'd0; lt_l0 = 1'b0; lt_n0 = 7'd0;
        case (st)
            S_FFT: if (f_ls != 3'b000) begin    // twiddles of butterfly outputs 1, 2, 3
                lt_v0 = 1'b1; lt_k0 = K_FFT;
                if (f_ls[0])      begin {ln_q, ln_r, ln_s} = f_tw3[1]; lt_d0 = 2'd0; end
                else if (f_ls[1]) begin {ln_q, ln_r, ln_s} = f_tw3[2]; lt_d0 = 2'd1; end
                else              begin {ln_q, ln_r, ln_s} = f_tw3[3]; lt_d0 = 2'd2; end
                ln_ix = {1'b0, ln_r};
            end
            S_FD: if (fd_on) begin              // c_d (D(n-d) - D(n+1+d))
                lt_v0 = 1'b1; lt_k0 = K_FD; lt_d0 = fd_d; lt_l0 = (fd_d == 2'd3); lt_n0 = fd_n;
                ln_ix = 5'd9 + {3'b000, fd_d};
            end
            S_WIN: if (w_on) begin              // h0 Y(k), h1 [Y(k-1)+Y(k+1)], h2 [Y(k-2)+Y(k+2)]
                lt_v0 = 1'b1; lt_k0 = K_WIN; lt_d0 = w_d; lt_l0 = (w_d == wc - 2'd1); lt_n0 = w_k[6:0];
                ln_ix = w_base + {3'b000, w_d};
            end
            default: ;
        endcase
        ln_vr = (lt_v0 || LP == 0) ? pv_r : {(W+2){1'b0}};          // operand isolation of an idle lane
        ln_vi = (lt_v0 || LP == 0) ? pv_i : {(W+2){1'b0}};
    end

    // ------------------------------------------------------------------ memory port control
    wire       ld_acc = in_valid && (st == S_LOAD);
    assign     bk_re  = f_iss || m_iss || LP == 0;  // banks read only when a word is needed
    wire [5:0] ld_i   = in_first ? 6'd0 : lcnt;
    wire       p2_we  = (st == S_FFT) && pass2 && f3_v;

    integer bi;
    always @* begin
        for (bi = 0; bi < 4; bi = bi + 1) begin
            bk_we[bi] = 1'b0; bk_wa[bi] = 4'd0; bk_wd[bi] = {DW{1'b0}}; bk_ra[bi] = 4'd0;
        end
        if (ld_acc) begin                       // input commutator
            bk_we[bank_of(ld_i)] = 1'b1;
            bk_wa[bank_of(ld_i)] = addr_of(ld_i);
            bk_wd[bank_of(ld_i)] = {in_re, in_im};
        end else if (f_wv) begin                // CH-1, CH-2: four twiddled words
            for (bi = 0; bi < 4; bi = bi + 1) begin
                bk_we[bank_of(f_iz[bi])] = 1'b1;
                bk_wa[bank_of(f_iz[bi])] = addr_of(f_iz[bi]);
                bk_wd[bank_of(f_iz[bi])] = {z_r[bi], z_i[bi]};
            end
        end else if (p2_we) begin               // CH-3: four butterfly outputs
            for (bi = 0; bi < 4; bi = bi + 1) begin
                bk_we[bank_of(f_i3[bi])] = 1'b1;
                bk_wa[bank_of(f_i3[bi])] = addr_of(f_i3[bi]);
                bk_wd[bank_of(f_i3[bi])] = {y_r[bi], y_i[bi]};
            end
        end
        if (f_iss) begin                        // four operands, four banks
            bk_ra[bank_of(i0)] = addr_of(i0);
            bk_ra[bank_of(i1)] = addr_of(i1);
            bk_ra[bank_of(i2)] = addr_of(i2);
            bk_ra[bank_of(i3)] = addr_of(i3);
        end else if (m_iss) begin
            bk_ra[bank_of(m_pos)] = addr_of(m_pos);
        end
        m5_ra = m_k;
        db_ra = fd_ra;
        yb_ra = w_ra;
        ac_ra = wy_k3;                          // Save/Add read with the sum of squares
        m5_we = m_v2; m5_wa = m_k2; m5_wd = x2_2;
        db_we = m_v2; db_wa = m_k2; db_wd = {d_r, d_i};
        if (m_v2) begin
            yb_we = 1'b1; yb_wa = {m_k2, 1'b0}; yb_wd = {e_r, e_i};
        end else begin
            yb_we = fo_v; yb_wa = {fo_n, 1'b1}; yb_wd = {fo_r, fo_i};
        end
    end

    // ------------------------------------------------------------------ sequential logic
    integer j;
    always @(posedge clk) begin
        if (rst) begin
            st <= S_LOAD; pc <= 9'd0; pass <= 2'd0; lcnt <= 6'd0; has_prev <= 1'b0; seg <= 15'd0;
            out_valid <= 1'b0; out_bin <= 7'd0; out_psd <= {DW{1'b0}}; out_last <= 1'b0;
            f_bn <= 5'd0; f_sub <= 2'd0; f1_v <= 1'b0; f2_v <= 1'b0; f3_v <= 1'b0; f_ls <= 3'b000; f_wv <= 1'b0;
            m_v1 <= 1'b0; m_v2 <= 1'b0; ac_we <= 1'b0;
            lt_v1 <= 1'b0; lt_v2 <= 1'b0;
            fd_rv <= 1'b0; fd_d <= 2'd0; fd_n <= 7'd0; fo_v <= 1'b0;
            w_rv <= 1'b0; w_d <= 2'd0; w_k <= 8'd0; wy_v1 <= 1'b0; wy_v2 <= 1'b0; wy_v3 <= 1'b0; wy_v4 <= 1'b0;
        end else begin
            // ---------------------------------------------------------- phase control
            case (st)
                S_LOAD: if (ld_acc) begin
                    if (in_first) begin has_prev <= 1'b0; seg <= 15'd0; end
                    if (ld_i == 6'd63) begin
                        lcnt <= 6'd0; st <= S_FFT; pc <= 9'd0; pass <= 2'd0; f_bn <= 5'd0; f_sub <= 2'd0;
                    end else lcnt <= ld_i + 6'd1;
                end
                S_FFT: begin
                    if (f_iss) f_bn <= f_bn + 5'd1;
                    f_sub <= (f_sub == 2'd2) ? 2'd0 : f_sub + 2'd1;
                    if (pc == (pass2 ? 9'd18 : 9'd53)) begin
                        pc <= 9'd0; f_bn <= 5'd0; f_sub <= 2'd0;
                        if (pass2) st <= S_M1; else pass <= pass + 2'd1;
                    end else pc <= pc + 9'd1;
                end
                S_M1: if (pc == 9'd65) begin
                    pc <= 9'd0;
                    if (has_prev) begin st <= S_FD; fd_d <= 2'd0; fd_n <= 7'd0; end
                    else begin st <= S_LOAD; has_prev <= 1'b1; end
                end else pc <= pc + 9'd1;
                S_FD: begin
                    if (fd_on) begin
                        fd_d <= fd_d + 2'd1;
                        if (fd_d == 2'd3) fd_n <= fd_n + 7'd1;
                    end
                    if (pc == 9'd267) begin pc <= 9'd0; st <= S_WIN; w_d <= 2'd0; w_k <= 8'd0; end
                    else pc <= pc + 9'd1;
                end
                S_WIN: begin
                    if (w_on) begin
                        if (w_d == wc - 2'd1) begin w_d <= 2'd0; w_k <= w_k + 8'd1; end
                        else w_d <= w_d + 2'd1;
                    end
                    if (pc == win_len) begin
                        pc <= 9'd0; st <= S_LOAD;
                        seg <= seg_last ? 15'd0 : seg + 15'd1;
                    end else pc <= pc + 9'd1;
                end
                default: st <= S_LOAD;
            endcase

            // ---------------------------------------------------------- FFT pipeline
            f1_v <= f_iss;
            if (f_iss) begin
                f_rot1 <= bank_of(i0);
                f_i1[0] <= i0; f_i1[1] <= i1; f_i1[2] <= i2; f_i1[3] <= i3;
                f_tw1[1] <= twctl(expo(pass, f_t, 2'd1));
                f_tw1[2] <= twctl(expo(pass, f_t, 2'd2));
                f_tw1[3] <= twctl(expo(pass, f_t, 2'd3));
            end
            f2_v <= f1_v;
            if (f1_v) begin                                 // BF2-1 with safe scaling
                b_r[0] <= vnh(s02r); b_i[0] <= vnh(s02i);
                b_r[2] <= vnh(d02r); b_i[2] <= vnh(d02i);
                b_r[1] <= vnh(s13r); b_i[1] <= vnh(s13i);
                b_r[3] <= vnh(d13r); b_i[3] <= vnh(d13i);
                for (j = 0; j < 4; j = j + 1) f_i2[j] <= f_i1[j];
                for (j = 1; j < 4; j = j + 1) f_tw2[j] <= f_tw1[j];
            end
            f3_v <= f2_v;
            if (f2_v) begin                                 // -j, BF2-2 with safe scaling
                y_r[0] <= vnh(t01r); y_i[0] <= vnh(t01i);
                y_r[2] <= vnh(u01r); y_i[2] <= vnh(u01i);
                y_r[1] <= vnh(t23r); y_i[1] <= vnh(t23i);
                y_r[3] <= vnh(u23r); y_i[3] <= vnh(u23i);
                for (j = 0; j < 4; j = j + 1) f_i3[j] <= f_i2[j];
                for (j = 1; j < 4; j = j + 1) f_tw3[j] <= f_tw2[j];
            end
            // y1, y2, y3 enter the lane on three consecutive clocks (CH-1, CH-2)
            if (f2_v && !pass2) f_ls <= 3'b001;
            else                f_ls <= {f_ls[1:0], 1'b0};
            if (f_ls[2]) begin                              // y0 and the addresses wait for y3
                z_r[0] <= y_r[0]; z_i[0] <= y_i[0];
                for (j = 0; j < 4; j = j + 1) f_iz[j] <= f_i3[j];
            end
            f_wv <= 1'b0;
            if (lt_v2 && lt_k2 == K_FFT) begin              // twiddled word leaves the lane
                case (lt_d2)
                    2'd0:    begin z_r[1] <= sat_w(lr_r); z_i[1] <= sat_w(lr_i); end
                    2'd1:    begin z_r[2] <= sat_w(lr_r); z_i[2] <= sat_w(lr_i); end
                    default: begin z_r[3] <= sat_w(lr_r); z_i[3] <= sat_w(lr_i); f_wv <= 1'b1; end
                endcase
            end
            if (lt_v2) begin la_r <= ls_r; la_i <= ls_i; end

            // ---------------------------------------------------------- lane tags
            lt_v1 <= lt_v0; lt_k1 <= lt_k0; lt_d1 <= lt_d0; lt_l1 <= lt_l0; lt_n1 <= lt_n0;
            lt_v2 <= lt_v1; lt_k2 <= lt_k1; lt_d2 <= lt_d1; lt_l2 <= lt_l1; lt_n2 <= lt_n1;

            // ---------------------------------------------------------- M1: E, D, M_5
            m_v1 <= m_iss; m_k1 <= m_k; m_b1 <= bank_of(m_pos);
            m_v2 <= m_v1;  m_k2 <= m_k1;
            e_r <= vnh(me_r); e_i <= vnh(me_i);
            d_r <= vnh(md_r); d_i <= vnh(md_i);
            x2_2 <= x2w;

            // ---------------------------------------------------------- FD filter
            fd_rv <= fd_rd;
            if (fd_rv) begin
                for (j = 0; j < 7; j = j + 1) begin sr_r[j] <= sr_r[j+1]; sr_i[j] <= sr_i[j+1]; end
                sr_r[7] <= db_rd[DW-1:W]; sr_i[7] <= db_rd[W-1:0];
            end
            fo_v <= 1'b0;
            if (lt_v2 && lt_k2 == K_FD && lt_l2) begin      // O(n) = -j u = (u.im, -u.re)
                fo_v <= 1'b1; fo_n <= lt_n2[5:0];
                fo_r <= sat_w(lr_i); fo_i <= sat_w(-lr_r);
            end

            // ---------------------------------------------------------- window, square, Save/Add
            w_rv <= w_rd;
            if (w_rv) begin
                for (j = 0; j < 4; j = j + 1) begin wr_r[j] <= wr_r[j+1]; wr_i[j] <= wr_i[j+1]; end
                wr_r[4] <= yb_rd[DW-1:W]; wr_i[4] <= yb_rd[W-1:0];
            end
            wy_v1 <= 1'b0;
            if (lt_v2 && lt_k2 == K_WIN && lt_l2) begin     // windowed bin Yw(k)
                wy_v1 <= 1'b1; wy_k1 <= lt_n2;
                yw_r <= sat_w(lr_r); yw_i <= sat_w(lr_i);
            end
            wy_v2 <= wy_v1; wy_k2 <= wy_k1;                 // square of the real part ready
            if (wy_v1) sq_r <= sq_out;
            wy_v3 <= wy_v2; wy_k3 <= wy_k2;                 // square of the imaginary part ready
            if (wy_v2) sq_i <= sq_out;
            wy_v4 <= wy_v3; wy_k4 <= wy_k3;                 // Q = round(P / K); Save/Add read issued
            q_term <= p_rnd[2*W-1:0];
            ac_we <= wy_v4; ac_wa <= wy_k4; ac_wd <= s_new; // Save/Add write
            out_valid <= wy_v4 && seg_last;
            out_last  <= wy_v4 && seg_last && (wy_k4 == 7'd127);
            if (wy_v4 && seg_last) begin out_bin <= wy_k4; out_psd <= s_new; end
        end
    end
endmodule

/* verilator lint_on BLKSEQ */
/* verilator lint_on WIDTHEXPAND */
`default_nettype wire
