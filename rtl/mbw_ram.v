// ============================================================================
// mbw_ram -- simple dual-port memory: one write port, one synchronous read port.
// Read-first: a read of the address being written returns the old word (the
// schedule of mbw_top never reads and writes one address in the same clock).
// The read register loads only when re = 1, so the output does not toggle on
// clocks that do not need a word (dynamic power).
// Maps to distributed RAM (LUTRAM) or block RAM on 7-series FPGAs.
// ============================================================================
`timescale 1ns / 1ps
`default_nettype none

module mbw_ram #(
    parameter AW = 4,           // address bits (depth 2^AW)
    parameter DW = 32           // word width
) (
    input  wire          clk,
    input  wire          we,
    input  wire [AW-1:0] waddr,
    input  wire [DW-1:0] wdata,
    input  wire          re,
    input  wire [AW-1:0] raddr,
    output reg  [DW-1:0] rdata
);
    reg [DW-1:0] mem [0:(1 << AW) - 1];

    integer i;
    initial begin
        for (i = 0; i < (1 << AW); i = i + 1) mem[i] = {DW{1'b0}};
        rdata = {DW{1'b0}};
    end

    always @(posedge clk) begin
        if (we) mem[waddr] <= wdata;
        if (re) rdata <= mem[raddr];
    end
endmodule

`default_nettype wire
