// ====================================================================
// top_fdtd1d_hw.v -- synthesis top level.
//
// Its only job is to pull in build/params.vh, which the C golden model
// wrote, and hand those numbers to top_fdtd1d.  The hardware and the
// reference therefore cannot disagree about the grid, the interface
// position, M, MC, the source period or the probe cells: there is
// exactly one place those values are decided, and it is the same place
// that generated the ROM contents and the vectors the design is checked
// against.
//
// In the 2D project, five of the seven bugs that cost real time were a
// number written down in two places which then drifted.
// ====================================================================

`include "build/params.vh"

module top_fdtd1d_hw (
    input  wire clk,       // 27 MHz onboard oscillator, pin 4
    input  wire uart_rxd,  // pin 70
    output wire uart_txd,  // pin 69
    output wire led0,      // pin 15
    output wire led1       // pin 16
);
    top_fdtd1d #(
        .NX(`FDTD_NX), .XI(`FDTD_XI),
        .M_LOG(`FDTD_M_LOG), .MC_LOG(`FDTD_MC_LOG), .W(`FDTD_W),
        .NL_BITS(`FDTD_NL_BITS), .LUT_LOG(`FDTD_LUT_LOG),
        .PRESCALE_LOG(`FDTD_PRESCALE_LOG), .SPP_LOG(`FDTD_SPP_LOG),
        .ENV_SHIFT0(`FDTD_ENV_SHIFT0),
        .SRC_X(`FDTD_SRC_X),
        .PROBE_D(`FDTD_PROBE_D), .PROBE_V(`FDTD_PROBE_V)
    ) u_top (
        .clk(clk), .uart_rxd(uart_rxd), .uart_txd(uart_txd),
        .led0(led0), .led1(led1)
    );
endmodule
