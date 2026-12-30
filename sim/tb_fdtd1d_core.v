// ====================================================================
// tb_fdtd1d_core.v -- the whole solver against the C reference,
// step by step, BIT-EXACT.  No tolerance: any difference in any symbol
// or any state word at any step is a failure.
//
// This runs the SIMULATION configuration (build/sim/params.vh), which is
// a 64-cell grid at S = 1/16, not the 512-cell hardware grid.  The
// reason is arithmetic: at the hardware parameters the wave needs
// (384-32)/S = 90,112 steps to reach the probe and each step is about
// 6,700 cycles, so the first interesting sample arrives 600 million
// simulated cycles in.  The small configuration crosses the same
// distance in a few thousand steps while exercising every path that is
// new in 1D -- the coefficient ROM, the Kerr index, the 5-way select,
// both Mur walls and the prescaled source counter -- and the two
// configurations differ only in the generated parameter file.
//
// WHAT THIS CATCHES THAT NOTHING ELSE DOES.  The BRAM read latency is
// two cycles and every sweep is written out state by state around it.
// An off-by-one there reads a stale neighbour, and the solver still
// produces a perfectly plausible travelling wave with a slightly wrong
// speed.  Nothing in the spectrum looks wrong.  Only a step-by-step
// comparison against an independent implementation finds it.
// ====================================================================

`timescale 1ns/1ps
// -DFDTD_FIXED checks the conventional fixed-point variant instead, against
// the reference built with -DFIXED_BASELINE -DFIXED_DUMP (make sim-core-fixed).
`ifdef FDTD_FIXED
`include "build/simfix/params.vh"
`define TB_DUMP "build/simfix/golden_dump.txt"
`else
`include "build/sim/params.vh"
`define TB_DUMP "build/sim/golden_dump.txt"
`endif

module tb_fdtd1d_core;

    localparam integer NSTEP_CHECK = `FDTD_NSTEP;

    reg clk = 1'b0;
    always #5 clk = ~clk;              // 100 MHz, simulation only

    reg rst = 1'b1;
    reg run = 1'b0;
    reg ack = 1'b0;

    wire signed [1:0]  probe_sym;
    wire signed [23:0] probe_state;
    wire               probe_valid;
    wire [31:0]        step_count, sat_count, wind_count;
    wire               idle;

    fdtd1d_core #(
        .NX(`FDTD_NX), .XI(`FDTD_XI),
        .M_LOG(`FDTD_M_LOG), .MC_LOG(`FDTD_MC_LOG), .W(`FDTD_W),
        .NL_BITS(`FDTD_NL_BITS), .LUT_LOG(`FDTD_LUT_LOG),
        .PRESCALE_LOG(`FDTD_PRESCALE_LOG), .SPP_LOG(`FDTD_SPP_LOG),
        .ENV_SHIFT0(`FDTD_ENV_SHIFT0), .SRC_X(`FDTD_SRC_X),
        .PROBE_D(`FDTD_PROBE_D), .PROBE_V(`FDTD_PROBE_V)
    ) dut (
        .clk(clk), .rst(rst), .run(run),
        .diag_src(1'b0), .probe_vac(1'b0),
        .probe_sym(probe_sym), .probe_state(probe_state),
        .probe_valid(probe_valid), .probe_ack(ack),
        .step_count(step_count), .sat_count(sat_count),
        .wind_count(wind_count), .idle(idle)
    );

    // ----------------------------------------------------------------
    // the reference record: one line per step, written by
    // golden/fdtd1d_golden.c as
    //     step  src  sE[PROBE_D]  aE[PROBE_D]  sH[PROBE_D]  aH[PROBE_D]
    // ----------------------------------------------------------------
    integer fd, rc;
    integer g_step, g_src, g_se, g_ae, g_sh, g_ah;

    integer nchk      = 0;
    integer nbad_sym  = 0;
    integer nbad_st   = 0;
    integer first_bad = -1;
    integer nnz       = 0;          // non-zero probe samples seen

    initial begin
        fd = $fopen(`TB_DUMP, "r");
        if (fd == 0) begin
            $display("FAIL: cannot open %s", `TB_DUMP);
            $finish;
        end

        repeat (4) @(posedge clk);
        rst <= 1'b0;
        @(posedge clk);
        // the core clears every array first; wait for it
        wait (idle);
        run <= 1'b1;

        while (nchk < NSTEP_CHECK) begin
            @(posedge clk);
            if (probe_valid && !ack) begin
                rc = $fscanf(fd, "%d %d %d %d %d %d\n",
                             g_step, g_src, g_se, g_ae, g_sh, g_ah);
                if (rc != 6) begin
                    $display("reference record ended after %0d steps", nchk);
                    nchk = NSTEP_CHECK;
                end else begin
                    if (g_step != nchk) begin
                        $display("FAIL: reference step %0d but checking %0d -- the record is not contiguous",
                                 g_step, nchk);
                        $finish;
                    end
                    if ($signed(probe_sym) !== g_se) begin
                        nbad_sym = nbad_sym + 1;
                        if (first_bad < 0) first_bad = nchk;
                        if (nbad_sym <= 10)
                            $display("step %0d: symbol rtl %0d ref %0d",
                                     nchk, probe_sym, g_se);
                    end
                    if ($signed(probe_state) !== g_ae) begin
                        nbad_st = nbad_st + 1;
                        if (first_bad < 0) first_bad = nchk;
                        if (nbad_st <= 10)
                            $display("step %0d: state  rtl %0d ref %0d  (diff %0d)",
                                     nchk, $signed(probe_state), g_ae,
                                     $signed(probe_state) - g_ae);
                    end
                    if (g_ae != 0) nnz = nnz + 1;
                    nchk = nchk + 1;
                end
                ack <= 1'b1;
                @(posedge clk);
                ack <= 1'b0;
            end
        end

        $display("--------------------------------------------------");
        $display("steps compared        %0d", nchk);
        $display("non-zero reference    %0d", nnz);
        $display("symbol mismatches     %0d", nbad_sym);
        $display("state  mismatches     %0d", nbad_st);
        $display("encoder saturations   %0d", sat_count);
        $display("anti-windup events    %0d", wind_count);
        if (nnz < nchk/4) begin
            $display("FAIL: only %0d of %0d reference samples are non-zero; the wave never reached the probe, so this run compares zeros against zeros and proves nothing.",
                     nnz, nchk);
        end else if (nbad_sym == 0 && nbad_st == 0) begin
            $display("PASS: bit-exact over %0d steps", nchk);
        end else begin
            $display("FAIL: first mismatch at step %0d", first_bad);
        end
        $display("--------------------------------------------------");
        $fclose(fd);
        $finish;
    end

    // a stuck FSM must not hang the regression
    initial begin
        #2_000_000_000;
        $display("FAIL: timeout at step %0d of %0d", nchk, NSTEP_CHECK);
        $finish;
    end

endmodule
