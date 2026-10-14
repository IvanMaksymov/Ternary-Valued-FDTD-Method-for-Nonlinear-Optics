// ====================================================================
// tb_top_fdtd1d.v -- the SERIAL FRAMING, decoded the way the host does.
//
// The solver can be perfect and the capture still worthless: if the
// stream carries two frames per step, or every other step, it still
// decodes, still looks like a field, and the only symptom is a
// frequency axis wrong by an integer factor.  That is not a theoretical
// risk -- in the 2D project the sender returned to T_IDLE while
// probe_valid was still asserted and transmitted every step exactly
// twice, which halved the apparent sample rate and was invisible in
// every plot.
//
// So this testbench asserts the two things the spectrum silently depends
// on: ONE frame per completed step, and a step byte that advances by
// exactly one.  It runs in DIAGNOSTIC mode ('D'), where the payload is
// the source sample, because in field mode the probe is still zero this
// early and an all-zero payload would hide a stuck byte mux.
//
// It also checks the 24-bit payload sign-extends, by requiring that a
// negative source sample appears with 0xff in its top byte.  A design
// that drops the high half of the payload produces a field that never
// goes negative and a state that only climbs -- which looks exactly like
// the instability this scheme is often accused of.
// ====================================================================

`timescale 1ns/1ps
`include "build/sim/params.vh"

module tb_top_fdtd1d;

    // 27 MHz, and a baud rate scaled up so the test finishes: the frame
    // timing relative to the core is what matters, not the absolute
    // rate.  With BAUD = 2.7 Mbaud a 6-byte frame is 22 us.
    localparam integer BAUD = 2_700_000;
    localparam integer BIT_CYCLES = 27_000_000 / BAUD;

    reg clk = 1'b0;
    always #18.5 clk = ~clk;              // ~27 MHz

    reg  rxd = 1'b1;
    wire txd, led0, led1;

    top_fdtd1d #(
        .NX(`FDTD_NX), .XI(`FDTD_XI),
        .M_LOG(`FDTD_M_LOG), .MC_LOG(`FDTD_MC_LOG), .W(`FDTD_W),
        .NL_BITS(`FDTD_NL_BITS), .LUT_LOG(`FDTD_LUT_LOG),
        .PRESCALE_LOG(`FDTD_PRESCALE_LOG), .SPP_LOG(`FDTD_SPP_LOG),
        .ENV_SHIFT0(`FDTD_ENV_SHIFT0), .SRC_X(`FDTD_SRC_X),
        .PROBE_D(`FDTD_PROBE_D), .PROBE_V(`FDTD_PROBE_V),
        .BAUD(BAUD)
    ) dut (
        .clk(clk), .uart_rxd(rxd), .uart_txd(txd),
        .led0(led0), .led1(led1)
    );

    // ---------------- send a command byte ----------------
    task send_byte(input [7:0] b);
        integer i;
        begin
            rxd = 1'b0;                                  // start
            repeat (BIT_CYCLES) @(posedge clk);
            for (i = 0; i < 8; i = i + 1) begin
                rxd = b[i];
                repeat (BIT_CYCLES) @(posedge clk);
            end
            rxd = 1'b1;                                  // stop
            repeat (2*BIT_CYCLES) @(posedge clk);
        end
    endtask

    // ---------------- receive a byte ----------------
    // The byte lands in rx_byte rather than in a task output argument.
    // Passing an array element (f[i]) as a task output is accepted by
    // some tools and not others, and there is no reason to depend on it.
    reg [7:0] rx_byte;

    task recv_byte;
        integer i;
        begin
            @(negedge txd);                              // start bit
            repeat (BIT_CYCLES + BIT_CYCLES/2) @(posedge clk);
            for (i = 0; i < 8; i = i + 1) begin
                rx_byte[i] = txd;
                repeat (BIT_CYCLES) @(posedge clk);
            end
        end
    endtask

    integer NFRAME = 200;
    integer nf = 0, nbad_sync = 0, nbad_step = 0, nneg = 0, nnz = 0;
    integer prev_step = -1;
    reg [7:0] f [0:5];
    integer i;
    integer st;

    initial begin
        repeat (200) @(posedge clk);
        send_byte(8'h52);                 // 'R' reset
        send_byte(8'h44);                 // 'D' diagnostic: payload = source
        send_byte(8'h47);                 // 'G' run

        while (nf < NFRAME) begin
            recv_byte;  f[0] = rx_byte;
            if (f[0] !== 8'hA5) begin
                nbad_sync = nbad_sync + 1;
                if (nbad_sync <= 5)
                    $display("frame %0d: sync byte is %02x, not a5", nf, f[0]);
            end else begin
                for (i = 1; i < 6; i = i + 1) begin
                    recv_byte;  f[i] = rx_byte;
                end

                st = $signed({f[2], f[3], f[4]});
                if (st != 0)  nnz  = nnz + 1;
                if (f[2] === 8'hff) nneg = nneg + 1;

                if (prev_step >= 0) begin
                    if (((f[5] - prev_step) & 8'hff) !== 8'd1) begin
                        nbad_step = nbad_step + 1;
                        if (nbad_step <= 5) begin
                            if (((f[5] - prev_step) & 8'hff) == 8'd0)
                                $display("frame %0d: step byte %0d repeated -- DUPLICATE frame",
                                         nf, f[5]);
                            else
                                $display("frame %0d: step byte %0d after %0d -- DROPPED frames",
                                         nf, f[5], prev_step);
                        end
                    end
                end
                prev_step = f[5];
                nf = nf + 1;
            end
        end

        $display("--------------------------------------------------");
        $display("frames decoded          %0d", nf);
        $display("bad sync bytes          %0d", nbad_sync);
        $display("step-byte discontinuity %0d", nbad_step);
        $display("non-zero payloads       %0d", nnz);
        $display("payloads with 0xff top  %0d", nneg);
        if (nbad_sync == 0 && nbad_step == 0 && nnz > nf/2 && nneg > 0)
            $display("PASS: one frame per step, contiguous, 24-bit payload sign-extends");
        else if (nnz <= nf/2)
            $display("FAIL: payload is mostly zero -- the byte mux or the source ROM is stuck, and a zero payload would hide a framing fault too");
        else if (nneg == 0)
            $display("FAIL: no payload ever had 0xff in its top byte, so the high half of the 24-bit field is not reaching the wire");
        else
            $display("FAIL: framing is not one contiguous frame per step");
        $display("--------------------------------------------------");
        $finish;
    end

    initial begin
        #500_000_000;
        $display("FAIL: timeout after %0d frames", nf);
        $finish;
    end

endmodule
