// ====================================================================
// top_fdtd1d.v -- 1D ternary FDTD core + UART, Tang Nano 20K.
//
// Everything runs in the single 27 MHz oscillator domain.  No PLL, no
// clock-domain crossing, because there is no video path in this target;
// that removes a whole class of bugs from bring-up.
//
// Host -> FPGA, one command byte:
//     'R' 0x52  reset the core (clears every array and the step count)
//     'G' 0x47  run: step continuously, one frame per step
//     'S' 0x53  stop after the current step
//     'D' 0x44  diagnostic: report the SOURCE sample in place of the
//               probe state.  The captured column should then be a sine
//               of amplitude SRC repeating every 2^SPP_LOG steps.  If it
//               is constant or zero the source ROM did not initialise
//               and nothing downstream means anything.
//     'F' 0x46  back to reporting the field
//     'V' 0x56  probe the VACUUM cell (PROBE_V)
//     'E' 0x45  probe the DIELECTRIC cell (PROBE_D) -- the default,
//               and the one the third-harmonic measurement uses
//
// FPGA -> host, one 6-BYTE frame per completed step:
//     [0] 0xA5          sync marker
//     [1] symbol        int8, one of -1, 0, +1
//     [2] state[23:16]  int24 big-endian: the state accumulator a
//     [3] state[15:8]     field value = a * A / M
//     [4] state[7:0]
//     [5] step[7:0]     step_count[7:0], +1 every frame
//
// WHY 24 BITS OF STATE AND NOT 16.  The 2D core's |a| stayed under
// 2^15, so a 16-bit field was exact.  Here max|a| = 88064, measured
// over 800,000 steps by the golden model, which needs 18.  Truncating
// would end the bit-exactness claim -- the whole point of the exercise --
// so the frame carries the full word and costs one more byte.
//
// The step byte is not decoration.  A decimated or duplicated stream
// still decodes, still looks like a field, and shows up only as a
// frequency axis wrong by an integer factor.  The host checks that this
// byte advances by exactly one per frame.
//
// One frame per step, not one per timer tick: the core stalls until the
// frame has gone out.  At 115200 baud a 6-byte frame costs
// 6*10/115200 = 521 us, and one step of the 512-cell grid takes about
// 6700 cycles = 248 us at 27 MHz, so the link is the bottleneck and the
// stall in the core is what keeps the stream in step.  A full 800,000
// step run therefore takes about 7 minutes.
// ====================================================================

module top_fdtd1d #(
    parameter integer NX       = 512,
    parameter integer XI       = 256,
    parameter integer M_LOG    = 18,
    parameter integer MC_LOG   = 10,
    parameter integer W        = 21,
    parameter integer NL_BITS  = 6,
    parameter integer LUT_LOG  = 10,
    parameter integer PRESCALE_LOG = 4,
    parameter integer SPP_LOG  = 14,
    parameter integer ENV_SHIFT0 = 8,
    parameter integer SRC_X    = 32,
    parameter integer PROBE_D  = 384,
    parameter integer PROBE_V  = 128,
    parameter integer BAUD     = 115200
) (
    input  wire clk,       // 27 MHz onboard oscillator, pin 4
    input  wire uart_rxd,  // pin 70, from host
    output wire uart_txd,  // pin 69, to host
    output wire led0,      // pin 15, heartbeat
    output wire led1       // pin 16, blinks while frames leave the chip
);
    // ----------------------------------------------------------------
    // UART
    // ----------------------------------------------------------------
    wire [7:0] rx_data;
    wire       rx_valid;
    reg  [7:0] tx_data;
    reg        tx_start;
    wire       tx_busy;

    uart_rx #(.CLK_FREQ(27_000_000), .BAUD_RATE(BAUD)) u_rx (
        .clk(clk), .rst_n(1'b1), .rx(uart_rxd),
        .data(rx_data), .valid(rx_valid)
    );

    uart_tx #(.CLK_FREQ(27_000_000), .BAUD_RATE(BAUD)) u_tx (
        .clk(clk), .rst_n(1'b1),
        .data(tx_data), .start(tx_start),
        .tx(uart_txd), .busy(tx_busy)
    );

    // ----------------------------------------------------------------
    // command decode
    // ----------------------------------------------------------------
    reg core_rst  = 1'b1;
    reg core_run  = 1'b0;
    reg core_diag = 1'b0;
    reg core_pvac = 1'b0;

    always @(posedge clk) begin
        core_rst <= 1'b0;                  // one-shot: pulses for a cycle
        if (rx_valid) begin
            case (rx_data)
                8'h52: begin core_rst <= 1'b1; core_run <= 1'b0; end // 'R'
                8'h47: core_run  <= 1'b1;                            // 'G'
                8'h53: core_run  <= 1'b0;                            // 'S'
                8'h44: core_diag <= 1'b1;                            // 'D'
                8'h46: core_diag <= 1'b0;                            // 'F'
                8'h56: core_pvac <= 1'b1;                            // 'V'
                8'h45: core_pvac <= 1'b0;                            // 'E'
                default: ;
            endcase
        end
    end

    // ----------------------------------------------------------------
    // the solver
    // ----------------------------------------------------------------
    wire signed [1:0]  probe_sym;
    wire signed [23:0] probe_state;
    wire               probe_valid;
    reg                probe_ack;
    wire [31:0]        core_step;
    wire               core_idle;

    fdtd1d_core #(
        .NX(NX), .XI(XI), .M_LOG(M_LOG), .MC_LOG(MC_LOG), .W(W),
        .NL_BITS(NL_BITS), .LUT_LOG(LUT_LOG),
        .PRESCALE_LOG(PRESCALE_LOG), .SPP_LOG(SPP_LOG),
        .ENV_SHIFT0(ENV_SHIFT0), .SRC_X(SRC_X),
        .PROBE_D(PROBE_D), .PROBE_V(PROBE_V)
    ) u_core (
        .clk(clk), .rst(core_rst), .run(core_run),
        .diag_src(core_diag), .probe_vac(core_pvac),
        .probe_sym(probe_sym), .probe_state(probe_state),
        .probe_valid(probe_valid), .probe_ack(probe_ack),
        .step_count(core_step), .sat_count(), .wind_count(),
        .idle(core_idle)
    );

    // ----------------------------------------------------------------
    // frame sender: six bytes, then acknowledge the sample.
    //
    // This machine has an EXPLICIT RESET and a DEFAULT branch, and both
    // are load-bearing.  tstate is three bits wide with five states, so
    // three encodings are unreachable.  A Verilog initial value covers
    // them in simulation exactly, so no testbench can ever exercise
    // them -- but on the FPGA, if the register comes up outside its
    // initialised value the case matches nothing, the sender stops for
    // ever, probe_ack is never asserted and the core stalls after one
    // step.  The symptom is total silence on the wire with the
    // heartbeat LED still blinking: indistinguishable from a dead
    // design, and it cost a day in the 2D project.
    // ----------------------------------------------------------------
    localparam [2:0] T_IDLE = 3'd0, T_LOAD = 3'd1, T_WAIT = 3'd2,
                     T_DONE = 3'd3, T_ACK  = 3'd4;

    reg [2:0] tstate = T_IDLE;
    reg [2:0] bidx   = 3'd0;
    reg signed [1:0]  sym_l;
    reg signed [23:0] state_l;
    reg [7:0]         step_l;

    always @(*) begin
        case (bidx)
            3'd0: tx_data = 8'hA5;
            3'd1: tx_data = {{6{sym_l[1]}}, sym_l};   // int8 -1/0/+1
            3'd2: tx_data = state_l[23:16];
            3'd3: tx_data = state_l[15:8];
            3'd4: tx_data = state_l[7:0];
            default: tx_data = step_l;
        endcase
    end

    always @(posedge clk) begin
        if (core_rst) begin
            tstate    <= T_IDLE;
            bidx      <= 3'd0;
            tx_start  <= 1'b0;
            probe_ack <= 1'b0;
        end else begin
        tx_start  <= 1'b0;
        probe_ack <= 1'b0;

        case (tstate)
            T_IDLE: begin
                if (probe_valid) begin
                    sym_l   <= probe_sym;
                    state_l <= probe_state;
                    step_l  <= core_step[7:0];
                    bidx    <= 3'd0;
                    tstate  <= T_LOAD;
                end
            end

            T_LOAD: begin
                if (!tx_busy && !tx_start) begin
                    tx_start <= 1'b1;
                    tstate   <= T_WAIT;
                end
            end

            // Wait for busy to RISE, then FALL.  Testing only !busy here
            // would race: uart_tx raises busy one cycle after start, so
            // a bare !busy check reads the stale value and skips a byte.
            T_WAIT: if (tx_busy) tstate <= T_DONE;

            T_DONE: begin
                if (!tx_busy) begin
                    if (bidx == 3'd5) begin
                        probe_ack <= 1'b1;
                        tstate    <= T_ACK;
                    end else begin
                        bidx   <= bidx + 3'd1;
                        tstate <= T_LOAD;
                    end
                end
            end

            // Hold until the core has withdrawn probe_valid.  Going
            // straight back to T_IDLE re-triggers on the SAME sample,
            // because the core does not clear probe_valid until the
            // cycle after it sees probe_ack -- which transmits every
            // step exactly twice and halves the apparent sample rate.
            T_ACK: if (!probe_valid) tstate <= T_IDLE;

            // unreachable in simulation, reachable at power-up
            default: begin
                bidx   <= 3'd0;
                tstate <= T_IDLE;
            end
        endcase
        end
    end

    // ----------------------------------------------------------------
    // LEDs (active low on this board)
    // ----------------------------------------------------------------
    localparam integer HALF_PERIOD = 13_499_999;   // 0.5 s at 27 MHz
    reg [23:0] hb_cnt = 24'd0;
    reg        hb     = 1'b0;

    always @(posedge clk) begin
        if (hb_cnt == HALF_PERIOD) begin hb_cnt <= 24'd0; hb <= ~hb; end
        else                             hb_cnt <= hb_cnt + 24'd1;
    end

    // led1 blinks once per 256 transmitted frames, about 6 Hz while the
    // solver runs.  A steady led0 with a dark led1 means the core or the
    // sender has stalled, and it says so with no host, no serial port
    // and no Octave in the loop.
    reg [8:0] frame_cnt = 9'd0;
    always @(posedge clk)
        if (core_rst)       frame_cnt <= 9'd0;
        else if (probe_ack) frame_cnt <= frame_cnt + 9'd1;

    assign led0 = ~hb;
    assign led1 = ~frame_cnt[8];

endmodule
