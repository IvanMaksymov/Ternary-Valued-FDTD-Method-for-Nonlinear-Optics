// ====================================================================
// fdtd1d_core.v -- 1D ternary FDTD core: nonlinear half space with
// absorbing boundaries, no multipliers anywhere.
//
// THE POINT OF THIS MODULE.  The state accumulator and the quantiser
// are SEPARATE.  Each cell holds a signed integer state `a` standing
// for the field a*A/M, and that state is never drained: it accumulates
// the discrete curl of its neighbours' SYMBOLS for all time, exactly as
// the Yee update accumulates the curl of the neighbouring fields.  What
// a cell publishes is a two-bit symbol in {-1,0,+1} produced from its
// state by a noise-shaped encoder carrying its own registers e1, e2.
// Subtracting the quantiser threshold back out of the accumulator -- the
// obvious construction -- removes the time integration and supports no
// propagating wave.  It is not this algorithm.
//
// Fixed point:
//     symbol s in {-1,0,+1}  stands for the field value  s*A
//     state  a (signed W)    stands for the field value  a*A/M
//     C = MC/eps_eff         read from a ROM, see below
//
// Per step:
//     aH[i] += MC * (sE[i+1] - sE[i])                     mu = 1
//     aE[i] += C(mat[i], |aE[i]|) * (sH[i] - sH[i-1])      + source
//     aE[0]    = aE1_prev  + murL*(aE[1]    - aE0_prev)    Mur-1
//     aE[N-1]  = aEn1_prev + murR*(aE[N-2]  - aEn_prev)
// each followed by s = tern_encode(a, e1, e2).
//
// --------------------------------------------------------------------
// FOUR PLACES A MULTIPLIER WOULD NORMALLY APPEAR, AND WHAT IS HERE
// INSTEAD.  This design exists to demonstrate the absence of
// multipliers, so none of it is left implicit; synthesis runs with
// `yosys -nodsp` so a multiplier creeping back in is a build failure
// rather than a silent regression.
//
//  1. MC * (symbol difference).  MC is a power of two and the
//     difference of two ternary symbols lies in [-2,+2], so this is a
//     constant left shift of a three-valued quantity.
//
//  2. C * (symbol difference), with C = MC/eps not a power of two.
//     The difference still lies in [-2,+2], so the product is a 5-way
//     select among {-2C, -C, 0, +C, +2C} -- function cmul below -- and
//     2C is one left shift.  A multiplexer, not a multiply.
//
//  3. The Kerr nonlinearity, eps_eff = eps_r (1 + beta (E/A)^2).
//     Squaring the state is a real multiply, so C is read from a
//     2 x 2^NL_BITS ROM addressed by {material, top NL_BITS of |a|}.
//     The material is a property of the ADDRESS, x >= XI, so it costs
//     no memory and there is one datapath for vacuum and dielectric
//     alike.
//
//  4. The Mur boundary coefficients.  (S-1)/(S+1) is irrational in
//     binary, and the right-hand wall sits inside the dielectric where
//     the matched coefficient carries a factor 4/3.  The golden model
//     expands both into canonical signed-digit sums of power-of-two
//     terms and EMITS THEM as the macros `FDTD_MUR_L and `FDTD_MUR_R
//     in build/params.vh.  What is evaluated here is a shift-add chain
//     whose shift amounts the reference program chose, so the two
//     cannot disagree.
//
// --------------------------------------------------------------------
// THE FIXED-POINT BASELINE (`define FDTD_FIXED, `make fixed-compare`).
// The same FSM, memories, ROMs, source and Mur walls, but the
// conventional arithmetic: cells exchange their full W-bit state words
// instead of two-bit symbols, there is no encoder, and the E update is
// a genuine product of two run-time operands,
//     aH[i] += srs(aE[i+1] - aE[i], M_LOG-MC_LOG)
//     aE[i] += srs(C(|aE[i]|) * (aH[i] - aH[i-1]), M_LOG)
// It exists so that the ternary datapath can be compared with the
// design it replaces, on the same device and in the same tools, and it
// is checked bit for bit against golden/fdtd1d_golden.c built with
// -DFIXED_BASELINE -DFIXED_DUMP (`make sim-core-fixed`).
// --------------------------------------------------------------------
// WHY THE ADDRESS ARITHMETIC IS WRITTEN THE WAY IT IS.  NX must be a
// power of two so that nothing in the address path needs a multiply.
// The sweeps keep i <= NX-2 (H) and 1 <= i <= NX-2 (E), so the i+1 and
// i-1 forms never leave the array.
//
// BRAM READ LATENCY IS TWO CYCLES: an address registered in cycle n
// gives data in cycle n+2.  Every sweep below is written out state by
// state for that reason.  An off-by-one here reads a stale neighbour
// and the solver still produces an entirely plausible wave, which is
// why golden/fsm_check.py replays this machine cycle by cycle.
// ====================================================================

// The boundary macros and `SRS live in the generated parameter file.
// Guarding the include makes this module safe to compile in any order:
// a testbench or the synthesis top may have included it already, and
// redefining the macros would warn in iverilog and differ in yosys.
`ifndef FDTD_NX
`include "build/params.vh"
`endif

module fdtd1d_core #(
    parameter integer NX       = 512,
    parameter integer XI       = 256,  // first cell of the dielectric
    parameter integer M_LOG    = 18,
    parameter integer MC_LOG   = 10,
    parameter integer W        = 21,   // state / error word, signed
    parameter integer NL_BITS  = 6,
    parameter integer LUT_LOG  = 10,
    parameter integer PRESCALE_LOG = 4,
    parameter integer SPP_LOG  = 14,   // log2(steps per source period)
    parameter integer ENV_SHIFT0  = 8,
    parameter integer SRC_X    = 32,
    parameter integer PROBE_D  = 384,
    parameter integer PROBE_V  = 128
) (
    input  wire               clk,
    input  wire               rst,        // synchronous, active high

    input  wire               run,        // level: high = keep stepping
    input  wire               diag_src,   // 1 = report the source sample
    input  wire               probe_vac,  // 1 = probe PROBE_V, 0 = PROBE_D

    output reg  signed [1:0]  probe_sym,
    output reg  signed [23:0] probe_state,
    output reg                probe_valid,
    input  wire               probe_ack,

    output wire [31:0]        step_count,
    output wire [31:0]        sat_count,
    output wire [31:0]        wind_count,
    output wire               idle
);
    localparam integer AW    = $clog2(NX);
    localparam integer NL_N  = (1 << NL_BITS);
    localparam integer LUT_N = (1 << LUT_LOG);
    localparam integer CW    = 16;          // ROM coefficient word
    localparam integer WB    = W + 3;       // boundary arithmetic headroom

    // WIDTH CONSTRAINTS, which the sign-extensions below depend on and
    // which a replication count of zero would make a syntax error
    // rather than a wrong answer:
    //     W >= M_LOG + 3   the encoder's anti-windup bound is +/-2M
    //     16 <  W  <  24   the source adds into a W-bit word, and the
    //                      24-bit frame payload sign-extends from one
    // With W = M_LOG + 3 these hold for 14 <= M_LOG <= 20.  The golden
    // model checks them before it writes build/params.vh, so a bad
    // combination is caught there rather than here.

    // ----------------------------------------------------------------
    // field memories.  Eight arrays: two symbol planes and, for each of
    // E and H, the state and the encoder's two error registers.
    // ----------------------------------------------------------------
    (* ram_style = "block" *) reg signed [1:0]   sE_mem  [0:NX-1];
    (* ram_style = "block" *) reg signed [1:0]   sH_mem  [0:NX-1];
    (* ram_style = "block" *) reg signed [W-1:0] aE_mem  [0:NX-1];
    (* ram_style = "block" *) reg signed [W-1:0] aH_mem  [0:NX-1];
    (* ram_style = "block" *) reg signed [W-1:0] e1E_mem [0:NX-1];
    (* ram_style = "block" *) reg signed [W-1:0] e2E_mem [0:NX-1];
    (* ram_style = "block" *) reg signed [W-1:0] e1H_mem [0:NX-1];
    (* ram_style = "block" *) reg signed [W-1:0] e2H_mem [0:NX-1];

    // ----------------------------------------------------------------
    // ROMs.
    //
    // Both paths come from MACROS in the generated parameter file, and
    // a macro expands to a string literal before elaboration -- which is
    // the point.  They must not be module PARAMETERS.  iverilog
    // resolves a parameter used as a $readmemh argument without
    // complaint, but yosys does not reliably constant-fold a parameter
    // passed down through a module hierarchy into a system task, and
    // when it fails the ROM is left uninitialised -- silently, with no
    // warning, and only on hardware.  A source stuck at a constant then
    // drives the field one way for ever, the encoder never has reason
    // to emit -1, and the state climbs until it pins.  Both the
    // simulation and the synthesis flows write these same paths, so a
    // literal costs nothing.
    // ----------------------------------------------------------------
    reg signed [15:0] sine_lut [0:LUT_N-1];
    reg        [CW-1:0] coef_rom [0:2*NL_N-1];

    initial $readmemh(`FDTD_LUT_PATH, sine_lut);
    initial $readmemh(`FDTD_ROM_PATH,  coef_rom);

    // ----------------------------------------------------------------
    // read ports: registered address, registered data.
    // ----------------------------------------------------------------
    reg  [AW-1:0]       ra_sE, ra_sH, ra_aE, ra_aH;
    reg  [AW-1:0]       ra_e1E, ra_e2E, ra_e1H, ra_e2H;
    reg  [NL_BITS:0]    ra_rom;
    reg  [LUT_LOG-1:0]  ra_lut;

    reg  signed [1:0]   q_sE, q_sH;
    reg  signed [W-1:0] q_aE, q_aH, q_e1E, q_e2E, q_e1H, q_e2H;
    reg         [CW-1:0] q_rom;
    reg  signed [15:0]  q_lut;

    always @(posedge clk) begin
        q_sE  <= sE_mem [ra_sE ];
        q_sH  <= sH_mem [ra_sH ];
        q_aE  <= aE_mem [ra_aE ];
        q_aH  <= aH_mem [ra_aH ];
        q_e1E <= e1E_mem[ra_e1E];
        q_e2E <= e2E_mem[ra_e2E];
        q_e1H <= e1H_mem[ra_e1H];
        q_e2H <= e2H_mem[ra_e2H];
        q_rom <= coef_rom[ra_rom];
        q_lut <= sine_lut[ra_lut];
    end

    // ----------------------------------------------------------------
    // write port
    // ----------------------------------------------------------------
    reg  [AW-1:0]       wa;
    reg                 we_h, we_e, we_clear;
    reg  signed [1:0]   wd_sH, wd_sE;
    reg  signed [W-1:0] wd_aH, wd_aE;
    reg  signed [W-1:0] wd_e1H, wd_e2H, wd_e1E, wd_e2E;

    always @(posedge clk) begin
        if (we_clear) begin
            sE_mem [wa] <= 2'sd0;      sH_mem [wa] <= 2'sd0;
            aE_mem [wa] <= {W{1'b0}};  aH_mem [wa] <= {W{1'b0}};
            e1E_mem[wa] <= {W{1'b0}};  e2E_mem[wa] <= {W{1'b0}};
            e1H_mem[wa] <= {W{1'b0}};  e2H_mem[wa] <= {W{1'b0}};
        end else begin
            if (we_h) begin
                sH_mem [wa] <= wd_sH;
                aH_mem [wa] <= wd_aH;
                e1H_mem[wa] <= wd_e1H;  e2H_mem[wa] <= wd_e2H;
            end
            if (we_e) begin
                sE_mem [wa] <= wd_sE;
                aE_mem [wa] <= wd_aE;
                e1E_mem[wa] <= wd_e1E;  e2E_mem[wa] <= wd_e2E;
            end
        end
    end

    // ----------------------------------------------------------------
    // helpers
    // ----------------------------------------------------------------
    reg [AW-1:0] x;

    // sign-extend a two-bit symbol EXPLICITLY.  A bare concatenation is
    // unsigned in Verilog, and one unsigned operand makes a whole
    // arithmetic expression unsigned.
    function signed [3:0] sx(input signed [1:0] t);
        sx = {{2{t[1]}}, t};
    endfunction

    // MC * d, d in [-2,+2]: a constant left shift.
    function signed [W-1:0] mcshift(input signed [3:0] d);
        mcshift = $signed({{(W-4){d[3]}}, d}) <<< MC_LOG;
    endfunction

    // C * d as a 5-way select.  This is the whole trick that lets
    // eps != 1 cost no multiplier: d has five possible values, so the
    // product is a choice among one constant and its single left shift.
    function signed [W-1:0] cmul(input [CW-1:0] c, input signed [3:0] d);
        reg signed [W-1:0] ce;
        begin
            ce = $signed({{(W-CW){1'b0}}, c});     // C is always positive
            case (d)
                -4'sd2: cmul = -(ce <<< 1);
                -4'sd1: cmul = -ce;
                 4'sd1: cmul =   ce;
                 4'sd2: cmul =  (ce <<< 1);
                default: cmul = {W{1'b0}};
            endcase
        end
    endfunction

    // ROM address: {material, clamp(|a| >> (M_LOG-NL_BITS))}.  The
    // material bit is derived from the cell index, so no map is stored.
    function [NL_BITS:0] rom_addr(input [AW-1:0] i, input signed [W-1:0] a);
        reg [W-1:0] mag;
        reg [W-1:0] sh;
        begin
            mag = a[W-1] ? (~a + 1'b1) : a;
            sh  = mag >> (M_LOG - NL_BITS);
            rom_addr = { (i >= XI),
                         (sh >= NL_N) ? {NL_BITS{1'b1}} : sh[NL_BITS-1:0] };
        end
    endfunction

    // ----------------------------------------------------------------
    // source: an EXACT prescaled counter, not a phase accumulator.
    //
    // Steps per source period is 2^SPP_LOG and the ROM holds 2^LUT_LOG
    // samples of one period, so each sample is held for exactly
    // 2^PRESCALE_LOG steps.  A truncated phase accumulator instead puts
    // a periodic sawtooth on the amplitude; in a Kerr medium that mixes
    // with the pump and fills the EVEN harmonic bins, which a
    // centrosymmetric chi(3) must leave empty -- destroying the one
    // free correctness check the physics offers.  See the comment at
    // LAMBDA in the golden model for the measured numbers.
    //
    // The turn-on envelope is a staircase of octaves: one right shift
    // of the ROM sample, losing an octave each completed period, with
    // the shift rounded symmetrically so it adds no DC.  A raised
    // cosine would need a multiplier.
    // ----------------------------------------------------------------
    reg  [3:0]        env_shift;
    reg  signed [15:0] src_val;
    // The RAW ROM sample, before the envelope shift.  Diagnostic mode
    // reports this, not src_val: the envelope is a staircase of octaves
    // that needs ENV_SHIFT0 whole source periods to reach full
    // amplitude, so a diagnostic capture short enough to be practical
    // sees a source of amplitude SRC>>8 and declares a perfectly good
    // board faulty.  What the diagnostic is actually asking is whether
    // the ROM initialised in the bitstream, and that is lut_raw.
    reg  signed [15:0] lut_raw;

    wire [LUT_LOG-1:0] lut_idx = step_count[SPP_LOG-1 : PRESCALE_LOG];

    // srs() for a variable shift, written as a case over the nine
    // possible amounts so every shift inside it is a constant.
    function signed [15:0] srs_var(input signed [15:0] v, input [3:0] n);
        case (n)
            4'd0: srs_var = v;
            4'd1: srs_var = `SRS(v,1);
            4'd2: srs_var = `SRS(v,2);
            4'd3: srs_var = `SRS(v,3);
            4'd4: srs_var = `SRS(v,4);
            4'd5: srs_var = `SRS(v,5);
            4'd6: srs_var = `SRS(v,6);
            4'd7: srs_var = `SRS(v,7);
            default: srs_var = `SRS(v,8);
        endcase
    endfunction

    // ----------------------------------------------------------------
    // pipeline registers
    // ----------------------------------------------------------------
    reg signed [1:0]   se_cur, se_nxt, sh_cur, sh_prv;
    reg signed [W-1:0] ah, ae, e1h, e2h, e1e, e2e;
    reg signed [W-1:0] axh, axe;
`ifdef FDTD_FIXED
    // neighbour WORDS, which is what the conventional scheme exchanges
    reg signed [W-1:0] ae_cur, ae_nxt, ah_cur, ah_prv;
    localparam integer PW = CW + W + 2;     // the product's width
    wire signed [W:0]    dE_fix = $signed({ae_nxt[W-1], ae_nxt})
                                - $signed({ae_cur[W-1], ae_cur});
    wire signed [W:0]    dH_fix = $signed({ah_cur[W-1], ah_cur})
                                - $signed({ah_prv[W-1], ah_prv});
    // THE MULTIPLY.  Both operands are run-time values: C comes from the
    // Kerr ROM, addressed by this cell's own field, and dH from memory.
    wire signed [PW-1:0] prod_fix = $signed({1'b0, q_rom}) * dH_fix;
`endif

    // boundary history
    reg signed [W-1:0] aE0_prev, aE1_prev, aEn_prev, aEn1_prev;
    reg signed [W-1:0] aE1_new,  aEn1_new;

    // ----------------------------------------------------------------
    // encoders (combinational; the FSM registers their outputs)
    // ----------------------------------------------------------------
    wire signed [1:0]   s_h, s_e;
    wire signed [W-1:0] e1n_h, e1n_e;
    wire sat_h, sat_e, wnd_h, wnd_e;

    tern_encode #(.M_LOG(M_LOG), .W(W)) enc_h
        (.x(axh), .e1(e1h), .e2(e2h), .s(s_h), .e1_next(e1n_h),
         .sat(sat_h), .wind(wnd_h));
    tern_encode #(.M_LOG(M_LOG), .W(W)) enc_e
        (.x(axe), .e1(e1e), .e2(e2e), .s(s_e), .e1_next(e1n_e),
         .sat(sat_e), .wind(wnd_e));

    // ----------------------------------------------------------------
    // FSM
    // ----------------------------------------------------------------
    localparam [4:0]
        S_CLEAR = 5'd0,  S_IDLE = 5'd1,
        S_SRCA  = 5'd2,  S_SRCB = 5'd3,  S_SRCC = 5'd4,
        S_HA = 5'd5,  S_HB = 5'd6,  S_HC = 5'd7,  S_HD = 5'd8,
        S_HE = 5'd9,  S_HW = 5'd10, S_HN = 5'd11,
        S_PA = 5'd12, S_PB = 5'd13, S_PC = 5'd14, S_PD = 5'd15,
        S_PE = 5'd16, S_PF = 5'd17,
        S_EA = 5'd18, S_EB = 5'd19, S_EC = 5'd20, S_ED = 5'd21,
        S_EE = 5'd22, S_EW = 5'd23, S_EN = 5'd24,
        S_BA = 5'd25, S_BB = 5'd26, S_BC = 5'd27, S_BD = 5'd28,
        S_BW = 5'd29, S_EMIT = 5'd30, S_WAIT = 5'd31;

    reg [4:0]  state;
    reg [AW:0] clear_idx;
    reg [31:0] nstep, nsat, nwind;
    reg        side;        // 0 = left wall, 1 = right wall

    assign step_count = nstep;
    assign sat_count  = nsat;
    assign wind_count = nwind;
    assign idle       = (state == S_IDLE);

    // The boundary update, evaluated on a word wide enough for the
    // difference plus the shift-add chain's internal growth.
    wire signed [WB-1:0] bdiff = side
        ? ($signed({{(WB-W){aEn1_new[W-1]}}, aEn1_new})
         - $signed({{(WB-W){aEn_prev [W-1]}}, aEn_prev }))
        : ($signed({{(WB-W){aE1_new [W-1]}}, aE1_new })
         - $signed({{(WB-W){aE0_prev[W-1]}}, aE0_prev}));

    wire signed [WB-1:0] bmur = side ? `FDTD_MUR_R(bdiff)
                                     : `FDTD_MUR_L(bdiff);

    wire signed [WB-1:0] bbase = side
        ? $signed({{(WB-W){aEn1_prev[W-1]}}, aEn1_prev})
        : $signed({{(WB-W){aE1_prev [W-1]}}, aE1_prev });

    always @(posedge clk) begin
        if (rst) begin
            state       <= S_CLEAR;
            clear_idx   <= 0;
            x           <= 0;
            nstep       <= 0;
            nsat        <= 0;
            nwind       <= 0;
            env_shift   <= ENV_SHIFT0;   // truncates to 4 bits
            src_val     <= 16'sd0;
            lut_raw     <= 16'sd0;
            we_clear    <= 1'b1;
            we_h        <= 1'b0;
            we_e        <= 1'b0;
            probe_valid <= 1'b0;
            probe_sym   <= 2'sd0;
            probe_state <= 24'sd0;
            side        <= 1'b0;
            wa          <= {AW{1'b0}};
            // Reset the read addresses too, so no read register ever
            // latches from an X index during the clear sweep.
            ra_sE  <= {AW{1'b0}};  ra_sH  <= {AW{1'b0}};
            ra_aE  <= {AW{1'b0}};  ra_aH  <= {AW{1'b0}};
            ra_e1E <= {AW{1'b0}};  ra_e2E <= {AW{1'b0}};
            ra_e1H <= {AW{1'b0}};  ra_e2H <= {AW{1'b0}};
            ra_rom <= {(NL_BITS+1){1'b0}};
            ra_lut <= {LUT_LOG{1'b0}};
        end else begin
            we_h     <= 1'b0;
            we_e     <= 1'b0;
            we_clear <= 1'b0;

            case (state)

            // ---------------- clear every array ----------------
            S_CLEAR: begin
                wa       <= clear_idx[AW-1:0];
                we_clear <= 1'b1;
                if (clear_idx == NX-1) begin
                    clear_idx <= 0;
                    state     <= S_IDLE;
                end else
                    clear_idx <= clear_idx + 1'b1;
            end

            S_IDLE: if (run) state <= S_SRCA;

            // ---------------- source sample for this step ----------
            S_SRCA: begin ra_lut <= lut_idx; state <= S_SRCB; end
            S_SRCB: state <= S_SRCC;
            S_SRCC: begin
                // src_val uses the CURRENT env_shift; the decrement
                // below takes effect from the next step, exactly as the
                // golden model orders it.
                src_val <= srs_var(q_lut, env_shift);
                lut_raw <= q_lut;
                if (nstep != 32'd0 && nstep[SPP_LOG-1:0] == {SPP_LOG{1'b0}}
                                   && env_shift != 4'd0)
                    env_shift <= env_shift - 4'd1;
                x     <= 0;
                state <= S_HA;
            end

            // ================= H sweep, i = 0 .. NX-2 =================
            S_HA: begin
`ifdef FDTD_FIXED
                ra_aE  <= x;
`endif
                ra_sE  <= x;
                ra_aH  <= x;
                ra_e1H <= x;  ra_e2H <= x;
                state  <= S_HB;
            end
`ifdef FDTD_FIXED
            S_HB: begin ra_aE <= x + 1'b1; state <= S_HC; end
`else
            S_HB: begin ra_sE <= x + 1'b1; state <= S_HC; end
`endif
            S_HC: begin
                se_cur <= q_sE;                 // sE[i]
`ifdef FDTD_FIXED
                ae_cur <= q_aE;                 // aE[i]
`endif
                ah     <= q_aH;
                e1h    <= q_e1H;  e2h <= q_e2H;
                state  <= S_HD;
            end
`ifdef FDTD_FIXED
            S_HD: begin ae_nxt <= q_aE; state <= S_HE; end   // aE[i+1]
            S_HE: begin
                axh   <= ah + `SRS(dE_fix, M_LOG - MC_LOG);
                state <= S_HW;
            end
`else
            S_HD: begin se_nxt <= q_sE; state <= S_HE; end   // sE[i+1]
            S_HE: begin
                axh   <= ah + mcshift(sx(se_nxt) - sx(se_cur));
                state <= S_HW;
            end
`endif
            S_HW: begin
                wa     <= x;
                wd_aH  <= axh;
                we_h   <= 1'b1;
`ifdef FDTD_FIXED
                wd_sH  <= 2'sd0;
                wd_e1H <= {W{1'b0}};  wd_e2H <= {W{1'b0}};
`else
                wd_sH  <= s_h;
                wd_e1H <= e1n_h;  wd_e2H <= e1h;   // e2 <- old e1
                nsat   <= nsat  + sat_h;
                nwind  <= nwind + wnd_h;
`endif
                state  <= S_HN;
            end
            S_HN: begin
                if (x == NX-2) state <= S_PA;
                else begin x <= x + 1'b1; state <= S_HA; end
            end

            // ---- capture the four boundary states BEFORE the E sweep
            // overwrites aE[1] and aE[NX-2] ----
            S_PA: begin ra_aE <= {AW{1'b0}};          state <= S_PB; end
            S_PB: begin ra_aE <= 1;                   state <= S_PC; end
            S_PC: begin ra_aE <= NX-1; aE0_prev  <= q_aE; state <= S_PD; end
            S_PD: begin ra_aE <= NX-2; aE1_prev  <= q_aE; state <= S_PE; end
            S_PE: begin                aEn_prev  <= q_aE; state <= S_PF; end
            S_PF: begin                aEn1_prev <= q_aE;
                                       x <= 1;  state <= S_EA; end

            // ================= E sweep, i = 1 .. NX-2 =================
            S_EA: begin
`ifdef FDTD_FIXED
                ra_aH  <= x;
`endif
                ra_sH  <= x;
                ra_aE  <= x;
                ra_e1E <= x;  ra_e2E <= x;
                state  <= S_EB;
            end
`ifdef FDTD_FIXED
            S_EB: begin ra_aH <= x - 1'b1; state <= S_EC; end
`else
            S_EB: begin ra_sH <= x - 1'b1; state <= S_EC; end
`endif
            S_EC: begin
                sh_cur <= q_sH;                 // sH[i]
`ifdef FDTD_FIXED
                ah_cur <= q_aH;                 // aH[i]
`endif
                ae     <= q_aE;
                e1e    <= q_e1E;  e2e <= q_e2E;
                // The ROM index comes from the state BEFORE the update,
                // as in the reference.
                ra_rom <= rom_addr(x, q_aE);
                state  <= S_ED;
            end
`ifdef FDTD_FIXED
            S_ED: begin ah_prv <= q_aH; state <= S_EE; end   // aH[i-1]
            S_EE: begin
                axe   <= ae + `SRS(prod_fix, M_LOG)
`else
            S_ED: begin sh_prv <= q_sH; state <= S_EE; end   // sH[i-1]
            S_EE: begin
                axe   <= ae + cmul(q_rom, sx(sh_cur) - sx(sh_prv))
`endif
                       + ((x == SRC_X)
                            ? $signed({{(W-16){src_val[15]}}, src_val})
                            : $signed({W{1'b0}}));
                state <= S_EW;
            end
            S_EW: begin
                wa     <= x;
                wd_aE  <= axe;
                we_e   <= 1'b1;
`ifdef FDTD_FIXED
                wd_sE  <= 2'sd0;
                wd_e1E <= {W{1'b0}};  wd_e2E <= {W{1'b0}};
`else
                wd_sE  <= s_e;
                wd_e1E <= e1n_e;  wd_e2E <= e1e;
                nsat   <= nsat  + sat_e;
                nwind  <= nwind + wnd_e;
`endif
                if (x == 1)      aE1_new  <= axe;   // for the left wall
                if (x == NX-2)   aEn1_new <= axe;   // for the right wall
                if (x == (probe_vac ? PROBE_V : PROBE_D)) begin
`ifdef FDTD_FIXED
                    probe_sym   <= 2'sd0;
`else
                    probe_sym   <= s_e;
`endif
                    // The full state, sign-extended to 24 bits.  |a|
                    // reaches 88064 here, which does NOT fit the 16-bit
                    // field the 2D core used, so the frame carries 24.
                    probe_state <= diag_src
                                 ? $signed({{8{lut_raw[15]}}, lut_raw})
                                 : $signed({{(24-W){axe[W-1]}}, axe});
                end
                state <= S_EN;
            end
            S_EN: begin
                if (x == NX-2) begin side <= 1'b0; state <= S_BA; end
                else begin x <= x + 1'b1; state <= S_EA; end
            end

            // ================= the two Mur walls =================
            // Done one after the other because each needs its own
            // e1/e2 pair and there is one read port per array.
            S_BA: begin
                ra_e1E <= side ? (NX-1) : 0;
                ra_e2E <= side ? (NX-1) : 0;
                state  <= S_BB;
            end
            S_BB: state <= S_BC;
            S_BC: begin
                e1e   <= q_e1E;  e2e <= q_e2E;
                state <= S_BD;
            end
            S_BD: begin
                axe   <= (bbase + bmur);
                state <= S_BW;
            end
            S_BW: begin
                wa     <= side ? (NX-1) : 0;
`ifdef FDTD_FIXED
                wd_sE  <= 2'sd0;
`else
                wd_sE  <= s_e;
`endif
                wd_aE  <= axe;
                we_e   <= 1'b1;
`ifdef FDTD_FIXED
                wd_e1E <= {W{1'b0}};  wd_e2E <= {W{1'b0}};
`else
                wd_e1E <= e1n_e;  wd_e2E <= e1e;
                nsat   <= nsat  + sat_e;
                nwind  <= nwind + wnd_e;
`endif
                if (side) state <= S_EMIT;
                else begin side <= 1'b1; state <= S_BA; end
            end

            // ---------------- end of step ----------------
            S_EMIT: begin
                nstep       <= nstep + 1'b1;
                probe_valid <= 1'b1;
                state       <= S_WAIT;
            end

            // Stall until the sample has been taken.  This is what keeps
            // one transmitted frame equal to one FDTD step; a
            // free-running transmit timer decimates the stream instead
            // and silently rescales the whole frequency axis.
            S_WAIT: begin
                if (probe_ack) begin
                    probe_valid <= 1'b0;
                    if (run) state <= S_SRCA;
                    else     state <= S_IDLE;
                end
            end

            default: state <= S_IDLE;
            endcase
        end
    end

endmodule
