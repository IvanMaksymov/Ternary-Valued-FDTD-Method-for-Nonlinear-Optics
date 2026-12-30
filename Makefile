# ====================================================================
#  1D ternary FDTD: nonlinear half space, third-harmonic generation
#  Tang Nano 20K -- yosys -> nextpnr-himbaechel -> gowin_pack -> loader
#
#  Board strings carried over from the 2D bring-up:
#    # Build-recipe revision.  `make version` prints it, so "which copy am I
# running" is a one-second question rather than a guess from a line
# number in an error message.
RECIPE_REV = 2026-12-30a  (v8: revision -- fixed-point baseline, error-budget runs)

DEVICE = GW2AR-LV18QN88C8/I7
#    FAMILY = GW2A-18C           (NOT GW2AR-18C; the wrong one silently
#                                 breaks the build)
#    BOARD  = tangnano20k
#
#  THE SINGLE SOURCE OF TRUTH for every physical parameter is the C
#  golden model.  It writes build/params.vh, build/sine_lut.hex and
#  build/rom.hex, and the simulation, the synthesis AND the host
#  analysis all read them.  Change a parameter here and the reference,
#  the ROM contents, the test vectors and the bitstream move together.
#  In the 2D project five of the seven bugs that cost real time were one
#  number written down in two places which then drifted.
#
#  Quick start:
#    make sim          four verification layers, all must pass
#    make all          synthesise, place, route, pack
#    make flash        program to SRAM
#    make diag         check the ROMs initialised on the board (~1 s)
#    make capture      capture the probe stream (~7 min)
#    make spectrum     harmonic analysis
#    make sweep-c      the S-sweep in C, then: make thg-figure
# ====================================================================

# Build-recipe revision.  `make version` prints it, so "which copy am I
# running" is a one-second question rather than a guess from a line
# number in an error message.
RECIPE_REV = 2026-12-30a  (v8: revision -- fixed-point baseline, error-budget runs)

DEVICE = GW2AR-LV18QN88C8/I7
FAMILY = GW2A-18C
BOARD  = tangnano20k
BUILD  = build
SIMB   = build/sim

# ---- bisection targets ----------------------------------------------
#   make                 the solver         (top_fdtd1d_hw)
#   make TARGET=echo     UART echo only     (is the board/port alive?)
#   make TARGET=blast    frame sender only  (is the SENDER alive?)
TARGET ?= fdtd1d

ifeq ($(TARGET),echo)
  TOP     = top_echo
  TOPRTL  = rtl/top_echo.v rtl/uart_rx.v rtl/uart_tx.v
  NEEDGEN =
else ifeq ($(TARGET),blast)
  TOP     = top_blast
  TOPRTL  = rtl/top_blast.v rtl/uart_tx.v
  NEEDGEN =
else
  TOP     = top_fdtd1d_hw
  TOPRTL  = rtl/top_fdtd1d_hw.v rtl/top_fdtd1d.v rtl/fdtd1d_core.v \
            rtl/tern_encode.v rtl/uart_rx.v rtl/uart_tx.v
  NEEDGEN = params
endif

CC     ?= gcc
OCTAVE ?= octave
PORT   ?= /dev/serial/by-id/usb-SIPEED_USB_Debugger_2025030317-if01-port0

# The default goal is stated EXPLICITLY.  Make otherwise takes the first
# target in the file, which silently changes meaning whenever a target
# is added above another one.
.DEFAULT_GOAL := all

# --------------------------------------------------------------------
#  Physical parameters
# --------------------------------------------------------------------
# HARDWARE build.  S = 2^(MC_LOG-M_LOG) = 2^-8 = 1/256, which the C
# model puts at a third-harmonic conversion ratio of 0.997 against the
# float reference, with the encoder never saturating.
#
# LAMBDA MUST BE A POWER OF TWO.  Steps per source period is then
# LAMBDA/S = 2^14 exactly, the source ROM index is a prescaled counter,
# and there is no phase truncation.  A truncated phase accumulator puts
# a sawtooth on the source amplitude; in a Kerr medium that mixes with
# the pump and fills the EVEN harmonic bins, which a centrosymmetric
# chi(3) must leave empty -- destroying the one free correctness check
# the physics gives us.  Measured: 2f0 suppression went from 34 dB with
# a truncated 24-bit phase to 92 dB with the exact counter.
HW_NX      ?= 512
HW_XI      ?= 256
HW_M_LOG   ?= 18
HW_MC_LOG  ?= 10
HW_LAMBDA  ?= 64
HW_LUT_LOG ?= 10
HW_SRC_X   ?= 32
HW_PROBE_V ?= 128
HW_PROBE_D ?= 384
# Source amplitude HALF an A, not one.  At full amplitude the reflecting
# interface lifts the local field past the encoder's anti-windup clamp;
# inside the clamp the noise shaping stops working, the quantisation
# error goes white, and the never-drained accumulators integrate its
# low-frequency part without bound.  Measured on this geometry: 26 %
# saturation and |a| = 26 A at 1 A drive, 0 % and 0.41 A at 1/2 A.
HW_SRC_NUM ?= 1
HW_SRC_DEN ?= 2
HW_BETA_NUM ?= 8
HW_BETA_DEN ?= 4
# The record must hold the wave's arrival (90112 steps), plus one domain
# transit for the switch-on transient to be absorbed (~196000), plus
# enough periods to resolve the harmonics.  800000 steps is 48.8 pump
# periods and about 7 minutes on the link.
HW_NSTEP   ?= 800000

# SIMULATION build.  A 64-cell grid at S = 1/16 so the wave crosses to
# the probe in a few thousand steps instead of 90112.  At the hardware
# parameters the first interesting sample arrives 600 million simulated
# cycles in, which no regression can wait for.  The scheme is identical;
# only the resolution differs.
SIM_NX      ?= 64
SIM_XI      ?= 32
SIM_M_LOG   ?= 18
SIM_MC_LOG  ?= 14
SIM_LAMBDA  ?= 16
SIM_LUT_LOG ?= 8
SIM_SRC_X   ?= 8
SIM_PROBE_V ?= 16
SIM_PROBE_D ?= 48
SIM_NSTEP   ?= 3000

GOLDSRC   = golden/fdtd1d_golden.c
GOLDFLAGS = -O2 -Wall

HWDEFS = -DNX=$(HW_NX) -DXI=$(HW_XI) -DM_LOG=$(HW_M_LOG) \
         -DMC_LOG=$(HW_MC_LOG) -DLAMBDA=$(HW_LAMBDA) \
         -DLUT_LOG=$(HW_LUT_LOG) -DSRC_X=$(HW_SRC_X) \
         -DPROBE_V=$(HW_PROBE_V) -DPROBE_D=$(HW_PROBE_D) \
         -DSRC_AMP_NUM=$(HW_SRC_NUM) -DSRC_AMP_DEN=$(HW_SRC_DEN) \
         -DBETA_NUM=$(HW_BETA_NUM) -DBETA_DEN=$(HW_BETA_DEN) \
         -DNSTEP=$(HW_NSTEP) -DBUILD_DIR='"$(BUILD)"'

SIMDEFS = -DNX=$(SIM_NX) -DXI=$(SIM_XI) -DM_LOG=$(SIM_M_LOG) \
          -DMC_LOG=$(SIM_MC_LOG) -DLAMBDA=$(SIM_LAMBDA) \
          -DLUT_LOG=$(SIM_LUT_LOG) -DSRC_X=$(SIM_SRC_X) \
          -DPROBE_V=$(SIM_PROBE_V) -DPROBE_D=$(SIM_PROBE_D) \
          -DSRC_AMP_NUM=$(HW_SRC_NUM) -DSRC_AMP_DEN=$(HW_SRC_DEN) \
          -DBETA_NUM=$(HW_BETA_NUM) -DBETA_DEN=$(HW_BETA_DEN) \
          -DNSTEP=$(SIM_NSTEP) -DBUILD_DIR='"$(SIMB)"'

RTL = $(TOPRTL)
CST = constr/tangnano20k_fdtd1d.cst
SDC = constr/tangnano20k.sdc

.PHONY: version warnings all help sim sim-enc sim-fsm sim-core sim-frame params sim-params \
        ref flash flash-persist capture capture-vac diag raw raw-diag \
        spectrum thg sweep-c thg-figure sweep clean \
        sim-params-fixed sim-core-fixed fixed-compare fixed-pnr \
        revision revision-tables figures

# Every warning the toolchain emitted, from the logs the build keeps.
# Synthesis warnings scroll past in a wall of output and are then gone;
# -l makes yosys keep them, and this prints them on demand.
warnings:
	@echo "===== yosys ====="
	@if [ -f $(BUILD)/yosys.log ]; then \
	   grep -n -i "warning" $(BUILD)/yosys.log || echo "   (none)"; \
	 else echo "   no $(BUILD)/yosys.log -- run 'make all' first"; fi
	@echo
	@echo "===== nextpnr ====="
	@if [ -f $(BUILD)/nextpnr.log ]; then \
	   grep -n -i "warning" $(BUILD)/nextpnr.log || echo "   (none)"; \
	 else echo "   no $(BUILD)/nextpnr.log -- run 'make all' first"; fi
	@echo
	@echo "===== resource usage and timing ====="
	@if [ -f $(BUILD)/nextpnr.log ]; then \
	   grep -E "Info: *(LUT4|DFF|ALU|BSRAM|MULT|ODDR|IOB|Max frequency|Device utilisation)" \
	        $(BUILD)/nextpnr.log | sed 's/^/   /' || true; \
	 fi

version:
	@echo "build recipe $(RECIPE_REV)"
	@python3 -c "import os;print('   dsp_census.py present:', os.path.exists('golden/dsp_census.py'))"
	@grep -q -- '--params' golden/fdtd1d_golden.c && echo "   golden --params fast path: present" || echo "   golden --params fast path: MISSING"
	@grep -q lut_raw rtl/fdtd1d_core.v && echo "   diag reports the raw ROM: present" || echo "   diag reports the raw ROM: MISSING"
	@grep -q CHUNK host/fdtd1d_capture.m && echo "   capture reads in blocks: present" || echo "   capture reads in blocks: MISSING"
	@python3 -c "import os;print('   python analyser present:', os.path.exists('host/thg_analyse.py'))"

help:
	@echo "verification: sim sim-enc sim-fsm sim-core sim-frame"
	@echo "build:        all flash flash-persist"
	@echo "board:        diag raw raw-diag capture capture-vac"
	@echo "analysis:     spectrum thg ref sweep-c thg-figure sweep"
	@echo "baseline:     sim-core-fixed fixed-compare fixed-pnr"
	@echo "revision:     revision (runs, ~25 min) revision-tables"
	@echo "figures:      figures (the paper's data figures, into doc/)"

all: $(BUILD)/$(TOP).fs

$(BUILD) $(SIMB):
	mkdir -p $@

# --------------------------------------------------------------------
#  Golden model
# --------------------------------------------------------------------
# THE BINARY NAME CARRIES THE PARAMETERS.  With a fixed name, make sees
# the binary as newer than the .c and skips the recompile when only a -D
# flag changes -- so params.vh and the ROMs keep their old values and
# every bitstream in a sweep comes out identical.  That is not
# hypothetical: in the 2D project it silently produced five
# byte-identical captures and a convergence figure drawn from them.
GOLD_HW  = $(BUILD)/gold_$(HW_NX)_$(HW_M_LOG)_$(HW_MC_LOG)_$(HW_LAMBDA)_$(HW_NSTEP)
GOLD_SIM = $(SIMB)/gold_$(SIM_NX)_$(SIM_M_LOG)_$(SIM_MC_LOG)_$(SIM_LAMBDA)_$(SIM_NSTEP)

$(GOLD_HW): $(GOLDSRC) | $(BUILD)
	$(CC) $(GOLDFLAGS) $(HWDEFS) -o $@ $< -lm

$(GOLD_SIM): $(GOLDSRC) | $(SIMB)
	$(CC) $(GOLDFLAGS) $(SIMDEFS) -o $@ $< -lm

$(BUILD)/encvec: golden/enc_vectors.c | $(BUILD)
	$(CC) -O2 -DM_LOG=$(HW_M_LOG) -o $@ $<

# Hardware parameter set + ROMs.  --params writes the three generated
# files and stops: none of them depends on the time loop, and running
# 800,000 steps (410 million cell updates) before yosys can start, on
# every `make all`, looks exactly like a hung build.  `make ref` still
# does the full run, because the MEASURED numbers need it.
#
# The grep is a guard, not decoration: it is what would have caught the
# stale-binary failure above.
params: $(GOLD_HW)
	$(GOLD_HW) --params
	@grep -q "FDTD_MC_LOG *$(HW_MC_LOG)$$" $(BUILD)/params.vh || \
	  { echo "ERROR: params.vh does not carry MC_LOG=$(HW_MC_LOG)"; exit 1; }
	@grep -q "FDTD_NX *$(HW_NX)$$" $(BUILD)/params.vh || \
	  { echo "ERROR: params.vh does not carry NX=$(HW_NX)"; exit 1; }

# Simulation parameter set + ROMs + the per-step reference record that
# the core testbench and the FSM replay both compare against.
sim-params: $(GOLD_SIM)
	$(GOLD_SIM) - - $(SIMB)/golden_dump.txt

# Full probe record at the hardware parameters, for the side-by-side
# comparison in `make spectrum`.  Columns:
#   step symV aV fV symD aD fD
ref: $(BUILD)/ref_probe.txt

# --------------------------------------------------------------------
#  Verification -- four layers, increasing scope.  The first two need
#  no simulator at all.
# --------------------------------------------------------------------
sim: sim-enc sim-fsm sim-core sim-frame

# 1. Encoder algebra against exhaustive vectors.
sim-enc: params $(BUILD)/encvec | $(BUILD)
	$(BUILD)/encvec $(BUILD)/enc_vectors.txt
	iverilog -g2005 -I. -o $(BUILD)/sim_enc.out \
	         sim/tb_tern_encode.v rtl/tern_encode.v
	vvp $(BUILD)/sim_enc.out

# 2. FSM sequencing and BRAM read latency, replayed cycle by cycle in
#    Python.  Needs no simulator, so it runs anywhere, and it is the
#    layer that catches the off-by-one that reads a stale neighbour --
#    the most likely fault and the least likely to look like one, since
#    the solver still produces a plausible wave at a slightly wrong
#    speed.  It also reports the measured cycles per step, which is
#    where the link budget in the README comes from.
sim-fsm: sim-params
	python3 golden/fsm_check.py $(SIMB) $(SIM_NSTEP)

# 3. The whole solver, RTL against C, bit-exact with no tolerance.
sim-core: sim-params
	iverilog -g2005 -I. -o $(BUILD)/sim_core.out \
	         sim/tb_fdtd1d_core.v rtl/fdtd1d_core.v rtl/tern_encode.v
	vvp $(BUILD)/sim_core.out

# 3b. The conventional fixed-point baseline (rtl/fdtd1d_core.v built with
#     -DFDTD_FIXED), RTL against C, bit-exact, on the same small grid.
SIMFIX   = build/simfix
GOLD_FIX = $(SIMFIX)/gold_fix_$(SIM_NX)_$(SIM_M_LOG)_$(SIM_MC_LOG)_$(SIM_LAMBDA)_$(SIM_NSTEP)

$(SIMFIX):
	mkdir -p $@

$(GOLD_FIX): $(GOLDSRC) | $(SIMFIX)
	$(CC) $(GOLDFLAGS) $(subst $(SIMB),$(SIMFIX),$(SIMDEFS)) \
	      -DFIXED_BASELINE -DFIXED_DUMP -o $@ $< -lm

sim-params-fixed: $(GOLD_FIX)
	$(GOLD_FIX) - - $(SIMFIX)/golden_dump.txt

sim-core-fixed: sim-params-fixed
	iverilog -g2005 -I. -DFDTD_FIXED -o $(BUILD)/sim_core_fixed.out \
	         sim/tb_fdtd1d_core.v rtl/fdtd1d_core.v rtl/tern_encode.v
	vvp $(BUILD)/sim_core_fixed.out

# 4. Framing, decoded the way the host does: one frame per step with a
#    contiguous step byte.  A duplicated or dropped frame is invisible
#    in the captured data -- it decodes perfectly and only the sample
#    rate is wrong -- so it has to be caught here.
sim-frame: sim-params
	iverilog -g2005 -I. -o $(BUILD)/sim_frame.out \
	         sim/tb_top_fdtd1d.v rtl/top_fdtd1d.v rtl/fdtd1d_core.v \
	         rtl/tern_encode.v rtl/uart_rx.v rtl/uart_tx.v
	vvp $(BUILD)/sim_frame.out

# --------------------------------------------------------------------
#  Synthesis.  -nodsp is not an optimisation choice here: it is the
#  claim under test.  If the design builds and meets timing with every
#  DSP block forbidden, the datapath really is multiplier-free.
# --------------------------------------------------------------------
$(BUILD)/$(TOP).json: $(RTL) $(NEEDGEN)
	yosys -l $(BUILD)/yosys.log -p "read_verilog -I. $(RTL); \
	          synth_gowin -top $(TOP) -nodsp -json $(BUILD)/$(TOP).json"
	@echo "---- yosys warnings ----"
	@grep -n -i "^Warning:" $(BUILD)/yosys.log | sed 's/^/   /' || true
	@grep -c -i "^Warning:" $(BUILD)/yosys.log | \
	  awk '{ print "   " $$1 " warning line(s); full log in $(BUILD)/yosys.log" }' 
	@echo "---- multiplier census ----"
	@python3 golden/dsp_census.py $(BUILD)/$(TOP).json

$(BUILD)/$(TOP).pnr.json: $(BUILD)/$(TOP).json $(CST) $(SDC)
	nextpnr-himbaechel \
		--log $(BUILD)/nextpnr.log \
		--device $(DEVICE) \
		--json $(BUILD)/$(TOP).json \
		--write $(BUILD)/$(TOP).pnr.json \
		--vopt family=$(FAMILY) \
		--vopt cst=$(CST) \
		--sdc $(SDC) \
		--report $(BUILD)/$(TOP).pnr.rpt

$(BUILD)/$(TOP).fs: $(BUILD)/$(TOP).pnr.json
	gowin_pack -d $(FAMILY) -o $(BUILD)/$(TOP).fs $(BUILD)/$(TOP).pnr.json

# --------------------------------------------------------------------
#  The ternary datapath against the conventional fixed-point one, on the
#  same device and in the same tools.  Same FSM, memories, ROMs, source
#  and boundaries; only the arithmetic differs (see the FDTD_FIXED note
#  at the top of rtl/fdtd1d_core.v).  Both at the hardware parameters.
#
#    make fixed-compare   yosys: ternary -nodsp, fixed -nodsp, fixed + DSP
#    make fixed-pnr       place and route the fixed + DSP variant, for
#                         its utilisation and Fmax
# --------------------------------------------------------------------
FIXB = $(BUILD)/fixed
YS_GOWIN = yosys -q -l $(FIXB)/$(1).log -p "read_verilog -I. $(2) $(RTL); \
           synth_gowin -top $(TOP) $(3) -json $(FIXB)/$(1).json"

fixed-compare: params
	@mkdir -p $(FIXB)
	$(call YS_GOWIN,ternary_nodsp,,-nodsp)
	$(call YS_GOWIN,fixed_nodsp,-DFDTD_FIXED,-nodsp)
	$(call YS_GOWIN,fixed_dsp,-DFDTD_FIXED,)
	@echo
	@python3 golden/gowin_census.py --header
	@python3 golden/gowin_census.py $(FIXB)/ternary_nodsp.json "ternary (as shipped), no DSP"
	@python3 golden/gowin_census.py $(FIXB)/fixed_nodsp.json   "fixed point, no DSP"
	@python3 golden/gowin_census.py $(FIXB)/fixed_dsp.json     "fixed point, DSP allowed"
	@echo
	@echo "netlists and logs: $(FIXB)/"

fixed-pnr: fixed-compare
	nextpnr-himbaechel \
		--log $(FIXB)/nextpnr_fixed_dsp.log \
		--device $(DEVICE) \
		--json $(FIXB)/fixed_dsp.json \
		--write $(FIXB)/fixed_dsp.pnr.json \
		--vopt family=$(FAMILY) \
		--vopt cst=$(CST) \
		--sdc $(SDC) \
		--report $(FIXB)/fixed_dsp.pnr.rpt
	@grep -E "Info: *(LUT4|DFF|ALU|BSRAM|MULT|Max frequency|Device utilisation)" \
	     $(FIXB)/nextpnr_fixed_dsp.log | sed 's/^/   /' || true

# SRAM: fast, and the device runs it immediately.  Use this while
# iterating.  Lost on power cycle or re-enumeration -- if the board goes
# quiet after a replug, this is why.
flash: $(BUILD)/$(TOP).fs
	openFPGALoader -b $(BOARD) $(BUILD)/$(TOP).fs

# Flash: survives a power cycle, but openFPGALoader ERASES SRAM to do
# it, so the device is left unconfigured and silent until it reboots
# from flash.  --reset makes it do that; without it the board looks dead
# and the next capture hangs with no progress at all.
flash-persist: $(BUILD)/$(TOP).fs
	openFPGALoader -b $(BOARD) -f $(BUILD)/$(TOP).fs
	openFPGALoader -b $(BOARD) --reset || \
	  echo "  *** --reset unsupported: POWER-CYCLE the board before capturing ***"

# --------------------------------------------------------------------
#  Host side
# --------------------------------------------------------------------
# Diagnostic run: the board reports the SOURCE sample instead of the
# field, so the host can see whether the ROMs initialised in the
# bitstream.  Takes about a second.  RUN THIS AFTER ANY CHANGE TO THE
# BUILD, BEFORE TRUSTING A FIELD CAPTURE: a source stuck at a constant
# drives the field one way for ever, the encoder never has reason to
# emit -1, and the state climbs until it pins -- which looks exactly
# like the instability this scheme gets accused of.
diag:
	FDTD_DIAG=1 FDTD_PORT=$(PORT) $(OCTAVE) host/fdtd1d_capture.m

# Two-second raw byte dump.  No framing assumptions at all: answers "is
# the board transmitting" before any question about the protocol.
raw:
	python3 host/fdtd1d_raw.py $(PORT)

raw-diag:
	python3 host/fdtd1d_raw.py $(PORT) --diag

capture:
	FDTD_PORT=$(PORT) $(OCTAVE) host/fdtd1d_capture.m

capture-vac:
	FDTD_VAC=1 FDTD_PORT=$(PORT) $(OCTAVE) host/fdtd1d_capture.m

# Re-analyse a capture with no board attached.  --persist keeps the
# figure windows open after the script ends; without it Octave exits and
# takes them with it.  The script writes PNGs regardless.
spectrum:
	$(OCTAVE) --persist host/fdtd1d_spectrum.m

# The same analysis in Python.  It exists because it can be TESTED here
# without a board and without Octave -- two Octave parse errors in this
# project have each cost a measurement cycle.  The two read the same
# files and should agree; use whichever you prefer.
#   make thg                analyse fpga1d_state.txt
#   make thg IN=other.txt   analyse another capture
thg: $(BUILD)/ref_probe.txt
	python3 host/thg_analyse.py $(IN)

# The float reference the hardware figure is compared against.  This is
# a FILE rule, not the phony `ref`, so that `make thg` cannot silently
# produce a figure with the reference curve missing -- which is exactly
# how a wrong figure reaches a paper.  It runs the full solve, so it is
# slow the first time and free thereafter.
$(BUILD)/ref_probe.txt: $(GOLD_HW)
	$(GOLD_HW) $@ $(BUILD)/ref_snapshot.txt - \
	  | tee $(BUILD)/ref_report.txt
	@echo "wrote $@"

# --------------------------------------------------------------------
#  Convergence in the Courant number, in the golden model.
#
#  EVERY POINT HOLDS THE PHYSICAL TIME CONSTANT, T = N*S, not the step
#  count.  A sweep that captures the same number of steps at every S
#  compares runs of different duration: in the 2D project that reported
#  a fitted order of 1.18 instead of 0.90, and nothing about the figure
#  looked wrong.
#
#  NSTEP is set from 3125 * 2^(M_LOG-MC_LOG) so T = 3125 time units
#  throughout, which is 48.8 pump periods at LAMBDA = 64.
# --------------------------------------------------------------------
SWEEP_MC ?= 12 11 10 9

sweep-c: | $(BUILD)
	@rm -f $(BUILD)/sweep_mc*.txt $(BUILD)/sweep_mc*_params.vh
	@for mc in $(SWEEP_MC); do \
	   ns=$$(( 3125 << ($(HW_M_LOG) - $$mc) )); \
	   echo "=== S = 1/$$(( 1 << ($(HW_M_LOG) - $$mc) ))  NSTEP = $$ns ==="; \
	   $(CC) $(GOLDFLAGS) $(HWDEFS) -UMC_LOG -UNSTEP \
	         -DMC_LOG=$$mc -DNSTEP=$$ns \
	         -o $(BUILD)/gsw_$$mc $(GOLDSRC) -lm || exit 1; \
	   $(BUILD)/gsw_$$mc $(BUILD)/sweep_mc$$mc.txt - - \
	     | grep -E "^# M =|saturation|anti-windup|max \|a\|" || exit 1; \
	   cp $(BUILD)/params.vh $(BUILD)/sweep_mc$$mc\_params.vh; \
	 done
	@echo
	@echo "now run:  make thg-figure"
	@echo "NOTE: params.vh now holds the LAST sweep point.  Run"
	@echo "      'make params' before synthesising again."

# --------------------------------------------------------------------
#  The revision's error budget, in the golden model: seeds, beta = 0,
#  the shared-table float control, M = 2^20, the DC-injection test and
#  the conventional fixed-point baseline.  See golden/revision_runs.sh.
# --------------------------------------------------------------------
revision:
	sh golden/revision_runs.sh
	python3 host/revision_analyse.py

revision-tables:
	python3 host/revision_analyse.py

# The paper's data figures, written to doc/:
#   doc/thg_hardware.pdf  waveform and spectrum at the dielectric probe,
#                         from the FPGA capture (IN=..., default
#                         fpga1d_state.txt) against the float reference;
#                         without a capture it uses the reference run's
#                         ternary column, which is bit-identical to it
#   doc/fig_budget.pdf    the revision's error budget (needs `make revision`)
#   doc/thg_convergence.pdf  the original four-point sweep figure
#                         (`make sweep-c` first; superseded by fig_budget)
figures: $(BUILD)/ref_probe.txt
	python3 host/plot_hardware.py $(IN)
	@if [ -d build/rev ]; then python3 host/plot_budget.py; \
	 else echo "skipping fig_budget: run 'make revision' first"; fi

# The project figure.  Python + matplotlib rather than Octave: this one
# reads several runs and their parameter files together, and the
# plotting is the part least worth reimplementing.
thg-figure:
	python3 host/plot_thg.py $(if $(HW),--hw $(HW),)

# --------------------------------------------------------------------
#  The same sweep ON THE BOARD.  Rebuilds, reflashes and captures at
#  each Courant number.  The host reads build/params.vh, so it always
#  analyses with the S that was actually built.
#
#  The bitstream checksums printed below MUST ALL DIFFER.  Identical
#  checksums mean the build did not change and the sweep is worthless.
# --------------------------------------------------------------------
sweep:
	@for mc in $(SWEEP_MC); do \
	   ns=$$(( 3125 << ($(HW_M_LOG) - $$mc) )); \
	   echo "=========== S = 1/$$(( 1 << ($(HW_M_LOG) - $$mc) )) ==========="; \
	   $(MAKE) HW_MC_LOG=$$mc HW_NSTEP=$$ns all   || exit 1; \
	   $(MAKE) HW_MC_LOG=$$mc HW_NSTEP=$$ns flash || exit 1; \
	   grep FDTD_MC_LOG $(BUILD)/params.vh; \
	   md5sum $(BUILD)/$(TOP).fs; \
	   sleep 1; \
	   FDTD_PORT=$(PORT) $(OCTAVE) host/fdtd1d_capture.m || exit 1; \
	   mv fpga1d_state.txt fpga1d_state_mc$$mc.txt; \
	   cp $(BUILD)/params.vh fpga1d_params_mc$$mc.vh; \
	 done
	@echo
	@md5sum fpga1d_state_mc*.txt
	@echo "the bitstream checksums above MUST all differ"

clean:
	rm -rf $(BUILD)
