# Nonlinear optics with ternary field variables, on an FPGA

A 1D finite-difference time-domain solver whose field variables are
restricted to the ternary alphabet **{−1, 0, +1}**, computing
**third-harmonic generation** in a Kerr dielectric half space with
absorbing boundaries — with **no multipliers, no floating-point unit,
and two bits of inter-cell communication per field component**.

Tang Nano 20K (Gowin GW2AR-18C), built with the open-source flow:
yosys → nextpnr-himbaechel → Apicula → openFPGALoader.

![error budget](doc/fig_budget.png)

This is the companion to the 2D linear core: https://github.com/IvanMaksymov/ternary-fdtd-FPGA. That one answered *does the
scheme propagate a wave at all in hardware*. This one asks the harder
question: **can a two-bit field variable carry nonlinear optics**, where
the answer is not a wave amplitude but a conversion efficiency between
frequencies that the scheme itself must generate.

## v8 — revision: error budget and a fixed-point baseline

Prompted by peer review. Two claims of v7 are withdrawn: the **optimum
Courant number** (the 3f₀ margin turns out to depend on the encoder seed
by up to 23 dB) and the attribution of the pump error to the **lagging
Kerr index** (the reference shares that update, so it cancels). What
replaces them is in [What sets the accuracy](#what-sets-the-accuracy-v8-revision)
below. New in v8:

- `make revision` — every run of the error budget (seeds, β = 0, the
  shared-table control, M = 2²⁰, DC injection, fixed-point baseline) and
  its tables. About 25 min on two cores.
- `make sim-core-fixed` — the conventional fixed-point variant of the
  core (`-DFDTD_FIXED`), bit-exact against the C model.
- `make fixed-compare`, `make fixed-pnr` — the ternary core against the
  fixed-point one on the same device, without and with DSP blocks.
- `make figures` — the data figures, `doc/thg_hardware.pdf` and
  `doc/fig_budget.pdf`.

The default build is unchanged: its probe and dump files are
byte-identical to v7.4. The resource comparison (post-route, GW2AR-18C):

| | ternary | fixed point, no DSP | fixed point, DSP |
|---|---|---|---|
| LUT4 | 2075 | 3861 | 2503 |
| flip-flops | 1057 | 751 | 751 |
| block RAM | 9 | 3 | 3 |
| hard multipliers | 0 | 0 | 3 |
| F_max | 126 MHz | 118 MHz | 138 MHz |

The ternary core removes every multiplier and 46 % of the logic of a
fixed-point core whose multiplier is built from LUTs. It costs three
times the block RAM, and the fixed-point solver reaches comparable
accuracy with 256 times fewer time steps.

## v7 — the encoder feedback is now symmetric

The encoder's feedback divide-by-two used a bare arithmetic shift,
`(3*e1 - e2) >> 1`, which floors toward minus infinity. That made the
encoder asymmetric under `x -> -x` by one state unit whenever
`3*e1 - e2` is odd. Because the state accumulator is **never drained**,
that one-unit asymmetry does not average away: it integrates into a DC
offset on the state, and a DC offset mixes with the pump through the
Kerr term to put a *deterministic* line in the even-harmonic bins — the
very bins this scheme uses as its symmetry check.

Replacing it with the symmetric rounded shift `srs(.,1)` — the helper
the project already used everywhere else — at S = 1/256, 800,000 steps:

| | v6 (floor) | v7 (symmetric) |
|---|---|---|
| DC offset on the state | +1.72e-3 A | −5.35e-4 A |
| 2f0 suppression | 45.9 dB | **61.1 dB** |
| 4f0 suppression | 50.8 dB | **64.2 dB** |
| 6f0 suppression | 57.3 dB | **76.7 dB** |
| THG ratio ternary/float | 0.9968 | 0.9906 |
| saturation / anti-windup / ROM clip | 0 / 0 / 0 | 0 / 0 / 0 |

Changed in **four** places, which must agree or the streams diverge:
`golden/fdtd1d_golden.c` (`tern_encode`), `rtl/tern_encode.v` (the `fb`
network), `golden/fsm_check.py` (the replay), and
`golden/enc_vectors.c` (the directed-vector generator, which duplicates
the encoder arithmetic so it can be built without the solver). v7.0
missed the last of these and `make sim-enc` failed with 4144 of 19683
vectors mismatched -- correct RTL against stale expected values. The
count reconciles exactly: 9504 vectors have odd `3*e1 - e2`, of which
5360 have the one-unit difference absorbed by the anti-windup clamp at
+/-2M, leaving 4144 visible.

`sim-enc`, `sim-fsm`, `sim-core` and `sim-frame` all pass bit-exact.

The residual −5.35e-4 DC is **not** removed by this fix, so the even
bins still are not a pure quantisation floor. The remaining offset is
most likely charge injected during the octave-staircase turn-on and
then held forever by the undrained accumulator; that is a property of
the scheme, not a rounding bug. Treat the even bins as a bound on the
total departure from odd symmetry.

## v7.3 -- the analysis window is snapped to whole source periods

All three analysers (`host/plot_thg.py`, `host/thg_analyse.py`,
`host/fdtd1d_spectrum.m`) now truncate the record to a whole number of
source periods after the transient cut, so the harmonic lines land
exactly on FFT bins.

Without it the nearest-bin reading loses a different amount of
amplitude at each harmonic, and the reported conversion efficiency
depends on the window. Measured at S = 1/256 on identical data:

| window | periods | THG ternary | float | ratio |
|---|---|---|---|---|
| unsnapped (plot_thg cut) | 32.328 | 18.25 % | 18.50 % | 0.9863 |
| unsnapped (thg_analyse cut) | 32.270 | 17.43 % | 17.67 % | 0.9865 |
| **snapped** | **32.000** | **17.02 %** | **17.26 %** | **0.9863** |

A 0.058-period difference in window length moved the answer by 4.7 %.
Snapped, the two scripts agree exactly, and the result no longer
depends on the window function either (17.02 % Hann against 17.09 %
rectangular, where unsnapped they differed by 9 %). The ratio was
robust throughout -- it is the absolute efficiency that was not.

## v7.4 -- both analysers use the same noise metric

`host/fdtd1d_spectrum.m` measured the even-harmonic floor as the worst
single FFT bin, while `host/plot_thg.py` and `host/thg_analyse.py`
integrated over a band of fixed physical width. The two therefore
disagreed on the margin: 43.9 dB against 40.2 dB for the same capture.
The Octave script now uses the band integral too, so all three agree.

A single bin is the wrong measure of a broadband floor: in the coherent
normalisation these scripts use, per-bin amplitude falls as 1/sqrt(N),
so a longer record reports a quieter floor for no physical reason. That
artefact has already inverted a conclusion once in this project.

## The result

| | |
|---|---|
| Third-harmonic conversion efficiency | **17.02 %** ternary vs **17.26 %** floating-point — ratio **0.986** (over four encoder seeds: 1.004 ± 0.018) |
| Fifth harmonic (cascaded four-wave mixing) | present, and converging to the reference |
| Second, fourth, sixth harmonics | **forbidden by centrosymmetry** — what remains there measures the departure from exact odd symmetry, a free correctness check, see below |
| Third-harmonic margin over the even-harmonic floor | 17.6–40.2 dB at $S=1/256$, depending on the encoder seed (see below) |
| Pump amplitude error | +4.9 % at $S=1/256$, falling roughly in proportion to $S$; absent at $\beta=0$ |
| Encoder saturation / anti-windup over 800,000 steps | **0 / 0** |
| Multipliers | **0** — `yosys -nodsp`, and `golden/dsp_census.py` fails the build on any DSP *instance* |

Geometry: 512 cells, vacuum for $x<256$, Kerr dielectric
($\varepsilon_r=2.25$, $\varepsilon_\mathrm{eff}=\varepsilon_r(1+\beta E^2/A^2)$,
$\beta=2$) beyond it, first-order Mur absorbing boundaries at both ends,
driven at $\lambda=64$ cells by a source of amplitude $A/2$.

## What sets the accuracy (v8, revision)

An earlier version of this README, and of the paper, reported an
**optimum Courant number** at $S=1/256$, chosen by the margin of the third
harmonic over the even-harmonic floor. That claim does not survive a
seed test and is withdrawn. Repeating every point of the sweep with the
encoders started from four different pseudo-random error states (which
changes the dither, not the physics) gives:

| $S$ | THG ratio (4 seeds) | pump error | 3f₀ margin across seeds |
|---|---|---|---|
| 1/64 | 1.128 ± 0.006 | +26.6 % | 13.5–32.4 dB |
| 1/128 | 1.059 ± 0.005 | +12.6 % | 20.7–31.8 dB |
| 1/256 | 1.004 ± 0.018 | +5.5 % | **17.6–40.2 dB** |
| 1/512 | 1.005 ± 0.001 | +2.8 % | 17.3–23.6 dB |
| 1/1024 | 0.989 ± 0.008 | +0.8 % | 7.4–16.1 dB |
| 1/2048 | 1.092 ± 0.002 | −0.3 % | 8.0–9.2 dB |

The margin moves by up to 23 dB with the seed alone, so it cannot define
an operating point. What the controls show instead
(`make revision`, which runs `golden/revision_runs.sh` and prints every
table with `host/revision_analyse.py`):

- **The pump error is specific to the ternary arithmetic AND to the
  nonlinearity.** At $\beta=0$ it is small and has no trend. It is
  unchanged when the float reference reads the same 64-bucket Kerr table
  (`-DFLOAT_ROM`), so it is not the table, and it is not the explicit
  (lagging) Kerr update either, which the reference shares. It does not
  change with $M$ at fixed $S$, so it is not fixed-point resolution. It
  falls roughly in proportion to $S$.
- **The rise at $S=1/2048$ is coefficient resolution.** $C=\mathrm{round}(MS/\varepsilon)$
  has only about 57 levels there at $M=2^{18}$; at $M=2^{20}$ the THG
  ratio returns from 1.092 to 0.993.
- **The even bins are dominated by a slowly wandering DC offset of the
  state, not by shaped quantisation noise.** A static field $D$ injected
  into the float reference (`-DFLOAT_DC=D`) puts a line of exactly
  $0.70\,D$ at $2f_0$. Each ternary run's own window-weighted DC, times
  that same 0.70, predicts its measured $2f_0$ line to a median ratio of
  1.06 (interquartile range 0.85–1.46) over 24 runs.
- **A conventional fixed-point solver** on the same grid, with the same
  coefficient ROM, source and boundaries but full words between cells
  and one genuine product per update (`-DFIXED_BASELINE`), gives a THG
  ratio of 0.997 with a pump error below 0.1 % at $S=1/2$, in 6,250
  steps. The ternary solver needs $S\approx1/512$, 256 times as many
  steps, for comparable THG accuracy. The ternary scheme saves
  multipliers and inter-cell bandwidth, not steps.

The same fixed-point arithmetic exists as an RTL variant of the core
(`-DFDTD_FIXED`), checked bit for bit against the C model
(`make sim-core-fixed`) and synthesised beside the ternary design for a
resource comparison on the same device (`make fixed-compare`,
`make fixed-pnr`).

## The free correctness check

A centrosymmetric $\chi^{(3)}$ medium mixes three fields at a time. From
$\{f_0, 3f_0\}$ that reaches $3f_0$ and $5f_0$ and **cannot reach $2f_0$
or $4f_0$ at all.** The even bins must therefore be empty on physical
grounds, which makes whatever is in them a direct readout of the
solver's own noise — and a check no reference solution is needed for.

That check earned its keep immediately. An early version drove the grid
from a truncated 24-bit phase accumulator, the textbook DDS. Phase
truncation puts a periodic sawtooth on the source amplitude; in a Kerr
medium that mixes with the pump and fills the even bins. The measured
$2f_0$ suppression was 33.9 dB, 54.4 dB and 35.4 dB at ROM depths of
10, 12 and 14 bits — **non-monotonic**, because whether a spur lands
near $2f_0$ is an accident of $\gcd(\mathrm{PHASE\_INC}, 2^k)$.

The fix removes the phase accumulator rather than enlarging it. If
$\lambda$ is a power of two then the steps per source period,
$\lambda/S = 2^{14}$, is one too, so the ROM index is an exact prescaled
counter: no phase truncation, no spurs, and less hardware. Suppression
went to 92 dB. `LAMBDA` is now constrained to a power of two and the
golden model refuses to build otherwise.

## Four places a multiplier would normally appear

This design exists to demonstrate the absence of multipliers, so none of
it is left implicit. `yosys -nodsp` makes a multiplier creeping back in
a build failure rather than a silent regression, and
`golden/dsp_census.py` parses the netlist and counts DSP cell
*instances* — see the note below on why that is not a `grep`.

1. **`MC × (symbol difference)`** in the magnetic update. `MC` is a
   power of two and the difference of two ternary symbols lies in
   $[-2,+2]$, so this is a constant left shift of a three-valued
   quantity.

2. **`C × (symbol difference)` with $C = MC/\varepsilon$**, which is not
   a power of two — $\mathrm{round}(1024/2.25) = 455$. The difference
   still lies in $[-2,+2]$, so the product is a **5-way select** among
   $\{-2C, -C, 0, +C, +2C\}$, and $2C$ is one left shift. A multiplexer,
   not a multiply. *This is what makes $\varepsilon \neq 1$ free.*

3. **The Kerr nonlinearity.** Squaring an 18-bit state is a real
   multiply, so $C = MC/\varepsilon_\mathrm{eff}$ is read from a
   2 × 64 ROM addressed by `{material, top 6 bits of |a|}` and feeds the
   same 5-way select. The material bit is derived from the cell index,
   so the geometry costs no memory and there is one datapath for vacuum
   and dielectric alike.

4. **The Mur boundary coefficients.** $(S-1)/(S+1)$ is irrational in
   binary, and the right-hand wall sits *inside* the dielectric, where
   the matched coefficient carries a factor $4/3$. The golden model
   expands both into canonical signed-digit sums of power-of-two terms
   and **emits them as Verilog macros**:

   ```verilog
   `define FDTD_MUR_L(d) ( - `SRS(d,0) + `SRS(d,7) - `SRS(d,15) + `SRS(d,23) )
   `define FDTD_MUR_R(d) ( - `SRS(d,0) + `SRS(d,8) + `SRS(d,10) + `SRS(d,12) + `SRS(d,14) )
   ```

   The left-hand expansion is the analytic series
   $-(1 - 2S + 2S^2 - 2S^3)$ at $S=2^{-8}$, recovered term by term,
   which is a useful check that the routine is right. The shifts are
   symmetrically rounded: a bare arithmetic shift floors, so its error
   has mean $-\tfrac12$ LSB, and applied at a boundary cell for 800,000
   steps that is a drift of 1.5 A — indistinguishable from the
   instability this scheme gets accused of.

The turn-on envelope is a staircase of octaves for the same reason: a
raised cosine needs a multiplier.

## Why the source amplitude is half an A

**The encoder's anti-windup clamp is the whole stability story**, and it
took a bisection matrix to establish that.

Inside the clamp the noise shaping stops working: the quantisation error
is no longer pushed towards Nyquist, it goes white, and the
never-drained state accumulators integrate its low-frequency part
without bound. A partially reflecting interface raises the local field,
and at full source amplitude that is enough to reach the clamp.

Measured on this geometry at $S=1/64$ over 400,000 steps:

| source | encoder saturation | max \|a\| |
|---|---|---|
| 1 A | 26 % | 26.5 A |
| **1/2 A** | **0 %** | **0.41 A** |

Reflection strength only matters because it sets the local peak:
$R = 0.015$ was stable and $R \ge 0.17$ was not, power-of-two
coefficient or otherwise. There is no instability in the scheme; there
is a headroom budget. **The run report prints the saturation count, and
a non-zero value invalidates everything downstream of it.**

Three wrong hypotheses were tested and discarded on the way to that:
that the absorbing boundary was at fault (it is the cure — a uniform
grid with ABCs was the only stable case *before* the amplitude was
reduced), that the dielectric interface trapped noise the ABC could not
remove, and that the non-power-of-two coefficient was to blame. Each one
was plausible, and each was answered by measurement rather than
argument.

## Verification

Four layers, in increasing scope. **The first two need no simulator and
no hardware.**

1. **Encoder algebra** — vectors covering both signs, the saturation
   boundary and the anti-windup boundary, generated by
   `golden/enc_vectors.c` and replayed against the RTL. Widths come from
   `build/params.vh`, so a unit test cannot pass for a word length the
   solver no longer uses.

2. **FSM sequencing and BRAM read latency** — `golden/fsm_check.py`
   replays the state machine cycle by cycle in Python, modelling the
   two-cycle read latency explicitly, and compares against the C
   reference. This is the detail most likely to be wrong and least
   likely to look wrong: an off-by-one reads a stale neighbour and the
   solver still produces a perfectly plausible travelling wave at a
   slightly wrong speed. It also *counts* the cycles per step, which is
   where the link budget below comes from.

3. **The whole solver** — `sim/tb_fdtd1d_core.v` compares RTL against C
   step by step. Bit-exact, no tolerance.

4. **Framing** — `sim/tb_top_fdtd1d.v` decodes the serial line the way
   the host does and asserts one frame per step with a contiguous step
   byte, in diagnostic mode so the payload is non-zero, and checks that
   the 24-bit payload sign-extends.

Layers 2–4 run a **64-cell grid at $S=1/16$**, not the hardware's 512
cells at $S=1/256$. That is arithmetic, not convenience: at the hardware
parameters the wave needs 90,112 steps to reach the probe and each step
is 7,167 cycles, so the first interesting sample arrives 600 million
simulated cycles in. The small configuration crosses the same distance
in a few thousand steps while exercising every path that is new in 1D.
The two configurations differ only in the generated parameter file.

## The generated parameter file

`build/params.vh` is written by the C golden model and read by the RTL,
the simulation, the synthesis **and the host analysis scripts**. It
carries not only the constants but the boundary-coefficient expressions
themselves and the ROM paths, so the hardware literally evaluates shift
chains that the reference program chose.

In the 2D project, five of the seven bugs that cost real time were one
number written down in two places which then drifted.

## Protocol

Host → board, single bytes: `R` reset, `G` run, `S` stop, `D`
diagnostic (report the source sample instead of the field), `F` field,
`V` probe the vacuum cell, `E` probe the dielectric cell.

Board → host, one **6-byte** frame per completed step:

```
[0] 0xA5          sync marker
[1] symbol        int8, one of -1, 0, +1
[2] state[23:16]  int24 big-endian: the accumulator a
[3] state[15:8]     field value = a * A / M
[4] state[7:0]
[5] step low      step_count[7:0], +1 every frame
```

Six bytes, not the 2D core's five: max\|a\| here is 88,064, which does
not fit 16 bits, and truncating it would end the bit-exactness claim the
project exists to make.

The solver **stalls until its frame has gone out**, so one frame is one
step exactly. One step is 7,167 cycles = 265 µs at 27 MHz and a frame is
521 µs at 115200 baud, so the link is the bottleneck and the stall costs
nothing. A full 800,000-step run takes about 7 minutes.

`led0` is a 1 Hz heartbeat; `led1` blinks while frames are leaving the
chip, so a stalled core is visible without a host.

## Quick start

```bash
source ~/fpga-tools/oss-cad-suite/environment

make sim          # four verification layers, all must pass
make all          # synthesise, place, route, pack
make flash        # program to SRAM
make diag         # check the ROMs initialised on the board (~1 s)
make capture      # capture the probe stream (~10 min)
make thg          # harmonic analysis (Python; tested without a board)
make spectrum     # the same, in Octave
```

and for the paper's figures and tables:

```bash
make revision                     # error-budget runs and tables (~25 min)
make figures IN=fpga1d_state.txt  # doc/thg_hardware.pdf, doc/fig_budget.pdf
make fixed-compare                # resource table: ternary vs fixed point
make fixed-pnr                    # fixed point + DSP, post-route
```

The original four-point sweep figure, `doc/thg_convergence.pdf`, is
still produced by `make sweep-c` then `make thg-figure`, but it
illustrates the withdrawn optimum and is superseded by `fig_budget`.

`make diag` is not optional after a change to the build. A source stuck
at a constant drives the field one way for ever, the encoder never has
reason to emit −1, and the state climbs until it pins — which looks
exactly like the instability the scheme gets accused of.

Requires `gcc`, `iverilog`, the oss-cad-suite, Octave with
`instrument-control`, and Python with `pyserial`, `numpy`, `matplotlib`.

## Layout

```
rtl/
  top_fdtd1d_hw.v    synthesis top; includes build/params.vh
  top_fdtd1d.v       UART protocol, 6-byte framing, LEDs
  fdtd1d_core.v      the solver: memories, ROMs, FSM, Mur walls;
                     -DFDTD_FIXED builds the conventional fixed-point baseline
  tern_encode.v      the noise-shaped encoder (combinational)
  top_echo.v         bisection: UART echo only
  top_blast.v        bisection: frame sender with a timer for the solver
  uart_rx.v uart_tx.v
sim/                 three self-checking testbenches
golden/              C reference model, encoder vectors, FSM replay,
                     revision_runs.sh (the error-budget runs),
                     gowin_census.py (resource table for fixed-compare)
host/                capture, harmonic analysis, figure, raw byte dump,
                     revision_analyse.py (the revision's tables)
                     plot_hardware.py, plot_budget.py (the paper's data
                     figures; `make figures` writes both into doc/)
constr/              pin and timing constraints
```

## Things that cost time, recorded so they do not cost it again

Every one of these produced output that looked entirely plausible.

- **Reading a serial port one byte at a time loses bytes, silently.**
  The capture called `fread(s,1)` to hunt for the sync marker and
  `fread(s,5)` for the payload: two calls per frame, ~3800 per second.
  Octave's per-call overhead is then comparable to the time the driver
  buffer takes to fill, and any hiccup overruns it. The symptom is not a
  clean failure — the reader resynchronises, the capture completes, the
  record still looks like a field, and roughly 9 % of the frames are
  quietly corrupt. Those frames then dominate the min, the max and any
  period estimated from zero crossings, which is how a **working board
  was reported as faulty**: `VERDICT: FAIL -- wrong amplitude`, measured
  on the corrupted samples. The 2D core got away with it at 5 bytes per
  frame; 6 bytes is 19 % more line rate and it did not. The capture now
  pulls whole blocks off the port and parses them in memory — one read
  per ~1000 frames — and reports loss as a *rate*, aborting early when
  it exceeds 1 %.

  The giveaway, when it was finally measured rather than argued about,
  was that every state value in a clean `make raw` dump was an exact
  multiple of 455 = round(MC/2.25), the dielectric coefficient, with
  consecutive frames differing by exactly ±455 — the 5-way select firing
  with d = ±1. Nothing but a correct E update produces that.

- **A verification check that could not fail correctly.** The multiplier
  census was `grep -c "MULT9X9|..." on the yosys JSON. A yosys netlist
  contains both the design and BLACKBOX DECLARATIONS for every primitive
  in the target cell library, so that grep returned 4 on a design
  containing no multipliers at all, and the build failed on its own
  headline claim. A check that cannot distinguish "the claim is false"
  from "the claim is true" is worse than no check, because it gets
  believed. The census now walks modules → cells → type, which counts
  instances only. It also must *not* flag plain `ALU`: on Gowin that is
  the ordinary carry chain and the design uses hundreds of them. Only
  `ALU54D` is the DSP.

- **A diagnostic that fails on working hardware.** `make diag` compared
  the captured source against its full amplitude, but the turn-on
  envelope is a staircase of octaves needing `ENV_SHIFT0` whole source
  periods to get there — so any capture short enough to be practical saw
  amplitude `SRC>>8` and reported FAIL. Diagnostic mode now reports the
  **raw ROM sample, before the envelope**, which is what the check is
  actually asking about: did the ROM initialise in the bitstream.

- **A build that looked hung.** `make all` depends on `build/params.vh`,
  and regenerating it ran the entire 800,000-step solve — 410 million
  cell updates — before yosys could start, on every build. Nothing in
  `params.vh` or either ROM depends on the time loop. `--params` writes
  them and stops, in 3 ms; `make ref` still does the full run, because
  the measured numbers need it.

- **Two adjacent strings joined by a line continuation concatenate in
  Octave only INSIDE brackets.** `printf("a" ... \n "b", x)` is a parse
  error; `error(["a" ... \n "b"], x)` is fine. Octave 6 reports the
  former as nothing more useful than `error: source: error sourcing
  file`, with no line number, which is why it is worth knowing. The
  project now also ships `host/thg_analyse.py`, a Python twin of the
  spectrum script that can be tested without a board or an Octave
  install.

- **C string concatenation is not Verilog.** `$display("a" "b")` is a
  syntax error, not an implicit concatenation. Six instances across the
  testbenches.

- **A per-bin amplitude is the wrong measure of a noise floor.** In a
  coherent normalisation a broadband component's per-bin reading falls
  as $1/\sqrt{N}$. Holding the number of *periods* fixed across an
  $S$-sweep does not hold $N$ fixed — at constant physical time $T=NS$,
  $N$ grows as $1/S$ — so the floor appeared to fall by a factor of 2.9
  across three octaves against an expected artefact factor of 2.8. The
  entire apparent improvement was the longer record, and it inverted the
  conclusion: the noise actually *rises*. Integrate over a band of fixed
  physical width.

- **A truncated phase accumulator in a nonlinear medium.** See above.
  The symptom was non-monotonic in the ROM depth, which is what gave it
  away.

- **Comparing the wrong two columns.** The probe record carries both the
  vacuum and dielectric probes and both the ternary and float fields.
  Comparing the ternary state in the vacuum against the float in the
  dielectric produced a convincing, entirely fictitious "+31 %
  $S$-independent gain error" and an apparent phase walk to −0.77
  correlation. With the matched pair the correlation is +0.999.

- **An analysis window opened before the transient left.** Cutting to
  the wave's arrival is not enough; the switch-on transient needs a
  further domain transit to be absorbed. Same build, 42 dB apparent
  $2f_0$ suppression at 400,000 steps and 92 dB at 800,000.

- **A bare arithmetic shift floors.** Its error has mean −½ LSB, which
  at a boundary cell over 800,000 steps is a drift of 1.5 A. Round the
  magnitude and restore the sign.

- **A bare integer literal is unsigned in Verilog**, and one unsigned
  operand makes the whole expression unsigned, after which `>>>` is a
  logical shift and every negative operand comes back wrong. The
  rounding constant is written `32'sd1`.

Carried over from the 2D project and still true here: `fread` returns
`uint8` and Octave saturates within the class instead of promoting, so
cast to `double` on read; a script-local `safe_close` goes out of scope
before `onCleanup` runs and leaves the port open; `flash-persist` erases
SRAM and leaves the device unconfigured until it reboots; a Make target
that does not depend on its parameters produces byte-identical
bitstreams across a sweep; `.DEFAULT_GOAL` must be set explicitly.

## License

MIT.
