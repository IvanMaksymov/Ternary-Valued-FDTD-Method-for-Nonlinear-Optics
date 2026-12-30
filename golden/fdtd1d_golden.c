/* ====================================================================
 * fdtd1d_golden.c -- 1D ternary FDTD, nonlinear half space.
 *
 *   geometry    vacuum (eps = 1)  |  Kerr dielectric (eps = 2.25)
 *   boundaries  first-order Mur, both ends
 *   physics     instantaneous Kerr,  eps_eff = eps_r (1 + beta (E/A)^2)
 *   purpose     third-harmonic generation = degenerate four-wave mixing
 *
 * This file is the SINGLE SOURCE OF TRUTH for the hardware.  It writes
 *
 *     build/params.vh      every geometric and fixed-point constant,
 *                          AND the boundary-coefficient expressions
 *                          themselves, as Verilog macros
 *     build/sine_lut.hex   the source ROM
 *     build/rom.hex        the Kerr coefficient ROM
 *
 * so the RTL, the simulation and the host analysis cannot hold a
 * different opinion about any number.  In the 2D project five of the
 * seven bugs that cost real time were one number written in two places.
 *
 * ------------------------------------------------------------------
 * FOUR THINGS HERE LOOK LIKE THEY NEED A MULTIPLIER.  NONE DOES.
 *
 * 1. eps != 1.  The electric update is  a += (MC/eps) * d  and MC/2.25
 *    is neither an integer nor a shift.  But d is the difference of two
 *    TERNARY symbols, so d is in {-2,-1,0,+1,+2}: five values.  The
 *    product is a select among {-2C, -C, 0, +C, +2C}, i.e. a 5-way
 *    multiplexer over one constant and its single left shift.
 *
 * 2. The Kerr nonlinearity.  eps_eff depends on E^2, and squaring the
 *    state is a real multiply.  Instead the coefficient C = MC/eps_eff
 *    is read from a 2 x 64 ROM indexed by the top NL_BITS of |a| --
 *    which is how it would be built on an FPGA anyway -- and feeds the
 *    same 5-way select.
 *
 * 3. The Mur boundary.  Its coefficient (S-1)/(S+1) is irrational in
 *    binary, and at the right-hand wall, which sits INSIDE the
 *    dielectric, the matched coefficient carries a factor 4/3.  Both
 *    are expanded here into a canonical signed-digit sum of at most
 *    MUR_TERMS signed power-of-two terms and EMITTED AS A VERILOG
 *    MACRO.  The hardware evaluates shift-add chains whose shift
 *    amounts this program chose.
 *
 * 4. The turn-on envelope.  A raised cosine needs a multiply, so the
 *    envelope here is a staircase of octaves: the source sample is
 *    right-shifted by ENV_SHIFT0 and the shift decrements once per
 *    source period.  One variable shift at one cell, and the ramp is
 *    smooth enough that the broadband turn-on transient stays 50 dB
 *    below the drive line.
 *
 * EVERY ARITHMETIC OPERATION ON THE TERNARY PATH IS AN ADD, A SUBTRACT,
 * A CONSTANT SHIFT OR A SELECT.  The floating-point reference below is
 * a separate, parallel computation used only for comparison; no value
 * ever crosses from it into the ternary state.
 *
 * ------------------------------------------------------------------
 * WHY THE SOURCE AMPLITUDE IS HALF AN A, AND NOT ONE.
 *
 * At full amplitude a partially reflecting interface lifts the local
 * field past the encoder's anti-windup clamp.  Inside the clamp the
 * noise shaping stops working: the quantisation error is no longer
 * pushed towards Nyquist, it goes white, and the never-drained state
 * accumulators integrate the low-frequency part of it without bound.
 * Measured, at S = 1/64 on this geometry: with a source of 1 A the
 * encoder saturates on 26 % of calls and |a| reaches 26 A; at 1/2 A
 * saturation is 0 % and |a| stays at 0.41 A.  Reflection strength is
 * what sets the local peak, so R = 0.015 is stable and R >= 0.17 is
 * not -- which is why a uniform grid with an absorbing boundary was the
 * only stable case before the amplitude was reduced.  There is no
 * instability in the scheme; there is a headroom budget, and this is
 * it.  The run report below prints the saturation count, and a
 * non-zero value invalidates everything downstream of it.
 * ==================================================================== */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* ---------------- revision experiments (all off by default) --------
 * None of these changes the shipped computation unless defined.
 *
 *  -DFIXED_BASELINE  also run a CONVENTIONAL fixed-point solver on the
 *                    same grid: full state words exchanged between
 *                    cells and one genuine product per E update,
 *                        xH[i] += srs(xE[i+1]-xE[i], M_LOG-MC_LOG)
 *                        xE[i] += srs(C(|xE|) * (xH[i]-xH[i-1]), M_LOG)
 *                    with the SAME coefficient ROM, source and Mur
 *                    chains as the ternary solver.  Its probe value is
 *                    appended as an 8th column of the probe record.
 *                    With -DFIXED_DUMP the per-step dump carries the
 *                    fixed-point state instead of the ternary one, which
 *                    is what the FDTD_FIXED variant of the RTL is
 *                    checked against (`make sim-core-fixed`).
 *  -DBETA_NUM=0      the linear control (beta = 0).
 *  -DFLOAT_ROM       the float reference reads its Kerr index from the
 *                    same 64-bucket table as the ternary ROM.
 *  -DFLOAT_DC=D      start the float reference with a uniform static
 *                    field D (units of A): the DC-injection test.
 *  -DESEED=k         start every encoder from a seeded pseudo-random
 *                    error state, changing the dither, not the physics.
 * ------------------------------------------------------------------ */

/* ---------------- geometry ---------------- */
#ifndef NX
#define NX 512                  /* cells; power of two for bit-concat addressing */
#endif
#ifndef XI
#define XI (NX/2)               /* first cell of the dielectric */
#endif

/* ---------------- fixed point ---------------- */
#ifndef M_LOG
#define M_LOG 18                /* M  = 2^M_LOG state units per symbol */
#endif
#ifndef MC_LOG
#define MC_LOG 10               /* MC = 2^MC_LOG, so S = 2^(MC_LOG-M_LOG) */
#endif

/* State / error word width.  tern_encode needs room for the anti-windup
 * bound +/-2M with a sign bit, so W >= M_LOG + 3. */
#ifndef W_BITS
#define W_BITS (M_LOG + 3)
#endif

/* ---------------- material ---------------- */
#ifndef EPS_NUM                 /* eps_r = EPS_NUM / EPS_DEN */
#define EPS_NUM 9
#endif
#ifndef EPS_DEN
#define EPS_DEN 4
#endif
#ifndef BETA_NUM                /* eps_eff = eps_r (1 + beta (E/A)^2) */
#define BETA_NUM 8
#endif
#ifndef BETA_DEN
#define BETA_DEN 4
#endif
#ifndef NL_BITS
#define NL_BITS 6               /* ROM address bits on |a| */
#endif

/* ---------------- source ---------------- */
/* Vacuum wavelength in cells.  MUST BE A POWER OF TWO, so that the
 * number of steps per source period, LAMBDA * 2^(M_LOG-MC_LOG), is also
 * a power of two.  The source ROM index is then an exact prescaled
 * counter: there is no phase accumulator, no phase truncation, and no
 * DDS spurs.  Truncating a phase accumulator instead puts a periodic
 * sawtooth on the source amplitude, and in a Kerr medium that mixes
 * with the pump and fills the EVEN harmonic bins -- which a
 * centrosymmetric chi(3) must leave empty, so it destroys the one free
 * correctness check the physics gives us.  Measured at LUT_LOG = 10,
 * 12, 14 with a truncated 24-bit phase: 2f0 at 33.9, 54.4, 35.4 dB
 * below the pump, non-monotonic, because whether a spur lands near 2f0
 * is an accident of gcd(PHASE_INC, 2^k).  With the exact counter the
 * only distortion left is a zero-order hold, whose images sit at
 * LUT_N * f0 and whose in-band error is nil. */
#ifndef LAMBDA
#define LAMBDA 64
#endif
#ifndef SRC_X
#define SRC_X 32                /* source cell, in the vacuum */
#endif
#ifndef PROBE_V
#define PROBE_V 128             /* probe in the vacuum */
#endif
#ifndef PROBE_D
#define PROBE_D 384             /* probe inside the dielectric */
#endif
#ifndef SRC_AMP_NUM             /* source amplitude in units of A */
#define SRC_AMP_NUM 1
#endif
#ifndef SRC_AMP_DEN
#define SRC_AMP_DEN 2
#endif
#ifndef ENV_SHIFT0              /* octaves of turn-on ramp */
#define ENV_SHIFT0 8
#endif
#ifndef LUT_LOG
#define LUT_LOG 10              /* source ROM depth, 2^LUT_LOG samples/period */
#endif
#ifndef NSTEP
#define NSTEP 800000
#endif

/* Right boundary: 0 = use the vacuum coefficient at both ends,
 *                 1 = match the right wall to the local index.
 * Settled by measurement; see the README. */
#ifndef MUR_MATCH_R
#define MUR_MATCH_R 1
#endif

#define M      (1L << M_LOG)
#define MC     (1L << MC_LOG)
#define NL_N   (1 << NL_BITS)
#define LUT_N  (1 << LUT_LOG)
#define S_REAL ((double)MC / (double)M)

/* steps per source period = LAMBDA / S, and the ROM holds LUT_N
 * samples of one period, so each sample is held for 2^PRESCALE_LOG
 * steps.  Both factors are powers of two by construction. */
#define STEPS_PER_PERIOD_LOG (LAMBDA_LOG + M_LOG - MC_LOG)
#define PRESCALE_LOG         (STEPS_PER_PERIOD_LOG - LUT_LOG)

/* Output directory for the generated files.  The simulation builds a
 * SECOND, much smaller configuration into its own directory, because a
 * bit-exact comparison at the hardware parameters would need ~100,000
 * steps -- some 700 million simulated cycles -- before the wave even
 * reaches the probe.  The RTL finds the ROMs through the FDTD_*_PATH
 * macros emitted below, so both configurations coexist. */
#ifndef BUILD_DIR
#define BUILD_DIR "build"
#endif
#define BPATH(f) BUILD_DIR "/" f

#define MUR_TERMS 5

/* log2(LAMBDA), checked at startup */
#define LAMBDA_LOG ( (LAMBDA)==8?3 : (LAMBDA)==16?4 : (LAMBDA)==32?5 : \
                     (LAMBDA)==64?6 : (LAMBDA)==128?7 : (LAMBDA)==256?8 : -1 )

/* ---------------- diagnostics ---------------- */
static long max_abs_a = 0, max_abs_v = 0, max_abs_e1 = 0, max_abs_d = 0;
static long n_sat = 0, n_wind = 0, n_call = 0, nl_clip = 0;

#define TRACK(var,val) do{ long _t=(val); if(_t<0)_t=-_t; \
                           if(_t>(var))(var)=_t; }while(0)

/* ====================================================================
 * srs -- symmetric rounded shift right.
 *
 * Both the boundary update and the envelope need a scaled copy of a
 * signed word.  A bare arithmetic shift FLOORS, so its error has mean
 * -1/2 LSB; applied every step at a boundary cell for 800,000 steps
 * that is a drift of 400,000 LSB, or 1.5 A, which would look exactly
 * like the instability this design was just cleared of.  Rounding the
 * magnitude and restoring the sign makes the error zero-mean.
 *
 * The Verilog macro `SRS in build/params.vh is this function, written
 * out as an expression; the two agree on every operand by construction.
 * ==================================================================== */
static inline long srs(long v, int n)
{
    long h;
    if (n <= 0) return v << (-n);
    h = 1L << (n - 1);
    return (v >= 0) ? ((v + h) >> n) : -(((-v) + h) >> n);
}

/* ====================================================================
 * canonical signed-digit expansion of a real coefficient
 *
 * Greedily writes c as a sum of at most K terms  sign_j * 2^(-sh_j).
 * For the vacuum Mur coefficient this reproduces the analytic series
 *     (S-1)/(S+1) = -(1 - 2S + 2S^2 - 2S^3 + ...)
 * term by term, which is a useful check that the routine is right.
 * ==================================================================== */
typedef struct { int n; int sh[MUR_TERMS]; int sg[MUR_TERMS]; } csd_t;

static void csd_expand(double c, int K, csd_t *o)
{
    double r = c;
    int j;
    o->n = 0;
    for (j = 0; j < K; j++) {
        double m = fabs(r);
        int    sgn = (r > 0) ? 1 : -1;
        int    k;
        if (m < 1e-12) break;
        k = (int)floor(-log2(m));
        if (k < 0) k = 0;
        if (k > 30) break;
        if (fabs(m - ldexp(1.0, -k)) > fabs(m - ldexp(1.0, -(k+1)))) k++;
        o->sh[o->n] = k;
        o->sg[o->n] = sgn;
        o->n++;
        r -= sgn * ldexp(1.0, -k);
    }
}

static double csd_value(const csd_t *c)
{
    double v = 0.0; int j;
    for (j = 0; j < c->n; j++) v += c->sg[j] * ldexp(1.0, -c->sh[j]);
    return v;
}

static long csd_apply(const csd_t *c, long d)
{
    long acc = 0; int j;
    for (j = 0; j < c->n; j++) acc += c->sg[j] * srs(d, c->sh[j]);
    return acc;
}

/* Emit the expansion as a Verilog macro body: "( - `SRS(d,0) + ... )" */
static void csd_emit(FILE *f, const char *name, const csd_t *c)
{
    int j;
    fprintf(f, "`define %s(d) (", name);
    for (j = 0; j < c->n; j++)
        fprintf(f, " %s `SRS(d,%d)", c->sg[j] > 0 ? "+" : "-", c->sh[j]);
    fprintf(f, " )\n");
}

/* ====================================================================
 * the encoder -- bit-identical to the 2D core
 *
 *   v  = x + (3 e1 - e2) >> 1          N(z) = (1 - z^-1)(1 - z^-1/2)
 *   s  = clamp(round(v/M), -1, +1)
 *   e1 = clamp(v - sM, -2M, +2M),  e2 = old e1
 *
 * The >> 1 is an arithmetic shift here and in the RTL, so both make the
 * same one-unit choice on negative operands.  Rounding it instead would
 * change the realised feedback coefficients by one fixed-point unit and
 * the two symbol streams would separate within a few thousand steps.
 * ==================================================================== */
static inline int tern_encode(long x, long *e1, long *e2)
{
    long v, s;
    /* The feedback divide by two uses the SYMMETRIC rounded shift, not
     * a bare `>>`.  An arithmetic shift floors toward minus infinity,
     * which makes the encoder asymmetric under x -> -x by one state
     * unit whenever (3e1 - e2) is odd.  The accumulator is never
     * drained, so that one-unit asymmetry integrates into a DC offset
     * on the state, and a DC offset mixes with the pump through the
     * Kerr term to put a deterministic line in the even-harmonic bins
     * -- the very bins the scheme uses as a symmetry check.  srs()
     * keeps s(-x) = -s(x) exactly.  See the note in tern_encode.v: the
     * RTL must make the identical choice or the streams diverge. */
    v = x + srs((3 * (*e1)) - (*e2), 1);
    TRACK(max_abs_v, v);
    if (v >= 0) s =  (v + M / 2) >> M_LOG;
    else        s = -((-v + M / 2) >> M_LOG);
    if (s >  1) { s =  1; n_sat++; }
    if (s < -1) { s = -1; n_sat++; }
    *e2 = *e1;
    *e1 = v - s * M;
    TRACK(max_abs_e1, *e1);
    if (*e1 >  2*M) { *e1 =  2*M; n_wind++; }
    if (*e1 < -2*M) { *e1 = -2*M; n_wind++; }
    n_call++;
    return (int)s;
}

/* ====================================================================
 * coefficient ROM:  C = round(MC / eps_eff)
 *
 * rom[0][*] is the vacuum: flat at MC, which is a power of two, so the
 * vacuum cells could have used a shift.  They go through the same ROM
 * and the same 5-way select anyway -- one datapath, no special case,
 * and the material becomes a property of the address rather than of the
 * logic.
 * ==================================================================== */
static long   rom[2][NL_N];
static double eps_realised[2][NL_N];

static void build_rom(void)
{
    int k;
    const double eps_r = (double)EPS_NUM / (double)EPS_DEN;
    const double beta  = (double)BETA_NUM / (double)BETA_DEN;

    for (k = 0; k < NL_N; k++) {
        double u  = (k + 0.5) / (double)NL_N;   /* |E|/A for this bucket */
        double e2 = eps_r * (1.0 + beta * u * u);
        rom[0][k] = lround((double)MC / 1.0);
        rom[1][k] = lround((double)MC / e2);
        eps_realised[0][k] = (double)MC / (double)rom[0][k];
        eps_realised[1][k] = (double)MC / (double)rom[1][k];
    }
}

/* ROM address from the state: |a| = M (field = A) lands at the top of
 * the table, larger fields clamp.  A plain shift of the magnitude. */
static inline int nl_index(long a)
{
    long m = (a < 0) ? -a : a;
    long i = m >> (M_LOG - NL_BITS);
    if (i >= NL_N) { i = NL_N - 1; nl_clip++; }
    return (int)i;
}

/* C * d for d in [-2,+2], written as the 5-way select the RTL uses. */
static inline long cmul(long c, int d)
{
    switch (d) {
        case -2: return -(c << 1);
        case -1: return -c;
        case  0: return 0;
        case  1: return c;
        default: return  (c << 1);
    }
}

/* ---------------- source ROM ---------------- */
static long sine_lut[LUT_N];

static void build_lut(void)
{
    const long SRC = (long)((double)MC * SRC_AMP_NUM / SRC_AMP_DEN);
    int k;
    for (k = 0; k < LUT_N; k++)
        sine_lut[k] = lround((double)SRC
                             * sin(2.0 * M_PI * (double)k / (double)LUT_N));
}

/* ====================================================================
 * fields
 * ==================================================================== */
static signed char sE[NX], sH[NX];
static long aE[NX], aH[NX];
static long e1E[NX], e2E[NX], e1H[NX], e2H[NX];
static unsigned char mat[NX];           /* 0 vacuum, 1 dielectric */

static double fE[NX], fH[NX];           /* floating-point reference */
#ifdef FIXED_BASELINE
static long xE[NX], xH[NX];             /* conventional fixed point */
#endif

/* ====================================================================
 * generated build files
 * ==================================================================== */
static void write_params(const char *path, const csd_t *mL, const csd_t *mR)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); exit(1); }

    fprintf(f, "// GENERATED by golden/fdtd1d_golden.c -- do not edit.\n");
    fprintf(f, "// Every number the hardware, the simulation and the host\n");
    fprintf(f, "// analysis use comes from here, so they cannot disagree.\n\n");

    fprintf(f, "`define FDTD_LUT_PATH  \"%s\"\n", BPATH("sine_lut.hex"));
    fprintf(f, "`define FDTD_ROM_PATH  \"%s\"\n", BPATH("rom.hex"));
    fprintf(f, "`define FDTD_NX        %d\n", NX);
    fprintf(f, "`define FDTD_XI        %d\n", XI);
    fprintf(f, "`define FDTD_M_LOG     %d\n", M_LOG);
    fprintf(f, "`define FDTD_MC_LOG    %d\n", MC_LOG);
    fprintf(f, "`define FDTD_W         %d\n", W_BITS);
    fprintf(f, "`define FDTD_NL_BITS   %d\n", NL_BITS);
    fprintf(f, "`define FDTD_LUT_LOG   %d\n", LUT_LOG);
    fprintf(f, "`define FDTD_PRESCALE_LOG %d\n", PRESCALE_LOG);
    fprintf(f, "`define FDTD_SPP_LOG   %d\n", STEPS_PER_PERIOD_LOG);
    fprintf(f, "`define FDTD_SRC_X     %d\n", SRC_X);
    fprintf(f, "`define FDTD_PROBE_V   %d\n", PROBE_V);
    fprintf(f, "`define FDTD_PROBE_D   %d\n", PROBE_D);
    fprintf(f, "`define FDTD_ENV_SHIFT0 %d\n", ENV_SHIFT0);
    fprintf(f, "`define FDTD_NSTEP     %ld\n", (long)NSTEP);
    fprintf(f, "`define FDTD_LAMBDA    %d\n", LAMBDA);
    fprintf(f, "\n");

    /* srs(), as an expression.  n is always a literal at the call sites
     * the macros below generate, so every shift is constant and no
     * barrel shifter is inferred. */
    fprintf(f,
      "// symmetric rounded shift right -- the Verilog form of srs() in\n"
      "// golden/fdtd1d_golden.c.  n is always a literal here, so the\n"
      "// shift is constant and nothing but adds and selects remain.\n"
      "// The rounding constant is written 32'sd1, not 1: a bare integer\n"
      "// literal is UNSIGNED, and one unsigned operand makes the whole\n"
      "// addition unsigned, after which >>> is a logical shift and every\n"
      "// negative operand comes back wrong.\n"
      "`define SRS(v,n) ( (n) == 0 ? (v) \\\n"
      "                 : ( (v) >= 0 ?  ((( (v)) + (32'sd1 <<< ((n)-1))) >>> (n)) \\\n"
      "                              : -(((-(v)) + (32'sd1 <<< ((n)-1))) >>> (n)) ) )\n\n");

    fprintf(f, "// Mur-1 boundary coefficients, canonical signed digit.\n");
    fprintf(f, "// left  wall: exact %.12f  realised %.12f\n",
            (S_REAL - 1.0)/(S_REAL + 1.0), csd_value(mL));
    fprintf(f, "// right wall: exact %.12f  realised %.12f\n",
            (S_REAL/sqrt((NX-1 >= XI && MUR_MATCH_R)
                         ? (double)EPS_NUM/EPS_DEN : 1.0) - 1.0)
          / (S_REAL/sqrt((NX-1 >= XI && MUR_MATCH_R)
                         ? (double)EPS_NUM/EPS_DEN : 1.0) + 1.0),
            csd_value(mR));
    csd_emit(f, "FDTD_MUR_L", mL);
    csd_emit(f, "FDTD_MUR_R", mR);

    fclose(f);
}

static void write_hex(const char *path, const long *v, int n, int words)
{
    FILE *f = fopen(path, "w");
    int k;
    if (!f) { perror(path); exit(1); }
    for (k = 0; k < n; k++) fprintf(f, "%0*lx\n", words, v[k] & 0xffffL);
    fclose(f);
}

/* ==================================================================== */
int main(int argc, char **argv)
{
    long n;
    int  i;
    FILE *fp = NULL, *pf = NULL, *df = NULL;

    const long   SRC   = (long)((double)MC * SRC_AMP_NUM / SRC_AMP_DEN);
    const double eps_r = (double)EPS_NUM / (double)EPS_DEN;
    const double beta  = (double)BETA_NUM / (double)BETA_DEN;

    /* Boundary coefficients.  The left wall is in the vacuum.  The right
     * wall sits inside the dielectric, where the local Courant number is
     * S/n, not S; its matched coefficient therefore carries a factor
     * 4/3 for n = 3/2 and is not a shift at all.  csd_expand turns both
     * into shift-add chains and write_params emits them as the macros
     * the RTL evaluates. */
    const double nR = (MUR_MATCH_R && (NX-1 >= XI)) ? sqrt(eps_r) : 1.0;
    const double SL = S_REAL,  SR = S_REAL / nR;
    const double murL_exact = (SL - 1.0) / (SL + 1.0);
    const double murR_exact = (SR - 1.0) / (SR + 1.0);
    csd_t murL, murR;

    int  env_shift = ENV_SHIFT0;
    long aE0_prev = 0, aE1_prev = 0, aEn_prev = 0, aEn1_prev = 0;
    double fE0_prev = 0, fE1_prev = 0, fEn_prev = 0, fEn1_prev = 0;

    /* "--params" is a mode, not a file name: opening it here used to
     * leave an empty file called --params in the working directory. */
    if (argc > 1 && strcmp(argv[1], "-") && strcmp(argv[1], "--params")) {
        fp = fopen(argv[1], "w"); if (!fp) { perror("open"); return 1; } }
    if (argc > 2 && strcmp(argv[2], "-")) {
        pf = fopen(argv[2], "w"); if (!pf) { perror("open"); return 1; } }
    if (argc > 3 && strcmp(argv[3], "-")) {
        df = fopen(argv[3], "w"); if (!df) { perror("open"); return 1; } }

    if (W_BITS < M_LOG + 3 || W_BITS <= 16 || W_BITS >= 24) {
        fprintf(stderr, "W = %d is outside the range the RTL's"
                " sign-extensions assume (M_LOG+3 <= W, 16 < W < 24).\n"
                "A replication count of zero is a Verilog syntax error,"
                " not a wrong answer, so this is caught here.\n", W_BITS);
        return 1;
    }
    if (ENV_SHIFT0 > 8) {
        fprintf(stderr, "ENV_SHIFT0 = %d exceeds 8; srs_var() in the RTL"
                " enumerates shifts 0..8 only.\n", ENV_SHIFT0);
        return 1;
    }
    if (LAMBDA_LOG < 0) {
        fprintf(stderr, "LAMBDA = %d is not a power of two between 8 and 256;"
                " the source ROM index would need a truncated phase"
                " accumulator.  See the comment at LAMBDA.\n", LAMBDA);
        return 1;
    }
    if (PRESCALE_LOG < 0) {
        fprintf(stderr, "LUT_LOG = %d exceeds log2(steps per period) = %d:"
                " the ROM is finer than the source period.\n",
                LUT_LOG, STEPS_PER_PERIOD_LOG);
        return 1;
    }
    csd_expand(murL_exact, MUR_TERMS, &murL);
    csd_expand(murR_exact, MUR_TERMS, &murR);

    build_rom();
    build_lut();

    write_params(BPATH("params.vh"), &murL, &murR);
    write_hex(BPATH("sine_lut.hex"), sine_lut, LUT_N, 4);
    {   long flat[2*NL_N]; int k;
        for (k = 0; k < NL_N; k++) flat[k]        = rom[0][k];
        for (k = 0; k < NL_N; k++) flat[NL_N + k] = rom[1][k];
        write_hex(BPATH("rom.hex"), flat, 2*NL_N, 4);
    }

    /* --params writes the generated files and stops.
     *
     * `make all` depends on build/params.vh, and regenerating it used to
     * mean running the whole 800,000-step solve -- 410 million cell
     * updates -- before yosys could start, every single time.  Nothing
     * in params.vh, the source ROM or the coefficient ROM depends on the
     * time loop: they are all functions of the compile-time parameters.
     * The measured quantities in the report below DO need the run, so
     * `make ref` still does it. */
    if (argc > 1 && !strcmp(argv[1], "--params")) {
        printf("# grid %d cells, interface at %d, eps = 1 | %.4f,"
               " Kerr beta %.4f\n", NX, XI, eps_r, beta);
        printf("# M = 2^%d, MC = 2^%d, S = %.6g = 1/%d, OSR ~ %.0f\n",
               M_LOG, MC_LOG, S_REAL, (int)(1.0/S_REAL), 1.11/S_REAL);
        printf("# lambda %d cells = 2^%d = %ld steps/period EXACTLY;"
               " ROM %d samples held %ld steps each\n",
               LAMBDA, STEPS_PER_PERIOD_LOG, 1L << STEPS_PER_PERIOD_LOG,
               LUT_N, 1L << PRESCALE_LOG);
        printf("# word width W = %d bits signed (needs M_LOG+3 = %d)\n",
               W_BITS, M_LOG+3);
        printf("Mur left   exact %+.9f  realised %+.9f  error %.2e"
               "  (%d terms)\n",
               murL_exact, csd_value(&murL),
               fabs(csd_value(&murL)-murL_exact), murL.n);
        printf("Mur right  exact %+.9f  realised %+.9f  error %.2e"
               "  (%d terms)  n_R = %.4f\n",
               murR_exact, csd_value(&murR),
               fabs(csd_value(&murR)-murR_exact), murR.n, nR);
        printf("eps realised  vacuum %.6f   dielectric (small field) %.6f"
               "  (target %.6f)\n",
               eps_realised[0][0], eps_realised[1][0], eps_r);
        printf("ROM span      C = %ld .. %ld over the %d buckets\n",
               rom[1][0], rom[1][NL_N-1], NL_N);
        printf("wrote %s/{params.vh,sine_lut.hex,rom.hex}"
               "  (parameters only, no time loop)\n", BUILD_DIR);
        return 0;
    }


    memset(sE,0,sizeof sE);   memset(sH,0,sizeof sH);
    memset(aE,0,sizeof aE);   memset(aH,0,sizeof aH);
    memset(e1E,0,sizeof e1E); memset(e2E,0,sizeof e2E);
    memset(e1H,0,sizeof e1H); memset(e2H,0,sizeof e2H);
    memset(fE,0,sizeof fE);   memset(fH,0,sizeof fH);
#ifdef FIXED_BASELINE
    memset(xE,0,sizeof xE);   memset(xH,0,sizeof xH);
#endif

    for (i = 0; i < NX; i++) mat[i] = (i >= XI) ? 1 : 0;
#ifdef FLOAT_DC
    for (i = 0; i < NX; i++) fE[i] = (FLOAT_DC);
#endif
#ifdef ESEED
    {   unsigned long long z = 0x9E3779B97F4A7C15ULL * (unsigned long long)(ESEED);
        for (i = 0; i < NX; i++) {
            z ^= z << 13; z ^= z >> 7; z ^= z << 17;
            e1E[i] = (long)(z % (unsigned long long)M) - M/2;
            z ^= z << 13; z ^= z >> 7; z ^= z << 17;
            e1H[i] = (long)(z % (unsigned long long)M) - M/2;
            e2E[i] = e1E[i]; e2H[i] = e1H[i];
        }
    }
#endif

    for (n = 0; n < NSTEP; n++) {

        /* ---- source: octave-staircase ramp, then steady ----
         * The ROM index is the top LUT_LOG bits of the phase, and the
         * envelope is a right shift that loses one octave each time the
         * phase wraps.  Both are what the RTL does. */
        long idx   = (long)((n >> PRESCALE_LOG) & (LUT_N - 1));
        long src_i = srs(sine_lut[idx], env_shift);
        /* one octave of the turn-on ramp per completed source period */
        if (idx == 0 && (n & ((1L << PRESCALE_LOG) - 1)) == 0
                     && n > 0 && env_shift > 0) env_shift--;

        /* ---- H sweep:  aH[i] += MC * (sE[i+1] - sE[i]) ----
         * MC is a power of two and the difference is in [-2,+2], so this
         * is a constant shift of a three-valued quantity. */
        for (i = 0; i < NX - 1; i++) {
            int d = sE[i+1] - sE[i];
            aH[i] += (long)d << MC_LOG;
            TRACK(max_abs_a, aH[i]);
            sH[i] = (signed char)tern_encode(aH[i], &e1H[i], &e2H[i]);

            fH[i] += S_REAL * (fE[i+1] - fE[i]);
#ifdef FIXED_BASELINE
            xH[i] += srs(xE[i+1] - xE[i], M_LOG - MC_LOG);
#endif
        }

        /* ---- E sweep:  aE[i] += C(mat,|aE|) * (sH[i] - sH[i-1]) ---- */
        aE0_prev  = aE[0];     aE1_prev  = aE[1];
        aEn_prev  = aE[NX-1];  aEn1_prev = aE[NX-2];
        fE0_prev  = fE[0];     fE1_prev  = fE[1];
#ifdef FIXED_BASELINE
        long xE0_prev = xE[0], xE1_prev = xE[1];
        long xEn_prev = xE[NX-1], xEn1_prev = xE[NX-2];
#endif
        fEn_prev  = fE[NX-1];  fEn1_prev = fE[NX-2];

        for (i = 1; i < NX - 1; i++) {
            int  d = sH[i] - sH[i-1];
            long c = rom[mat[i]][nl_index(aE[i])];

            aE[i] += cmul(c, d);
            if (i == SRC_X) aE[i] += src_i;
            TRACK(max_abs_a, aE[i]);
            sE[i] = (signed char)tern_encode(aE[i], &e1E[i], &e2E[i]);

#ifdef FIXED_BASELINE
            {   long cx = rom[mat[i]][nl_index(xE[i])];  /* same ROM, same lag */
                xE[i] += srs(cx * (xH[i] - xH[i-1]), M_LOG);   /* the multiply */
                if (i == SRC_X) xE[i] += src_i;
            }
#endif
            {   double u  = fE[i];
#ifdef FLOAT_ROM
                double ee;
                if (mat[i]) { int k = (int)(fabs(u) * NL_N);
                              if (k >= NL_N) k = NL_N - 1;
                              ee = eps_realised[1][k]; }
                else ee = 1.0;
#else
                double ee = mat[i] ? eps_r * (1.0 + beta * u * u) : 1.0;
#endif
                fE[i] += (S_REAL / ee) * (fH[i] - fH[i-1]);
                if (i == SRC_X) fE[i] += (double)src_i / M;
            }
        }

        /* ---- first-order Mur at both ends ----
         * aE[0] = aE1_prev + mur * (aE[1] - aE0_prev), with mur applied
         * by the same shift-add chain the RTL evaluates. */
#ifdef MUR_DOUBLE
        {   long dL = aE[1]    - aE0_prev;
            long dR = aE[NX-2] - aEn_prev;
            aE[0]    = aE1_prev  + lround(murL_exact * (double)dL);
            aE[NX-1] = aEn1_prev + lround(murR_exact * (double)dR);
        }
#else
        {   long dL = aE[1]    - aE0_prev;
            long dR = aE[NX-2] - aEn_prev;
            TRACK(max_abs_d, dL);  TRACK(max_abs_d, dR);
            aE[0]    = aE1_prev  + csd_apply(&murL, dL);
            aE[NX-1] = aEn1_prev + csd_apply(&murR, dR);
            TRACK(max_abs_a, aE[0]);  TRACK(max_abs_a, aE[NX-1]);
        }
#endif
#ifdef FIXED_BASELINE
        xE[0]    = xE1_prev  + csd_apply(&murL, xE[1]    - xE0_prev);
        xE[NX-1] = xEn1_prev + csd_apply(&murR, xE[NX-2] - xEn_prev);
#endif
        fE[0]    = fE1_prev  + murL_exact * (fE[1]    - fE0_prev);
        fE[NX-1] = fEn1_prev + murR_exact * (fE[NX-2] - fEn_prev);

        sE[0]    = (signed char)tern_encode(aE[0],    &e1E[0],    &e2E[0]);
        sE[NX-1] = (signed char)tern_encode(aE[NX-1], &e1E[NX-1], &e2E[NX-1]);

        /* ---- probe record ---- */
        if (fp) {
#ifdef FIXED_BASELINE
            fprintf(fp, "%ld %d %ld %.10f %d %ld %.10f %ld\n", n,
                    sE[PROBE_V], aE[PROBE_V], fE[PROBE_V],
                    sE[PROBE_D], aE[PROBE_D], fE[PROBE_D], xE[PROBE_D]);
#else
            fprintf(fp, "%ld %d %ld %.10f %d %ld %.10f\n", n,
                    sE[PROBE_V], aE[PROBE_V], fE[PROBE_V],
                    sE[PROBE_D], aE[PROBE_D], fE[PROBE_D]);
#endif
        }

        /* ---- per-step full dump, for bit-exact RTL comparison ---- */
        if (df) {
#if defined(FIXED_DUMP) && !defined(FIXED_BASELINE)
#error "FIXED_DUMP needs FIXED_BASELINE"
#endif
#ifdef FIXED_DUMP
            fprintf(df, "%ld %ld %d %ld %d %ld\n", n, (long)src_i,
                    0, xE[PROBE_D], 0, xH[PROBE_D]);
#else
            fprintf(df, "%ld %ld %d %ld %d %ld\n", n, (long)src_i,
                    sE[PROBE_D], aE[PROBE_D], sH[PROBE_D], aH[PROBE_D]);
#endif
        }
    }

    /* ---- final snapshot ---- */
    if (pf)
        for (i = 0; i < NX; i++)
            fprintf(pf, "%d %d %ld %.10f %d\n",
                    i, sE[i], aE[i], fE[i], mat[i]);

    /* ---- report ---- */
    printf("# grid %d cells, interface at %d, eps = 1 | %.4f, Kerr beta %.4f\n",
           NX, XI, eps_r, beta);
    printf("# M = 2^%d, MC = 2^%d, S = %.6g = 1/%d, OSR ~ %.0f\n",
           M_LOG, MC_LOG, S_REAL, (int)(1.0/S_REAL), 1.11/S_REAL);
    printf("# lambda %d cells = 2^%d = %ld steps/period EXACTLY;"
           " ROM %d samples held %ld steps each\n",
           LAMBDA, STEPS_PER_PERIOD_LOG, 1L << STEPS_PER_PERIOD_LOG,
           LUT_N, 1L << PRESCALE_LOG);
    printf("# source %ld units/step = %.4f A, cell %d; probes %d (vac) %d (diel)\n",
           SRC, (double)SRC/MC, SRC_X, PROBE_V, PROBE_D);
    printf("# word width W = %d bits signed (needs M_LOG+3 = %d)\n",
           W_BITS, M_LOG+3);
    printf("# steps %ld = %.1f pump periods\n",
           (long)NSTEP, (double)NSTEP*S_REAL/LAMBDA);
    printf("Mur left   exact %+.9f  realised %+.9f  error %.2e  (%d terms)\n",
           murL_exact, csd_value(&murL), fabs(csd_value(&murL)-murL_exact),
           murL.n);
    printf("Mur right  exact %+.9f  realised %+.9f  error %.2e  (%d terms)"
           "  n_R = %.4f\n",
           murR_exact, csd_value(&murR), fabs(csd_value(&murR)-murR_exact),
           murR.n, nR);
    printf("eps realised  vacuum %.6f   dielectric (small field) %.6f"
           "  (target %.6f)\n",
           eps_realised[0][0], eps_realised[1][0], eps_r);
    printf("ROM span      C = %ld .. %ld over the %d buckets\n",
           rom[1][0], rom[1][NL_N-1], NL_N);
    printf("encoder calls     %ld\n", n_call);
    printf("saturation        %ld (%.4e %%)   <-- must be 0\n",
           n_sat,  100.0*n_sat/n_call);
    printf("anti-windup       %ld (%.4e %%)   <-- must be 0\n",
           n_wind, 100.0*n_wind/n_call);
    printf("ROM index clipped %ld (%.4e %%)\n", nl_clip, 100.0*nl_clip/n_call);
    printf("max |a|           %ld  -> %d bits signed  (%.4f A)\n",
           max_abs_a, (int)ceil(log2((double)max_abs_a+1))+1,
           (double)max_abs_a/M);
    printf("max |v|  (enc)    %ld  -> %d bits signed\n",
           max_abs_v, (int)ceil(log2((double)max_abs_v+1))+1);
    printf("max |e1|          %ld  -> %d bits signed\n",
           max_abs_e1, (int)ceil(log2((double)max_abs_e1+1))+1);
    printf("max |d|  (Mur)    %ld  -> %d bits signed\n",
           max_abs_d, (int)ceil(log2((double)max_abs_d+1))+1);
    {   double mf = 0, mfd = 0;
        for (i = 0; i < NX; i++) {
            double t = fabs(fE[i]);
            if (t > mf) mf = t;
            if (i >= XI && t > mfd) mfd = t;
        }
        printf("float reference   max |E| %.4f A  (in the dielectric %.4f A)\n",
               mf, mfd);
        printf("                  peak Kerr shift beta (E/A)^2 = %.4f"
               "  (%.2f %% of eps_r)\n", beta*mfd*mfd, 100.0*beta*mfd*mfd);
    }
    printf("wrote %s/{params.vh,sine_lut.hex,rom.hex}\n", BUILD_DIR);

    if (fp) fclose(fp);
    if (pf) fclose(pf);
    if (df) fclose(df);
    return 0;
}
