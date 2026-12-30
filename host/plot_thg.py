#!/usr/bin/env python3
"""
plot_thg.py -- the project figure: third-harmonic generation in a Kerr
half space, computed with ternary field variables.

Two panels.

  A  The harmonic spectrum at the probe inside the dielectric, ternary
     against the floating-point reference.  3f0 and 5f0 are present and
     agree; 2f0, 4f0 and 6f0 are empty in the reference because a
     centrosymmetric chi(3) cannot reach them, so whatever the ternary
     run puts there is its quantisation floor.  That makes the even bins
     a free correctness check rather than a cosmetic detail.

  B  The Courant-number trade-off, which is the result.  The pump
     amplitude error falls as S -- the order of the scheme -- while the
     quantisation noise integrated into the forbidden even-harmonic bins
     RISES as S falls, because the state accumulators are never drained
     and at constant physical time T there are T/S quantisation events
     to integrate.  So unlike the linear 2D case, where smaller S was
     simply better, there is an OPTIMUM Courant number.

Every point holds the PHYSICAL TIME constant, T = N*S, not the step
count.  A sweep that captures the same number of steps at every S
compares runs of different duration and reports a plausible-looking
number that answers a different question.

  usage:  python3 host/plot_thg.py [--hw fpga1d_state.txt]

Input: build/sweep_mc<N>.txt plus build/sweep_mc<N>_params.vh, written by
`make sweep-c`.  With --hw, a hardware capture is overlaid on panel A.
"""

import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NHARM = 6


def read_params(path):
    par = {}
    for m in re.finditer(r'^`define\s+FDTD_(\w+)(?:\(d\))?\s+(-?\d+)\s*$',
                         open(path).read(), re.M):
        par[m.group(1)] = int(m.group(2))
    par["S"] = 2.0 ** (par["MC_LOG"] - par["M_LOG"])
    par["M"] = 2 ** par["M_LOG"]
    return par


def harmonics(x, S, lam, nharm=NHARM):
    """Amplitudes at f0 .. nharm*f0 of a Hann-windowed record.

    Normalised so a coherent sinusoid reads its own amplitude.  That is
    the right normalisation for the HARMONIC LINES and the wrong one for
    the noise between them, which is what band_noise below is for.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    w = np.hanning(n)
    X = np.abs(np.fft.rfft((x - x.mean()) * w)) / (n * w.mean() / 2)
    fr = np.arange(len(X)) / (n * S)
    out = [X[np.argmin(np.abs(fr - k / lam))] for k in range(1, nharm + 1)]
    return np.array(out), fr, X


def band_noise(fr, X, lam, k, width=0.5):
    """Noise amplitude integrated over a band of FIXED PHYSICAL width.

    A SINGLE BIN IS THE WRONG MEASURE OF A NOISE FLOOR, and getting this
    wrong inverts the conclusion.  In the coherent normalisation above, a
    broadband component's per-bin amplitude falls as 1/sqrt(N).  Holding
    the number of PERIODS fixed across an S-sweep does not hold N fixed:
    at constant physical time T = N*S, N grows as 1/S, so the per-bin
    reading shrinks by sqrt(8) across three octaves of S for no physical
    reason at all.  Measured here, that artefact accounted for almost the
    whole apparent fall of the even-harmonic "floor" -- 2.49 % to 0.86 %
    against an expected artefact factor of 2.8.

    Summing |X|^2 over a band of fixed physical width removes it: the
    number of bins in the band is B*N*S = B*T, which is constant when the
    sweep holds T constant, and the sum of squares is then invariant.
    """
    f0 = 1.0 / lam
    B = width * f0
    m = (fr > k * f0 - B / 2) & (fr < k * f0 + B / 2)
    return float(np.sqrt(np.sum(X[m] ** 2)))


def transient_cut(par, n_total):
    """Steps to discard: time of arrival plus one full domain transit.

    The arrival alone is not enough.  Switching the source on radiates a
    broadband transient that has to leave through the absorbing
    boundaries, and until it has, it fills the even-harmonic bins -- the
    very bins panel B reads as the noise floor.  Measured on the same
    build: 42 dB apparent 2f0 suppression with a 400k-step record,
    92 dB with 800k.
    """
    n_r = 1.5                                   # sqrt(2.25)
    S, NX, XI = par["S"], par["NX"], par["XI"]
    path = (XI - par["SRC_X"]) + n_r * max(par["PROBE_D"] - XI, 0)
    arrive = int(np.ceil(path / S))
    transit = int(np.ceil((XI + n_r * (NX - XI)) / S))
    cut = arrive + transit
    return min(cut, max(n_total // 2, 0))


def load_sweep():
    runs = []
    for f in sorted(glob.glob("build/sweep_mc*.txt")):
        pf = f.replace(".txt", "_params.vh")
        if not os.path.exists(pf):
            print(f"  skipping {f}: no {pf}")
            continue
        par = read_params(pf)
        d = np.loadtxt(f)
        if d.ndim != 2 or d.shape[1] < 7:
            print(f"  skipping {f}: expected 7 columns, found "
                  f"{0 if d.ndim < 2 else d.shape[1]}")
            continue
        cut = transient_cut(par, len(d))
        lam = par["LAMBDA"]
        # SNAP THE WINDOW TO A WHOLE NUMBER OF SOURCE PERIODS.  Without
        # this the harmonic lines do not land on FFT bins and the
        # nearest-bin reading loses a different amount of amplitude at
        # each harmonic (scalloping).  Measured on this build at
        # S = 1/256: a window of 32.328 periods reported the third
        # harmonic as 18.25 % and one of 32.270 periods as 17.43 %, for
        # the same data; snapped to 32.000 both give 17.02 %, and the
        # answer then no longer depends on the window function either
        # (17.02 % Hann against 17.09 % rectangular).  lam/S is an exact
        # integer because LAMBDA is constrained to a power of two.
        spp = int(round(lam / par["S"]))
        nwin = ((len(d) - cut) // spp) * spp
        if nwin < spp:
            print(f"  skipping {f}: under one source period after the cut")
            continue
        tern = d[cut:cut + nwin, 5] / par["M"]  # aE at the dielectric probe
        ref = d[cut:cut + nwin, 6]              # float E at the same cell
        at, fr, Xt = harmonics(tern, par["S"], lam)
        ar, frr, Xr = harmonics(ref, par["S"], lam)
        # the quantisation floor, read in the bins physics must leave
        # empty, integrated over a fixed physical bandwidth
        even = max(band_noise(fr, Xt, lam, k) for k in (2, 4, 6))
        runs.append(dict(par=par, S=par["S"], at=at, ar=ar,
                         fr=fr, Xt=Xt, frr=frr, Xr=Xr, lam=lam, even=even,
                         periods=len(tern) * par["S"] / lam,
                         nsamp=len(tern)))
    runs.sort(key=lambda r: -r["S"])
    return runs


def main():
    hw = None
    if "--hw" in sys.argv:
        i = sys.argv.index("--hw")
        hwfile = sys.argv[i + 1] if len(sys.argv) > i + 1 else "fpga1d_state.txt"
        if os.path.exists(hwfile):
            hw = (hwfile, read_params("build/params.vh"),
                  np.loadtxt(hwfile, comments="#"))
        else:
            print(f"  --hw given but {hwfile} does not exist; skipping")

    runs = load_sweep()
    if not runs:
        sys.exit("no sweep data.  Run `make sweep-c` first.")

    print(f"{'S':>8} {'OSR':>6} {'samples':>9} {'periods':>8} {'f0 err':>8} "
          f"{'THG tern':>9} {'THG ref':>8} {'ratio':>7} {'in-band noise':>14}")
    rows = []
    for r in runs:
        at, ar = r["at"], r["ar"]
        thg_t, thg_r = at[2] / at[0], ar[2] / ar[0]
        even = r["even"] / at[0]
        rows.append((r["S"], thg_t / thg_r, even,
                     abs(at[0] - ar[0]) / ar[0]))
        print(f"  1/{int(1/r['S']):<5d} {1.11/r['S']:6.0f} {r['nsamp']:9d} "
              f"{r['periods']:8.1f} {100*(at[0]-ar[0])/ar[0]:+7.2f}% "
              f"{100*thg_t:8.2f}% {100*thg_r:7.2f}% {thg_t/thg_r:7.4f} "
              f"{100*even:13.3f}%")

    # The margin of the third harmonic over the quantisation floor is
    # the figure of merit; its peak is the operating point, and that is
    # the run panel A should show -- not simply the smallest S, which is
    # the NOISIEST point here, the opposite of the 2D case.
    sndr = 20 * np.log10(np.array([r["at"][2] / r["even"] for r in runs]))
    i_opt = int(np.argmax(sndr))

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # ---------------- panel A: the spectrum ----------------
    best = runs[i_opt]                           # the operating point
    lam, S = best["lam"], best["S"]
    f0 = 1.0 / lam
    sel = best["fr"] <= (NHARM + 1) * f0
    axA.semilogy(best["fr"][sel] * lam, np.maximum(best["Xt"][sel], 1e-12),
                 "-", lw=1.3, color="#1f4e8c", label="ternary state field")
    axA.semilogy(best["fr"][sel] * lam, np.maximum(best["Xr"][sel], 1e-12),
                 "-", lw=1.0, color="#b03030", alpha=0.85,
                 label="floating-point reference")
    if hw is not None:
        _, hpar, hd = hw
        hcut = transient_cut(hpar, len(hd))
        ht = hd[hcut:, 2] / hpar["M"]
        _, hfr, hX = harmonics(ht, hpar["S"], hpar["LAMBDA"])
        hsel = hfr <= (NHARM + 1) / hpar["LAMBDA"]
        axA.semilogy(hfr[hsel] * hpar["LAMBDA"], np.maximum(hX[hsel], 1e-12),
                     "-", lw=1.0, color="#1a7a1a", alpha=0.9,
                     label="FPGA capture")
    y0, y1 = axA.get_ylim()
    axA.set_ylim(y0, y1 * 6)                     # headroom for the labels
    for k in range(1, NHARM + 1):
        axA.axvline(k, color=("0.35" if k % 2 else "#c08080"),
                    ls=("--" if k % 2 else "-"), lw=0.9, zorder=0)
        axA.text(k, y1 * 1.6, f"{k}f$_0$", ha="center", va="bottom",
                 fontsize=8, color=("0.25" if k % 2 else "#a04040"))
    axA.set_xlim(0, NHARM + 1)
    axA.set_xlabel("frequency / $f_0$")
    axA.set_ylabel("amplitude (units of $A$)")
    axA.set_title(f"A.  Harmonics in the Kerr half space, $S=1/{int(1/S)}$\n"
                  "odd allowed, even forbidden by centrosymmetry",
                  fontsize=10, pad=14)
    axA.legend(fontsize=8, loc="lower left")
    axA.grid(alpha=0.3, which="both")

    # ---------------- panel B: the trade-off ----------------
    #
    # TWO CURVES THAT GO OPPOSITE WAYS, which is the result.  The pump
    # amplitude error falls as S, because that is the order of the
    # scheme.  The quantisation noise integrated into the forbidden
    # even-harmonic bins RISES as S falls, because the state
    # accumulators are never drained: at constant physical time T there
    # are T/S steps, so halving S doubles the number of quantisation
    # events integrated into the same answer.  The product has a
    # minimum, and that minimum is the useful operating point -- here
    # S = 1/256 at M = 2^18.
    #
    # This is the thing the linear 2D study could not show.  There,
    # smaller S was simply better.
    Ss = np.array([r[0] for r in rows])
    ratio = np.array([r[1] for r in rows])
    even = np.array([r[2] for r in rows])
    ferr = np.array([r[3] for r in rows])

    pe = np.polyfit(np.log(Ss), np.log(ferr), 1)
    axB.loglog(1 / Ss, 100 * ferr, "o-", color="#1f4e8c", lw=1.5, ms=6,
               label=f"pump amplitude error  $\\propto S^{{{pe[0]:.2f}}}$")
    axB.loglog(1 / Ss, 100 * even, "s-", color="#b03030", lw=1.5, ms=6,
               label="quantisation noise in the forbidden bins")

    # The figure of merit for THIS experiment is not either curve alone
    # but the margin of the third harmonic over the floor, in dB.  That
    # is single-peaked, and its peak is the operating point the hardware
    # build uses.  Adding the two curves instead would be meaningless:
    # one is a coherent amplitude error and the other an incoherent noise
    # amplitude, and they do not combine linearly.
    ax2 = axB.twinx()
    ax2.semilogx(1 / Ss, sndr, "^-", color="#1a7a1a", lw=1.5, ms=6,
                 label="3f$_0$ margin over the floor (right axis)")
    ax2.set_ylabel("third-harmonic margin (dB)", color="#1a7a1a")
    ax2.tick_params(axis="y", colors="#1a7a1a")
    ax2.axvline(1 / Ss[i_opt], color="0.5", ls=":", lw=1.2, zorder=0)
    ax2.annotate(f"best margin {sndr[i_opt]:.0f} dB\nat $S=1/{int(1/Ss[i_opt])}$",
                 xy=(1 / Ss[i_opt], sndr[i_opt]),
                 xytext=(-78, -26), textcoords="offset points",
                 fontsize=8, color="#1a7a1a")

    axB.set_xlabel(r"$1/S$   (oversampling ratio $\simeq 1.11/S$)")
    axB.set_ylabel("error / noise  (% of pump amplitude)")
    axB.set_xticks(1 / Ss)
    axB.set_xticklabels([f"1/{int(1/s_)}" for s_ in Ss])
    axB.get_xaxis().set_minor_formatter(matplotlib.ticker.NullFormatter())
    axB.grid(alpha=0.3, which="both")
    h1, l1 = axB.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    axB.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower left")
    axB.set_title("B.  Discretisation error falls with $S$, integrated\n"
                  "quantisation noise rises: there is an optimum",
                  fontsize=10, pad=14)

    for i, r in enumerate(runs):
        print(f"  1/{int(1/r['S']):<5d} THG ratio {rows[i][1]:.4f}")

    fig.tight_layout()
    os.makedirs("doc", exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"doc/thg_convergence.{ext}", dpi=170)
    print("\nwrote doc/thg_convergence.png and .pdf")
    print(f"pump amplitude error scales as S^{pe[0]:.3f}")
    print(f"best third-harmonic margin {sndr[i_opt]:.1f} dB at "
          f"S = 1/{int(1/Ss[i_opt])} (OSR ~ {1.11/Ss[i_opt]:.0f}), "
          f"M = 2^{runs[0]['par']['M_LOG']}")
    for i, r in enumerate(runs):
        print(f"    1/{int(1/r['S']):<5d}  margin {sndr[i]:5.1f} dB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
