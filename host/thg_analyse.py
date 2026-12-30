#!/usr/bin/env python3
"""
thg_analyse.py -- harmonic analysis of a captured probe stream.

A Python twin of host/fdtd1d_spectrum.m, doing the same job with the
same conventions.  It exists because it can be TESTED without a board
and without Octave, and because two Octave parse errors in this project
have already cost a measurement cycle each.  Use whichever you prefer;
they read the same files and should agree.

WHAT IS BEING MEASURED.  The grid is vacuum for x < XI and a Kerr
dielectric beyond it, driven at f0 = 1/LAMBDA.  A centrosymmetric chi(3)
medium converts the pump to its THIRD harmonic -- degenerate four-wave
mixing, f0+f0+f0 -> 3f0 -- and by cascade to 5f0.  It cannot produce
EVEN harmonics: three-field mixing of {f0, 3f0} reaches 3f0 and 5f0 but
never 2f0 or 4f0.  The even bins must therefore be empty on physical
grounds, which makes whatever is in them a direct readout of the
solver's own quantisation noise, and a check needing no reference.

FOUR THINGS THIS DOES THAT A BARE fft() DOES NOT.

1.  It discards the turn-on transient properly: the wave's arrival AND
    a full domain transit for the switch-on transient to be absorbed.
    Cutting only to the arrival leaves that transient inside the window,
    where it fills the even bins.  Same build, 400,000 steps: 42 dB
    apparent 2f0 suppression; 800,000 steps: 92 dB.

2.  It reads S from build/params.vh rather than holding its own copy.
    Analysing a capture with another build's Courant number rescales
    every frequency and nothing looks wrong.

3.  It measures the noise floor over a band of FIXED PHYSICAL WIDTH, not
    in a single bin.  In the coherent normalisation used for the lines,
    a broadband component's per-bin amplitude falls as 1/sqrt(N), and
    holding the number of periods fixed across an S-sweep does not hold
    N fixed -- which once made a rising noise floor look like a falling
    one.

4.  It reports harmonic RATIOS.  The conversion efficiency a3/a1 is the
    physical quantity, and it is what converges to the reference.

    usage:  python3 host/thg_analyse.py [capture.txt]
            python3 host/thg_analyse.py --no-plot
"""

import os
import re
import sys

import numpy as np

NHARM = 6


def read_params(path="build/params.vh"):
    if not os.path.exists(path):
        sys.exit(f"cannot open {path} -- run `make params`")
    par = {}
    for m in re.finditer(r'^`define\s+FDTD_(\w+)(?:\(d\))?\s+(-?\d+)\s*$',
                         open(path).read(), re.M):
        par[m.group(1)] = int(m.group(2))
    par["S"] = 2.0 ** (par["MC_LOG"] - par["M_LOG"])
    par["M"] = 2 ** par["M_LOG"]
    par["SPP"] = 2 ** par["SPP_LOG"]
    if abs(par["SPP"] - par["LAMBDA"] / par["S"]) > 0.5:
        sys.exit("params.vh inconsistent: 2^SPP_LOG != LAMBDA/S")
    return par


def spectrum(x, S):
    """Hann-windowed amplitude spectrum, normalised so a coherent
    sinusoid reads its own amplitude."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    w = np.hanning(n)
    X = np.abs(np.fft.rfft((x - x.mean()) * w)) / (n * w.mean() / 2)
    return np.arange(len(X)) / (n * S), X


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    infile = args[0] if args else "fpga1d_state.txt"
    if not os.path.exists(infile):
        sys.exit(f"no capture at {infile} -- run `make capture`")

    par = read_params()
    S, M, lam = par["S"], par["M"], par["LAMBDA"]
    NX, XI = par["NX"], par["XI"]
    f0 = 1.0 / lam

    d = np.loadtxt(infile, comments="#")
    if d.ndim != 2 or d.shape[1] < 3:
        sys.exit(f"{infile}: expected 3 columns (step symbol state)")
    sym = d[:, 1]
    state = d[:, 2] / M                       # field units of A
    ntot = len(state)

    # ---- transient ----
    n_r = 1.5                                 # sqrt(2.25)
    path = (XI - par["SRC_X"]) + n_r * max(par["PROBE_D"] - XI, 0)
    arrive = int(np.ceil(path / S))
    transit = int(np.ceil((XI + n_r * (NX - XI)) / S))

    nz = int(np.argmax(state != 0)) if np.any(state != 0) else arrive
    cut = min(nz + transit, max(ntot // 2, 0))
    # snap to a whole number of source periods -- see the note in
    # host/plot_thg.py: an unsnapped window makes the reported harmonic
    # amplitudes depend on the window length and on the window function.
    spp = int(round(lam / S))
    nwin = ((ntot - cut) // spp) * spp
    x = state[cut:cut + nwin] if nwin >= spp else state[cut:]
    n = len(x)
    if n < 64:
        sys.exit("nothing left after the transient cut")
    periods = n * S / lam

    print("-" * 62)
    print(f"capture                 {infile}")
    print(f"grid                    {NX} cells, interface at {XI}")
    print(f"Courant number S        {S:g}  (1/{round(1/S)}), OSR ~ {1.11/S:.0f}")
    print(f"samples in file         {ntot}")
    print(f"wave arrives at step    {nz}  (predicted {arrive} "
          f"from {path:.1f} optical cells)")
    print(f"domain transit          {transit} steps")
    print(f"transient discarded     {cut} steps")
    print(f"record analysed         {n} steps = {n*S:g} time units "
          f"= {periods:.1f} periods")
    print(f"FFT resolution          {1/(n*S):g}  "
          f"(f0 is bin {round(f0*n*S)}, 3f0 bin {round(3*f0*n*S)})")
    print("-" * 62)

    fr, X = spectrum(x, S)

    def line(k):
        return X[np.argmin(np.abs(fr - k * f0))]

    def band(k, width=0.5):
        B = width * f0
        m = (fr > k * f0 - B / 2) & (fr < k * f0 + B / 2)
        return float(np.sqrt(np.sum(X[m] ** 2)))

    amp = np.array([line(k) for k in range(1, NHARM + 1)])

    # ---- the float reference, if the golden model wrote one ----
    ref = None
    if not os.path.exists("build/ref_probe.txt"):
        print("\n" + "!" * 62)
        print("  build/ref_probe.txt is MISSING.  The floating-point")
        print("  reference will be absent from the printed table AND")
        print("  from doc/thg_hardware.*, which then shows the capture")
        print("  alone with nothing to compare it against.  Run")
        print("      make ref")
        print("  and repeat.  `make thg` now depends on it, so you")
        print("  should not see this unless the file was deleted by")
        print("  hand mid-build.")
        print("!" * 62 + "\n")
    if os.path.exists("build/ref_probe.txt"):
        R = np.loadtxt("build/ref_probe.txt")
        if R.ndim == 2 and R.shape[1] >= 7 and len(R) > cut + 64:
            fre = R[cut:cut + n, 6]
            frr, Xr = spectrum(fre, S)
            ref = np.array([Xr[np.argmin(np.abs(frr - k * f0))]
                            for k in range(1, NHARM + 1)])

    print("\nharmonic content at the dielectric probe "
          f"(cell {par['PROBE_D']})")
    if ref is not None:
        print("  k   f_k       ternary      dB below f0   float ref    dB"
              "      parity")
        for k in range(NHARM):
            print(f"  {k+1}   {(k+1)*f0:.5f}   {amp[k]:.4e}   "
                  f"{-20*np.log10(amp[k]/amp[0]):7.1f}      "
                  f"{ref[k]:.4e}  {-20*np.log10(max(ref[k],1e-300)/ref[0]):6.1f}"
                  f"   {'odd  (allowed)' if (k+1)%2 else 'EVEN (forbidden)'}")
        thg_t, thg_r = amp[2]/amp[0], ref[2]/ref[0]
        print(f"\n  third-harmonic conversion  ternary {100*thg_t:.3f} %"
              f"   float {100*thg_r:.3f} %   ratio {thg_t/thg_r:.4f}")
        print(f"  pump amplitude             ternary {amp[0]:.5f}"
              f"   float {ref[0]:.5f}   error {100*(amp[0]-ref[0])/ref[0]:+.2f} %")
    else:
        print("  k   f_k       ternary      dB below f0   parity")
        for k in range(NHARM):
            print(f"  {k+1}   {(k+1)*f0:.5f}   {amp[k]:.4e}   "
                  f"{-20*np.log10(amp[k]/amp[0]):7.1f}      "
                  f"{'odd  (allowed)' if (k+1)%2 else 'EVEN (forbidden)'}")
        print(f"\n  third-harmonic conversion  {100*amp[2]/amp[0]:.3f} %")
        print("  (no build/ref_probe.txt; run `make ref` for the"
              " side-by-side comparison)")

    floor = max(band(2), band(4), band(6))
    print("\n  EVEN-HARMONIC CHECK -- chi(3) is centrosymmetric and the")
    print("  ROM address is |a|, so these bins carry no signal; what is")
    print("  in them measures the residual departure from odd symmetry")
    print("  -- the quantisation floor together with the small DC offset")
    print("  held by the undrained accumulator -- integrated over a band")
    print("  of fixed physical width.")
    print(f"    worst even band     {floor:.4e}  "
          f"= {100*floor/amp[0]:.3f} % of the pump")
    print(f"    third harmonic      {amp[2]:.4e}  "
          f"= {20*np.log10(amp[2]/floor):.1f} dB above that floor")
    if amp[2] < 4 * floor:
        print("    VERDICT: MARGINAL -- under 12 dB of margin.  Lower S")
        print("             (raise the OSR) or lengthen the record before")
        print("             quoting a conversion efficiency.")
    else:
        print("    VERDICT: OK -- the third harmonic stands clear.")
    print("-" * 62)

    if "--no-plot" in sys.argv:
        return 0

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _, Xs = spectrum(sym[cut:], S)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.3))

    t = np.arange(n) * S
    a1.plot(t[:min(n, 60000)], x[:min(n, 60000)], "-", lw=0.7, color="#1f4e8c")
    a1.set_xlabel("physical time")
    a1.set_ylabel("$a^E A/M$  (units of $A$)")
    a1.set_title(f"ternary state field in the Kerr medium, $S=1/{round(1/S)}$",
                 fontsize=10)
    a1.grid(alpha=0.3)

    sel = fr <= (NHARM + 1) * f0
    a2.semilogy(fr[sel] * lam, np.maximum(X[sel], 1e-12), "-", lw=1.3,
                color="#1f4e8c", label="FPGA capture")
    if ref is not None:
        selr = frr <= (NHARM + 1) * f0
        a2.semilogy(frr[selr] * lam, np.maximum(Xr[selr], 1e-12), "-", lw=1.0,
                    color="#b03030", alpha=0.85, label="floating-point reference")
    y0, y1 = a2.get_ylim()
    a2.set_ylim(y0, y1 * 6)
    for k in range(1, NHARM + 1):
        a2.axvline(k, color=("0.35" if k % 2 else "#c08080"),
                   ls=("--" if k % 2 else "-"), lw=0.9, zorder=0)
        a2.text(k, y1 * 1.6, f"{k}f$_0$", ha="center", va="bottom", fontsize=8,
                color=("0.25" if k % 2 else "#a04040"))
    a2.set_xlim(0, NHARM + 1)
    a2.set_xlabel("frequency / $f_0$")
    a2.set_ylabel("amplitude (units of $A$)")
    a2.set_title("third-harmonic generation measured in silicon\n"
                 "odd allowed, even forbidden by centrosymmetry", fontsize=10)
    a2.legend(fontsize=8, loc="lower left")
    a2.grid(alpha=0.3, which="both")

    fig.tight_layout()
    os.makedirs("doc", exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"doc/thg_hardware.{ext}", dpi=170)
    print("wrote doc/thg_hardware.png and .pdf")
    return 0


if __name__ == "__main__":
    sys.exit(main())
