#!/usr/bin/env python3
"""
revision_analyse.py -- every table of the revised results section, from
the runs of golden/revision_runs.sh.

    sh golden/revision_runs.sh
    python3 host/revision_analyse.py

Conventions are those of host/thg_analyse.py: the transient (the wave's
arrival plus one domain transit) is discarded, the record is snapped to
whole source periods, the spectrum is Hann-windowed and normalised so a
coherent line reads its own amplitude, and the even-harmonic floor is
the worst of the 2f0, 4f0 and 6f0 bands, each f0/2 wide.

Probe-record columns: step symV aV fV symD aD fD [xD], where xD (the
conventional fixed-point solver) is present only with -DFIXED_BASELINE.
"""

import os
import re
import sys

import numpy as np

D = "build/rev"
NX, XI, SRC_X, PROBE_D, LAM = 512, 256, 32, 384, 64
NHARM = 6


def params(tag):
    t = open(f"{D}/b_{tag}/params.vh").read()
    g = lambda k: int(re.search(rf"`define\s+FDTD_{k}\s+(-?\d+)", t).group(1))
    return g("M_LOG"), g("MC_LOG")


def spectrum(x, S):
    n = len(x)
    w = np.hanning(n)
    X = np.abs(np.fft.rfft((x - x.mean()) * w)) / (n * w.mean() / 2)
    return np.arange(len(X)) / (n * S), X


def window(tag):
    """Load a run; return S, spp and the analysis windows of each solver."""
    ml, mc = params(tag)
    M, S = 2 ** ml, 2.0 ** (mc - ml)
    d = np.loadtxt(f"{D}/{tag}.txt")
    tern, flt = d[:, 5] / M, d[:, 6]
    fix = d[:, 7] / M if d.shape[1] > 7 else None
    transit = int(np.ceil((XI + 1.5 * (NX - XI)) / S))
    nz = int(np.argmax(tern != 0))
    cut = min(nz + transit, len(tern) // 2)
    spp = int(round(LAM / S))
    n = ((len(tern) - cut) // spp) * spp
    sl = slice(cut, cut + n)
    return S, spp, tern[sl], flt[sl], (fix[sl] if fix is not None else None)


def lines(x, S):
    fr, X = spectrum(x, S)
    f0 = 1.0 / LAM
    a = np.array([X[np.argmin(np.abs(fr - k * f0))] for k in range(1, NHARM + 1)])
    band = lambda k: float(np.sqrt(np.sum(X[(fr > k * f0 - f0 / 4) & (fr < k * f0 + f0 / 4)] ** 2)))
    return a, max(band(2), band(4), band(6))


def run(tag):
    S, spp, t, f, x = window(tag)
    at, fl_t = lines(t, S)
    af, _ = lines(f, S)
    r = dict(tag=tag, S=S, spp=spp,
             pump=100 * (at[0] - af[0]) / af[0],
             thg=at[2] / at[0], thgf=af[2] / af[0],
             margin=20 * np.log10(at[2] / fl_t),
             a2=at[1], a2f=af[1], dcf=f.mean(), t=t)
    r["ratio"] = r["thg"] / r["thgf"]
    if x is not None:
        ax, _ = lines(x, S)
        r["xpump"] = 100 * (ax[0] - af[0]) / af[0]
        r["xratio"] = (ax[2] / ax[0]) / r["thgf"]
    return r


def have(tag):
    return os.path.exists(f"{D}/{tag}.txt") and os.path.exists(f"{D}/b_{tag}/params.vh")


def hann_dc(r):
    """Hann-weighted mean of the slow part of the ternary state."""
    t, spp = r["t"], r["spp"]
    w = np.hanning(len(t))
    Dp = t.reshape(-1, spp).mean(axis=1)
    wp = w.reshape(-1, spp).mean(axis=1)
    return float(np.sum(wp * Dp) / np.sum(wp))


def inv(S):
    return f"1/{round(1 / S)}"


def main():
    if not os.path.isdir(D):
        sys.exit(f"no {D}/ -- run  sh golden/revision_runs.sh  first")
    MCS = [mc for mc in (13, 12, 11, 10, 9, 8, 7) if have(f"t{mc}")]

    print("=" * 78)
    print("A. Courant sweep over four encoder seeds (M = 2^18)")
    print(f"   {'S':>7s} {'THG ratio':>16s} {'pump error':>15s}   margin across seeds")
    for mc in MCS:
        tags = [f"t{mc}"] + [f"s{k}_{mc}" for k in (1, 2, 3) if have(f"s{k}_{mc}")]
        R = [run(t) for t in tags]
        rr = np.array([r["ratio"] for r in R])
        pe = np.array([r["pump"] for r in R])
        mg = [r["margin"] for r in R]
        sd = lambda v: v.std(ddof=1) if len(v) > 1 else float("nan")
        print(f"   {inv(R[0]['S']):>7s} {rr.mean():8.4f} ± {sd(rr):.4f} "
              f"{pe.mean():+8.2f} ± {sd(pe):.2f} %   "
              + ", ".join(f"{m:.1f}" for m in mg) + " dB")

    print("\nB. Where the pump error comes from (seed 0)")
    print(f"   {'S':>7s} {'shipped':>9s} {'beta = 0':>9s} {'same table':>11s} {'M = 2^20':>9s}")
    for mc in MCS:
        cells = []
        for tag in (f"t{mc}", f"b0_{mc}", f"fr{mc}"):
            cells.append(f"{run(tag)['pump']:+8.2f}%" if have(tag) else "      --")
        m20 = f"m20_{mc + 2}"
        cells.append(f"{run(m20)['pump']:+8.2f}%" if have(m20) else "      --")
        print(f"   {inv(2.0 ** (mc - 18)):>7s} " + "  ".join(cells))
    print("   (M = 2^20 at the same S uses mc_log + 2)")

    print("\nC. Coefficient resolution at small S: THG ratio, seed 0")
    for mc in (9, 8, 7):
        if have(f"t{mc}") and have(f"m20_{mc + 2}"):
            print(f"   S = {inv(2.0 ** (mc - 18)):>7s}   M = 2^18: {run(f't{mc}')['ratio']:.4f}"
                  f"   M = 2^20: {run(f'm20_{mc + 2}')['ratio']:.4f}")

    print("\nD. The even bins and the DC offset")
    k = []
    for Dv in ("0.001", "0.003", "0.01"):
        if have(f"dc{Dv}"):
            r = run(f"dc{Dv}")
            k.append(r["a2f"] / abs(r["dcf"]))
            print(f"   float reference, static D = {float(Dv):.0e}: 2f0 line {r['a2f']:.3e}"
                  f" = {k[-1]:.3f} D")
    if k:
        kk = float(np.mean(k))
        rat = []
        for mc in MCS:
            for tag in [f"t{mc}"] + [f"s{j}_{mc}" for j in (1, 2, 3)]:
                if have(tag) and mc <= 12:
                    r = run(tag)
                    rat.append(r["a2"] / (kk * abs(hann_dc(r))))
        rat = np.array(rat)
        q1, q2, q3 = np.percentile(rat, [25, 50, 75])
        print(f"   ternary runs: measured 2f0 / ({kk:.2f} x own window-weighted DC):"
              f" median {q2:.2f}, IQR {q1:.2f}-{q3:.2f}  (n = {len(rat)})")

    print("\nE. Conventional fixed point, same grid, ROM, source and boundaries")
    print(f"   {'S':>7s} {'steps':>9s} {'pump error':>11s} {'THG ratio':>10s}")
    for mc in (17, 16, 15, 14, 13, 12, 10):
        if have(f"fx{mc}"):
            r = run(f"fx{mc}")
            print(f"   {inv(r['S']):>7s} {int(3125 / r['S']):9d} {r['xpump']:+10.3f}% {r['xratio']:10.4f}")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
