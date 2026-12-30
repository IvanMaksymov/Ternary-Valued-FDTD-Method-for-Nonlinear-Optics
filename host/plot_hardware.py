#!/usr/bin/env python3
"""
plot_hardware.py -- the paper's hardware figure, doc/thg_hardware.pdf.

    python3 host/plot_hardware.py [capture.txt]

Left: the ternary state field a^E A/M at the dielectric probe over the
first pump periods after the transient.  Right: the harmonic spectrum at
the same probe, ternary against the floating-point reference computed on
the same grid, with the harmonics marked.

Inputs
  capture.txt          the FPGA capture (step symbol state), as written
                       by `make capture`; default fpga1d_state.txt
  build/ref_probe.txt  the full C reference run (`make ref`): its column
                       6 is the floating-point field at the same probe,
                       and its column 5 the ternary state, which is
                       bit-identical to the capture.  Without a capture
                       the figure is drawn from that column and says so.
  build/params.vh      the parameters (`make params`)

The analysis conventions are host/thg_analyse.py's: discard the arrival
and one domain transit, snap the record to whole source periods,
Hann-window, normalise so a coherent line reads its own amplitude.
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from thg_analyse import read_params, spectrum   # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    cap = args[0] if args else "fpga1d_state.txt"
    ref = "build/ref_probe.txt"
    if not os.path.exists(ref):
        sys.exit(f"no {ref} -- run `make ref` first")

    par = read_params()
    S, M, lam = par["S"], par["M"], par["LAMBDA"]
    NX, XI = par["NX"], par["XI"]
    f0 = 1.0 / lam

    R = np.loadtxt(ref, comments="#")
    flt = R[:, 6]
    if os.path.exists(cap):
        tern = np.loadtxt(cap, comments="#")[:, 2] / M
        source = "FPGA capture"
    else:
        tern = R[:, 5] / M
        source = "C reference (bit-identical to the FPGA)"
        print(f"note: no capture at {cap}; drawing the ternary trace from {ref}")
    n = min(len(tern), len(flt))
    tern, flt = tern[:n], flt[:n]

    transit = int(np.ceil((XI + 1.5 * (NX - XI)) / S))
    nz = int(np.argmax(tern != 0))
    cut = min(nz + transit, n // 2)
    spp = int(round(lam / S))
    nwin = ((n - cut) // spp) * spp
    xt, xf = tern[cut:cut + nwin], flt[cut:cut + nwin]

    plt.rcParams.update({"font.size": 8, "font.family": "serif",
                         "mathtext.fontset": "cm", "axes.linewidth": 0.6})
    C1, C2 = "#c0392b", "#1f4e9c"
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.6),
                           gridspec_kw={"width_ratios": [1, 1.25]})

    # left: the waveform over three pump periods
    k = 3 * spp
    t = np.arange(k) * S / lam
    ax[0].plot(t, xt[:k], color=C1, lw=0.8, label="ternary state")
    ax[0].plot(t, xf[:k], color=C2, lw=0.8, ls="--", label="floating point")
    ax[0].set_xlabel(r"time (pump periods)")
    ax[0].set_ylabel(r"$a^{E}A/M$  (units of $A$)")
    ax[0].set_ylim(-0.24, 0.32)
    ax[0].legend(frameon=False, fontsize=6.5, loc="upper center", ncol=2)
    ax[0].set_title("(a)", loc="left", fontsize=8)

    # right: the spectrum
    fr, Xt = spectrum(xt, S)
    _, Xf = spectrum(xf, S)
    fn = fr / f0
    m = fn <= 7.5
    ax[1].semilogy(fn[m], Xf[m], color=C2, lw=0.7, label="floating point")
    ax[1].semilogy(fn[m], Xt[m], color=C1, lw=0.7, alpha=0.85, label=source)
    for h in range(1, 8):
        ax[1].axvline(h, color="0.85", lw=0.5, zorder=0)
    ax[1].set_xlim(0, 7.5)
    ax[1].set_ylim(1e-8, 1)
    ax[1].set_xlabel(r"frequency $f/f_{0}$")
    ax[1].set_ylabel("amplitude (units of $A$)")
    ax[1].legend(frameon=False, fontsize=6.5, loc="upper right")
    ax[1].set_title("(b)", loc="left", fontsize=8)

    fig.tight_layout()
    os.makedirs("doc", exist_ok=True)
    fig.savefig("doc/thg_hardware.pdf")
    fig.savefig("doc/thg_hardware.png", dpi=150)

    line = lambda X, h: X[np.argmin(np.abs(fr - h * f0))]
    print(f"wrote doc/thg_hardware.pdf  ({source}, {nwin} steps = {nwin // spp} periods)")
    print(f"THG ratio a3/a1: ternary {line(Xt, 3) / line(Xt, 1):.4f}"
          f"  float {line(Xf, 3) / line(Xf, 1):.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
