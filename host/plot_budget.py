#!/usr/bin/env python3
"""plot_budget.py -- the revision's error-budget figure, doc/fig_budget.pdf,
from the runs of golden/revision_runs.sh (uses host/revision_analyse.py)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from revision_analyse import run, have

plt.rcParams.update({"font.size": 8, "font.family": "serif", "mathtext.fontset": "cm",
                     "axes.linewidth": 0.6, "lines.linewidth": 1.0})
C1, C2, C3 = "#1f4e9c", "#c0392b", "0.35"
mcs = [mc for mc in (12, 11, 10, 9, 8, 7) if have(f"t{mc}")]
S = np.array([2.0 ** (mc - 18) for mc in mcs])
R = [[run(t) for t in [f"t{mc}"] + [f"s{k}_{mc}" for k in (1, 2, 3)]] for mc in mcs]
ratio = np.array([[r["ratio"] for r in rr] for rr in R])
margin = np.array([[r["margin"] for r in rr] for rr in R])
pump = np.array([run(f"t{mc}")["pump"] for mc in mcs])
pump0 = np.array([run(f"b0_{mc}")["pump"] for mc in mcs])
m20 = {mc: run(f"m20_{mc+2}")["ratio"] for mc in mcs if have(f"m20_{mc+2}")}

fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.3))
x = 1 / S
ax[0].errorbar(x, ratio.mean(1), yerr=ratio.std(1, ddof=1), fmt="o-", ms=3, color=C1, capsize=2,
               label=r"$M=2^{18}$, 4 seeds")
xs = [1 / 2.0 ** (mc - 18) for mc in m20]; ax[0].plot(xs, list(m20.values()), "s", ms=4, mfc="none",
               color=C2, label=r"$M=2^{20}$")
ax[0].axhline(1, color="0.6", lw=0.6, ls=":")
ax[0].set_xscale("log", base=2); ax[0].set_xlabel(r"$1/S$"); ax[0].set_ylabel("THG ratio, ternary / float")
ax[0].legend(frameon=False, fontsize=6.5); ax[0].set_title("(a)", loc="left", fontsize=8)
ax[1].plot(x, pump, "o-", ms=3, color=C1, label=r"$\beta=2$")
ax[1].plot(x, pump0, "^--", ms=3, color=C3, label=r"$\beta=0$")
ax[1].axhline(0, color="0.6", lw=0.6, ls=":")
ax[1].set_xscale("log", base=2); ax[1].set_xlabel(r"$1/S$"); ax[1].set_ylabel("pump amplitude error (%)")
ax[1].legend(frameon=False, fontsize=6.5); ax[1].set_title("(b)", loc="left", fontsize=8)
for k in range(margin.shape[1]):
    ax[2].plot(x, margin[:, k], "o-" if k == 0 else "o:", ms=2.5, color=C1 if k == 0 else C3, lw=0.8,
               label="seed 0 (as published)" if k == 0 else ("seeds 1-3" if k == 1 else None))
ax[2].set_xscale("log", base=2); ax[2].set_xlabel(r"$1/S$"); ax[2].set_ylabel(r"$3f_0$ margin over even bins (dB)")
ax[2].set_ylim(4, 50); ax[2].legend(frameon=False, fontsize=6.5, loc="upper right"); ax[2].set_title("(c)", loc="left", fontsize=8)
fig.tight_layout()
os.makedirs("doc", exist_ok=True); fig.savefig("doc/fig_budget.pdf"); fig.savefig("doc/fig_budget.png", dpi=150)
print("wrote doc/fig_budget.pdf")
