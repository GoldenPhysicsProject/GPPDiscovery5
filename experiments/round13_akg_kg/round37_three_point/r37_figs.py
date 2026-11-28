#!/usr/bin/env python3
"""Round 37 figure from r37_results.json (no new numerics)."""
import json, os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import SymmetricalLogLocator

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "r37_results.json")))
HINT = d["parameters"]["FLINT_DIP_HINT"]
zstar = d["verdict"]["zeta_a_star"]

COLOUR = {
    "ZETA": "black",
    "FTH0.1": "tab:orange",
    "EPS": "tab:blue",
    "DH": "tab:green",
    "BEUR": "tab:brown",
    "EMPTY": "0.45",
    "FTH0.1_FULL": "tab:purple",
}
LABEL = {
    "ZETA": r"$\zeta$",
    "FTH0.1": r"$F_{0.1}$ ($\Lambda$ swap)",
    "EPS": "EPS",
    "DH": "DH",
    "BEUR": "Beurling",
    "EMPTY": r"EMPTY ($\Lambda=0$)",
    "FTH0.1_FULL": r"$F_{0.1}$ (full kernel)",
}
ORDER = ["ZETA", "FTH0.1", "FTH0.1_FULL", "EPS", "DH", "BEUR", "EMPTY"]

fig, ax = plt.subplots(2, 2, figsize=(11.4, 8.6))

# --- (0,0) margin(a) ---
a0 = ax[0, 0]
for name in ORDER:
    samp = d["results"][name]["dip"]["curve_sample"]
    a = [r["a"] for r in samp]
    m = [r["margin"] for r in samp]
    ls = "--" if name in ("EMPTY", "FTH0.1_FULL") else "-"
    lw = 2.15 if name == "ZETA" else 1.35
    a0.plot(a, m, ls, color=COLOUR[name], lw=lw, label=LABEL[name],
            zorder=4 if name == "ZETA" else 2)
a0.axhline(0.0, color="k", lw=0.6, alpha=0.5)
a0.axvline(zstar, color="k", lw=0.7, ls=":", alpha=0.7)
a0.set_xlim(0.05, 4.0)
a0.set_ylim(-4.0, 4.0)
a0.set_xlabel("a")
a0.set_ylabel("margin(a)")
a0.set_title("Two-point margin  kform Kpsi (twoX a) (twoC a)")
a0.legend(loc="upper left", fontsize=7, ncol=2, framealpha=0.92)
a0.grid(True, alpha=0.3)

# --- (0,1) zoom near Flint's dip ---
a1 = ax[0, 1]
for name in ORDER:
    samp = d["results"][name]["dip"]["curve_sample"]
    a = [r["a"] for r in samp]
    m = [r["margin"] for r in samp]
    ls = "--" if name in ("EMPTY", "FTH0.1_FULL") else "-"
    lw = 2.3 if name == "ZETA" else 1.35
    a1.plot(a, m, ls, color=COLOUR[name], lw=lw, label=LABEL[name])
a1.axhline(0.0, color="k", lw=0.6, alpha=0.5)
a1.axvline(zstar, color="k", lw=0.8, ls=":", label=r"$\zeta$ $a^*$ = %.5f" % zstar)
a1.axvline(HINT, color="0.3", lw=0.7, ls="--", alpha=0.8, label="Flint hint 0.90005")
mz = d["results"]["ZETA"]["dip"]["margin_at_a_star"]
a1.scatter([zstar], [mz], color="black", s=32, zorder=5)
a1.set_xlim(0.70, 1.15)
a1.set_ylim(-2.2, 2.2)
a1.set_xlabel("a")
a1.set_ylabel("margin(a)")
a1.set_title("Zoom on the tight dip window (0.70, 1.15)")
a1.legend(loc="upper right", fontsize=7, framealpha=0.92)
a1.grid(True, alpha=0.3)
# inset: the tight well is O(1e-4) and sits on the axis at this scale
ins = a1.inset_axes([0.07, 0.08, 0.42, 0.38])
for name in ("ZETA", "FTH0.1_FULL"):
    samp = d["results"][name]["dip"]["curve_sample"]
    a = [r["a"] for r in samp]
    m = [r["margin"] for r in samp]
    ls = "--" if name == "FTH0.1_FULL" else "-"
    lw = 2.0 if name == "ZETA" else 1.4
    ins.plot(a, m, ls, color=COLOUR[name], lw=lw)
ins.axhline(0.0, color="k", lw=0.5, alpha=0.5)
ins.axvline(zstar, color="k", lw=0.6, ls=":")
ins.scatter([zstar], [mz], color="black", s=16, zorder=5)
mf = d["results"]["FTH0.1_FULL"]["dip"]["margin_at_a_star"]
af = d["results"]["FTH0.1_FULL"]["dip"]["a_star"]
ins.scatter([af], [mf], color=COLOUR["FTH0.1_FULL"], s=14, zorder=5)
ins.set_xlim(0.82, 0.98)
ins.set_ylim(-0.5e-4, 5.5e-4)
ins.set_title("inset: zeta and F_0.1 full, same well", fontsize=6.5, pad=2)
ins.tick_params(labelsize=6)
ins.grid(True, alpha=0.3)
a1.indicate_inset_zoom(ins, edgecolor="0.3", alpha=0.6)

# --- (1,0) dip location + positivity ---
a2 = ax[1, 0]
names = ORDER
xpos = np.arange(len(names))
for i, n in enumerate(names):
    dip = d["results"][n]["dip"]
    edge = dip["a_star"]
    if dip["dip_present_near_hint"]:
        a2.scatter([i], [edge], color=COLOUR[n], s=80, zorder=4)
        a2.vlines(i, 0.60, edge, color=COLOUR[n], lw=2.2)
    else:
        a2.scatter([i], [edge], facecolors="none", edgecolors=COLOUR[n],
                   s=80, lw=1.7, zorder=4)
a2.axhline(zstar, color="k", lw=0.7, ls=":", alpha=0.8)
a2.axhline(HINT, color="0.3", lw=0.6, ls="--", alpha=0.7)
a2.set_xticks(xpos)
a2.set_xticklabels([LABEL[n] for n in names], rotation=25, ha="right", fontsize=7.5)
a2.set_ylim(0.52, 1.32)
a2.set_ylabel("a")
a2.set_title("Dip near 0.90005  (filled = interior dip in [0.60, 1.20];\n"
             "open = no dip, window-edge argmin)")
for i, n in enumerate(names):
    dip = d["results"][n]["dip"]
    ok = dip["n_neg_margin_on_scan"] == 0 and dip["margin_at_a_star"] > 0
    tag = "m > 0" if ok else "sign change"
    a2.text(i, 1.295, tag, ha="center", va="top", fontsize=6.4,
            color="0.2" if ok else "tab:red")
a2.grid(True, axis="y", alpha=0.3)

# --- (1,1) min Ndet, symlog so zeta and the sign-flips share an axis ---
a3 = ax[1, 1]
mins = [d["results"][n]["triple_summary"]["min_Ndet"] for n in names]
negs = [d["results"][n]["triple_summary"]["n_Ndet_negative"] for n in names]
ntot = [d["results"][n]["triple_summary"]["n_triples"] for n in names]
cols = [COLOUR[n] for n in names]
a3.bar(xpos, mins, color=cols, edgecolor="k", lw=0.4, width=0.7)
a3.axhline(0.0, color="k", lw=0.7)
a3.set_yscale("symlog", linthresh=0.2)
a3.set_xticks(xpos)
a3.set_xticklabels([LABEL[n] for n in names], rotation=25, ha="right", fontsize=7.5)
a3.set_ylabel("min Ndet on the (0, s, t) grid  (symlog)")
a3.set_title("Three-point Krein det / (m(s) m(t-s) m(t))")
for i, (mn, ng, nt) in enumerate(zip(mins, negs, ntot)):
    if mn is None:
        continue
    label = "%.3g\n(%d/%d neg)" % (mn, ng, nt)
    if mn >= 0:
        a3.text(i, mn * 1.15 if mn > 0.2 else mn + 0.08, label,
                ha="center", va="bottom", fontsize=6.3)
    else:
        a3.text(i, mn * 1.15 if mn < -0.2 else mn - 0.08, label,
                ha="center", va="top", fontsize=6.3)
a3.set_ylim(-400, 2000)
a3.grid(True, axis="y", alpha=0.3)

fig.suptitle(
    "Round 37  —  Flint's two-point dip / three-point Krein determinant  "
    "(NUMERICAL; no zeta zeros as inputs)",
    fontsize=11,
)
fig.tight_layout(rect=[0, 0, 1, 0.96])
out = os.path.join(HERE, "fig1_three_point.png")
fig.savefig(out, dpi=160)
print("wrote", out)
