#!/usr/bin/env python3
"""Fig. 3 — ishonch: (A) pLDDT bin bo'yicha halokatli (> 2 A) ulushi, PTM (yaxlit chiziq) vs o'sha saytlardagi qo'shni kanonik
yon zanjirlar (uzuq chiziq), har model; (B) pLDDT >= 90 da halokatli ulush — PTM vs kanonik (asosiy raqam). Ma'lumot: r26_points_<model>.tsv
(R26 skripti, R18 dan o'tgan saytlar). Chiqish: paper/figures/fig3_overconfidence.{png,pdf} + fig3_data.tsv"""
import csv, numpy as np, matplotlib
import os
matplotlib.use("Agg"); import matplotlib.pyplot as plt
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
M = ["rarefold", "boltz", "chai", "af3"]; NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
COL = {"rarefold": "#eb6834", "boltz": "#2a78d6", "chai": "#1baf7a", "af3": "#e87ba4"}; MK = {"rarefold": "s", "boltz": "o", "chai": "^", "af3": "D"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
BINS = [("<80", 0, 80), ("80–90", 80, 90), ("≥90", 90, 101)]
# Faqat oksidlangan Cys/Met — to'rt model taqqoslanadigan yagona umumiy qamrov (Chai/AF3 faqat shu sinfda yuritilgan)
import sys; sys.path.insert(0, f"{BASE}/scripts"); import main_sel as MS
pts = {m: [r for r in csv.DictReader(open(f"{BASE}/benchmark/r26_points_{m}{MS.SUF}.tsv"), delimiter="\t") if r["chem"] == "oxidation"] for m in M}
def rate(rows, lo, hi):
    v = [int(r["catastrophic"]) for r in rows if lo <= float(r["plddt"]) < hi]
    return (100 * np.mean(v), len(v)) if len(v) >= 5 else (np.nan, len(v))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "xtick.color": INK, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw=dict(width_ratios=[1.3, 1]))
out = open(f"{BASE}/paper/figures/fig3_data{MS.SUF}.tsv", "w"); out.write("model\tkind\tbin\tcatastrophic_pct\tn\n")
for m in M:
    for kind, ls in (("ptm", "-"), ("canonical", "--")):
        rows = [r for r in pts[m] if r["kind"] == kind]; ys, ns = zip(*[rate(rows, lo, hi) for _, lo, hi in BINS])
        for (b, _, _), y, n in zip(BINS, ys, ns): out.write(f"{m}\t{kind}\t{b}\t{y:.1f}\t{n}\n")
        ax.plot(range(3), ys, ls=ls, color=COL[m], lw=1.8 if kind == "ptm" else 1.2, marker=MK[m], markersize=5 if kind == "ptm" else 4,
                markerfacecolor=COL[m] if kind == "ptm" else "white", markeredgecolor=COL[m], alpha=1 if kind == "ptm" else 0.85)
out.close()
ax.set_xticks(range(3)); ax.set_xticklabels([b for b, _, _ in BINS]); ax.set_xlabel("residue pLDDT")
ax.set_ylabel("catastrophic placements, > 2 Å (%)"); ax.set_ylim(0, 135); ax.set_yticks(range(0, 101, 20)); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.set_title("A  Error rate by confidence (oxidised Cys/Met)", loc="left", fontsize=10, fontweight="bold", color=INK)
h = [plt.Line2D([], [], marker=MK[m], ls="-", color=COL[m], label=NAME[m]) for m in M] + \
    [plt.Line2D([], [], ls="-", color=MUTED, label="PTM added atoms"), plt.Line2D([], [], ls="--", color=MUTED, marker="o", markerfacecolor="white", label="neighbour canonical side chains")]
ax.legend(handles=h, fontsize=6.5, frameon=False, loc="upper right", ncol=2)
y = np.arange(len(M))[::-1]
for i, m in enumerate(M):
    p, pn = rate([r for r in pts[m] if r["kind"] == "ptm"], 90, 101); c, cn = rate([r for r in pts[m] if r["kind"] == "canonical"], 90, 101)
    bx.plot([c, p], [y[i], y[i]], color=GRID, lw=5, solid_capstyle="round", zorder=1)
    bx.scatter([c], [y[i]], marker=MK[m], s=44, facecolor="white", edgecolor=COL[m], linewidth=1.6, zorder=3)
    bx.scatter([p], [y[i]], marker=MK[m], s=52, color=COL[m], edgecolor="white", linewidth=1.2, zorder=3)
    bx.text(p + 3, y[i] + 0.18, f"{p:.0f}% (n={pn})", fontsize=7, color=INK); bx.text(c, y[i] - 0.36, f"{c:.0f}%", fontsize=7, color=MUTED, ha="center")
bx.set_yticks(y); bx.set_yticklabels([NAME[m] for m in M]); bx.set_xlim(0, 115); bx.set_ylim(-0.7, len(M) - 0.3)
bx.set_xlabel("catastrophic at pLDDT ≥ 90 (%)"); bx.grid(axis="x", color=GRID, lw=0.8); bx.set_axisbelow(True)
bx.set_title("B  Confident yet wrong", loc="left", fontsize=10, fontweight="bold", color=INK)
bx.text(0.98, 0.02, "open = canonical, filled = PTM", transform=bx.transAxes, ha="right", fontsize=6.5, color=MUTED)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{BASE}/paper/figures/fig3_overconfidence{MS.SUF}.{ext}", dpi=300, facecolor="white")
print(open(f"{BASE}/paper/figures/fig3_data{MS.SUF}.tsv").read())
