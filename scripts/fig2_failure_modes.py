#!/usr/bin/env python3
"""Fig. 2 — ikki xato rejimi (oksidlangan Cys/Met, R18 dan o'tgan saytlar). Har model uchun uch o'lchov (median + IQR):
(1) qo'shni kanonik yon zanjirlar (+-8 qoldiq, canon bashorat, sayt medianalari), (2) PTM ning ota atomlari (canon bashorat),
(3) PTM ning qo'shilgan atomlari (mod bashorat). Chizg'ich (modelsiz): pol, oracle, modal; halokatli chegara 2 A.
Ranglar + marker shakli (CVD uchun ikkilamchi kodlash). Chiqish: paper/figures/fig2_failure_modes.{png,pdf} + fig2_data.tsv"""
import csv, numpy as np, matplotlib
import os
matplotlib.use("Agg"); import matplotlib.pyplot as plt
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
M = ["rarefold", "boltz", "chai", "af3"]; NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
COL = {"rarefold": "#eb6834", "boltz": "#2a78d6", "chai": "#1baf7a", "af3": "#e87ba4"}; MK = {"rarefold": "s", "boltz": "o", "chai": "^", "af3": "D"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
def fl(x):
    try: return float(x)
    except: return None
import sys; sys.path.insert(0, f"{BASE}/scripts"); import main_sel as MS
data = {}
for m in M:
    R = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    nb = [fl(r["neighbor_sc_rmsd_median"]) for r in csv.DictReader(open(f"{BASE}/benchmark/neighbors_{m}{MS.SUF}.tsv"), delimiter="\t") if r["chem"] == "oxidation"]
    data[m] = {"neighbour canonical\nside chains": [x for x in nb if x is not None],
               "PTM parent atoms\n(unmodified prediction)": [fl(r["rmsd_canon_parent"]) for r in R if fl(r["rmsd_canon_parent"]) is not None],
               "PTM added atoms\n(modified prediction)": [fl(r["rmsd_added"]) for r in R if fl(r["rmsd_added"]) is not None]}
cats = list(next(iter(data.values())).keys())
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "xtick.color": INK, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(7.2, 4.0))
off = {m: (i - 1.5) * 0.17 for i, m in enumerate(M)}
with open(f"{BASE}/paper/figures/fig2_data{MS.SUF}.tsv", "w") as o:
    o.write("model\tmeasure\tn\tmedian\tq25\tq75\n")
    for j, c in enumerate(cats):
        for m in M:
            v = np.array(data[m][c]); q1, md, q3 = np.percentile(v, [25, 50, 75]); x = j + off[m]
            ax.plot([x, x], [q1, q3], color=COL[m], lw=2, solid_capstyle="round", zorder=2)
            ax.scatter([x], [md], marker=MK[m], s=46, color=COL[m], edgecolor="white", linewidth=1.2, zorder=3)
            if j == 2: ax.text(x - 0.05, md, f"{md:.2f}", ha="right", va="center", fontsize=7, color=INK)
            o.write(f"{m}\t{c.splitlines()[0]}\t{len(v)}\t{md:.3f}\t{q1:.3f}\t{q3:.3f}\n")
for y, lab, ls, dy in ((0.32, "noise floor 0.32", ":", -0.10), (0.41, "oracle 0.41", "--", 0.10), (2.0, "catastrophic 2 Å", "-", 0), (4.17, "model-free guess 4.17", "-.", 0)):
    ax.hlines(y, 1.62, 2.40, color=MUTED, lw=0.9, ls=ls, zorder=1)
    ax.text(2.45, y + dy, lab, va="center", ha="left", fontsize=7, color=MUTED)
ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, fontsize=8.5); ax.set_xlim(-0.5, 3.2)
ax.set_ylabel("RMSD to crystal structure (Å), local frame"); ax.set_ylim(0, 5.2); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
h = [plt.Line2D([], [], marker=MK[m], ls="-", color=COL[m], markeredgecolor="white", markersize=7, label=NAME[m]) for m in M]
ax.legend(handles=h, loc="upper left", frameon=False, fontsize=8, ncol=4)
ax.set_title("Oxidised Cys/Met: where each model fails", loc="left", fontsize=10, fontweight="bold", color=INK)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{BASE}/paper/figures/fig2_failure_modes{MS.SUF}.{ext}", dpi=300, facecolor="white")
print(open(f"{BASE}/paper/figures/fig2_data{MS.SUF}.tsv").read())
