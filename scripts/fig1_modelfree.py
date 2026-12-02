#!/usr/bin/env python3
"""Fig 1 — model-free limits (no predictor involved).
A: experimental noise floor on ADDED atoms per PTM code (pairs of independent crystal structures of the same
   UniProt site; local backbone window <= 0.5 A, same gate as p5_analyse). Median + IQR, n >= 5 pairs.
B: the four-point ruler per class from benchmark/baseline_trivial.tsv + noise floor:
   floor (experiment vs experiment) · oracle (best pre-cutoff library rotamer) · modal (standard model-free guess).
Output: paper/figures/fig1_modelfree.png (+ .pdf) and fig1_data.tsv"""
import csv, collections
import os
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
CLASS = {}
for c in "CSO CSD OCS MHO CSX".split(): CLASS[c] = "Cys/Met oxidation"  # = chem_class "oxidation"; CSS (persulfide) -> Other
for c in "SEP TPO PTR".split(): CLASS[c] = "Phosphorylation"
for c in "MLY MLZ M3L ALY".split(): CLASS[c] = "Lys methyl/acetyl"
COL = {"Cys/Met oxidation": "#2a78d6", "Phosphorylation": "#eb6834", "Lys methyl/acetyl": "#1baf7a", "Other": "#eda100"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e6e5e0"
def cls(c): return CLASS.get(c, "Other")
def fl(x):
    try: return float(x)
    except: return None
noise = list(csv.DictReader(open(f"{BASE}/benchmark/noise_floor.tsv"), delimiter="\t"))
by = collections.defaultdict(list)
for r in noise:
    if (fl(r["bb_rmsd"]) or 9) > 0.5: continue
    v = fl(r["loc_added"])
    if v is not None: by[r["code"]].append(v)
rows = [(c, np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v)) for c, v in by.items() if len(v) >= 5 and c != "MSE"]
rows.sort(key=lambda r: r[1])
base = list(csv.DictReader(open(f"{BASE}/benchmark/baseline_trivial.tsv"), delimiter="\t"))
lad = {}
for k in COL:
    codes = {c for c in by if cls(c) == k}
    fa = [x for c in codes for x in by[c]]
    orc = [fl(r["rmsd_oracle_added"]) for r in base if r["status"] == "OK" and r["code"] in codes and fl(r["rmsd_oracle_added"]) is not None]
    mod = [fl(r["rmsd_modal_added"]) for r in base if r["status"] == "OK" and r["code"] in codes and fl(r["rmsd_modal_added"]) is not None]
    if fa and orc and mod: lad[k] = (np.median(fa), np.median(orc), np.median(mod), len(fa), len(orc))
with open(f"{BASE}/paper/figures/fig1_data.tsv", "w") as o:
    o.write("panel\tkey\tmedian\tq25\tq75\tn\n")
    for c, m, a, b, n in rows: o.write(f"A\t{c}\t{m:.3f}\t{a:.3f}\t{b:.3f}\t{n}\n")
    for k, (f_, o_, m_, n1, n2) in lad.items(): o.write(f"B\t{k}\tfloor={f_:.3f};oracle={o_:.3f};modal={m_:.3f}\t\t\tpairs={n1};sites={n2}\n")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 4.6), gridspec_kw=dict(width_ratios=[1.15, 1]))
for i, (c, m, a, b, n) in enumerate(rows):
    col = COL[cls(c)]
    ax.plot([a, b], [i, i], color=col, lw=2, solid_capstyle="round", zorder=2)
    ax.scatter([m], [i], s=34, color=col, edgecolor="white", linewidth=1.5, zorder=3)
    ax.text(max(b, m) + 0.06, i, f"n={n}", va="center", fontsize=7, color=MUTED)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=7.5)
ax.set_xlabel("Added-atom RMSD between two crystal structures (Å)")
ax.set_xlim(0, max(r[3] for r in rows) + 0.6); ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.set_title("A  Experimental noise floor per PTM", loc="left", fontsize=10, color=INK, fontweight="bold")
handles = [plt.Line2D([], [], marker="o", ls="", color=v, markersize=6, label=k) for k, v in COL.items()]
ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=7.5)
keys = [k for k in COL if k in lad]
marks = [("floor", 0, "o"), ("oracle", 1, "D"), ("modal", 2, "s")]
for j, k in enumerate(keys):
    f_, o_, m_, n1, n2 = lad[k]; y = len(keys) - 1 - j; col = COL[k]
    bx.plot([f_, m_], [y, y], color=GRID, lw=6, solid_capstyle="round", zorder=1)
    for lab, idx, mk in marks:
        v = lad[k][idx]
        bx.scatter([v], [y], marker=mk, s=46, color=col if lab != "modal" else "white", edgecolor=col, linewidth=1.8, zorder=3)
        dy = {"floor": -0.30, "oracle": 0.24, "modal": 0.24}[lab]
        bx.text(v, y + dy, f"{v:.2f}", ha="center", va="center", fontsize=7, color=INK)
    bx.text(m_ + 0.3, y, f"{m_/o_:.0f}× oracle", va="center", fontsize=7.5, color=MUTED)
bx.set_yticks(range(len(keys))); bx.set_yticklabels(list(reversed(keys)), fontsize=8)
bx.set_xlabel("Added-atom RMSD to the crystal structure (Å)"); bx.set_ylim(-0.6, len(keys) - 0.3)
bx.set_xlim(0, max(v[2] for v in lad.values()) + 1.6); bx.grid(axis="x", color=GRID, lw=0.8); bx.set_axisbelow(True)
bx.set_title("B  Model-free ruler", loc="left", fontsize=10, color=INK, fontweight="bold")
mh = [plt.Line2D([], [], marker=mk, ls="", color=MUTED, markerfacecolor=(MUTED if lab != "modal" else "white"), markersize=6,
                 label={"floor": "noise floor", "oracle": "oracle rotamer", "modal": "modal rotamer (model-free)"}[lab]) for lab, _, mk in marks]
bx.legend(handles=mh, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False, fontsize=7)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{BASE}/paper/figures/fig1_modelfree.{ext}", dpi=300, facecolor="white")
print(open(f"{BASE}/paper/figures/fig1_data.tsv").read())
