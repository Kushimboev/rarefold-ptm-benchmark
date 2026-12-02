#!/usr/bin/env python3
"""Fig. 4 — anatomiya: (a) CSO_9szn_A_271 (lokal ±5 backbone bo'yicha eksperimentga tekislangan; yon zanjirlar; O — sharcha);
(b) OCS_9ubf_A_46 — Boltz-2 OD2 ni o'chiradi (CCD leaving belgisi), AF3 uchala O ni quradi. Raqamlar results_<model>.tsv dan."""
import csv, matplotlib
import os
matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.image as mpimg
from matplotlib.lines import Line2D
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
COL = {"rarefold": "#eb6834", "boltz": "#2a78d6", "chai": "#1baf7a", "af3": "#e87ba4"}
NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
import sys; sys.path.insert(0, f"{BASE}/scripts"); import main_sel as MS   # R29: 5 namuna
def val(m, s):
    for r in MS.results_rows(m):
        if r["site"] == s: return float(r["rmsd_added"]), float(r["plddt_mod"])
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw=dict(width_ratios=[1.25, 1]))
ax.imshow(mpimg.imread(f"{BASE}/paper/figures/anatomy/CSO_9szn_A_271.png")); ax.axis("off")
ax.set_title("A  CSO, PDB 9SZN A:271", loc="left", fontsize=9, fontweight="bold")
h = [Line2D([], [], marker="o", ls="-", color="#3a3a3a", markerfacecolor="red", label="crystal structure")]
for m in COL:
    r, p = val(m, "CSO_9szn_A_271")
    h.append(Line2D([], [], marker="o", ls="-", color=COL[m], label=f"{NAME[m]}: {r:.2f} Å, pLDDT {p:.0f}"))
ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=6.5, frameon=False, handlelength=1.6, ncol=1)
bx.imshow(mpimg.imread(f"{BASE}/paper/figures/anatomy/OCS_9ubf_A_46_b.png")); bx.axis("off")
bx.set_title("B  OCS, PDB 9UBF A:46 (view down S)", loc="left", fontsize=9, fontweight="bold")
hb = [Line2D([], [], marker="o", ls="", color="red", label="crystal: OD1, OD2, OD3"),
      Line2D([], [], marker="o", ls="", color=COL["af3"], label="AlphaFold 3 (and Chai-1): 3 O"),
      Line2D([], [], marker="o", ls="", color=COL["boltz"], label="Boltz-2: 2 O — OD2 dropped\n(CCD flags OD2 as a leaving atom)")]
bx.legend(handles=hb, loc="upper center", fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{BASE}/paper/figures/fig4_anatomy.{ext}", dpi=300, facecolor="white", bbox_inches="tight")
print("ok")
