#!/usr/bin/env python3
"""Manuscript v2, Fig. 3 — where and how the models fail (oxidised Cys/Met, main mode R29).
A: per-site RMSD (dots) and median (bar) for neighbouring canonical side chains, parent atoms (unmodified prediction), added atoms.
B: physical-validity audit (R28): closest approach of added atoms to another residue, catastrophic placements only.
C, D: anatomy renders (paper/figures/anatomy, made by p17/fig4 pipeline)."""
import os
import csv, sys
import numpy as np, matplotlib.image as mpimg
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from matplotlib.lines import Line2D
import main_sel as MS
fl = lambda x: float(x) if x not in ("", "None", "nan", None) else None
rng = np.random.default_rng(7)
data = {}
for m in M:
    R = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    # R34 (2026-11-25): qo'shni kanonik qoldiqlarning distal (Cgamma dan keyingi) atomlari — qo'shilgan atomlarga chi-chuqurlik bo'yicha mos nazorat
    nb = [fl(r["neighbour_dplus_median"]) for r in csv.DictReader(open(f"{BASE}/benchmark/r34_sites.tsv"), delimiter="\t") if r["model"] == m and r["chem"] == "oxidation"]
    data[m] = [[x for x in nb if x is not None], [fl(r["rmsd_canon_parent"]) for r in R if fl(r["rmsd_canon_parent"]) is not None],
               [fl(r["rmsd_added"]) for r in R if fl(r["rmsd_added"]) is not None]]
fig = plt.figure(figsize=(7.4, 7.3))
ax = fig.add_axes([0.08, 0.57, 0.53, 0.36]); bx = fig.add_axes([0.78, 0.57, 0.21, 0.36])
cats = ["neighbouring canonical\nresidues, beyond Cγ", "parent atoms\n(unmodified prediction)", "added atoms\nof the PTM"]
for j in range(3):
    if j == 2: ax.axvspan(j - 0.48, j + 0.48, color=PALE, zorder=0, lw=0)
    for i, m in enumerate(M):
        v = np.array(data[m][j]); x = j + (i - 1.5) * 0.2
        ax.scatter(x + rng.uniform(-0.05, 0.05, len(v)), np.clip(v, 0.03, None), s=7, color=COL[m], alpha=0.45, lw=0, zorder=2, marker=MK[m])
        md = np.median(v); ax.plot([x - 0.08, x + 0.08], [md, md], color=COL[m], lw=2.6, solid_capstyle="round", zorder=4)
        ax.plot([x - 0.08, x + 0.08], [md, md], color="white", lw=4.2, solid_capstyle="round", zorder=3)
        if j == 2: ax.text(x, 9.0 if i % 2 == 0 else 6.3, f"{md:.2f}", ha="center", fontsize=7.2, color=INK)
ax.set_yscale("log"); ax.set_ylim(0.03, 12); ax.set_yticks([0.05, 0.1, 0.2, 0.5, 1, 2, 5]); ax.set_yticklabels(["0.05", "0.1", "0.2", "0.5", "1", "2", "5"])
for v, lab, ls in ((FLOOR, "floor", "--"), (CATA, "catastrophic", "-"), (GUESS, "guess", ":")):
    ax.axhline(v, color=MUTED, lw=0.8, ls=ls, zorder=1); ax.text(2.52, v, lab, fontsize=6.8, color=MUTED, va="center")
ax.set_xticks(range(3)); ax.set_xticklabels(cats, fontsize=7.8); ax.tick_params(axis="x", length=0); ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("RMSD to crystal, local frame (Å)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
title(ax, "A", "All-atom models err at the added atoms", "dots: sites; bars: medians; canonical: atoms beyond Cγ; RareFold errs everywhere")
ax.legend(handles=[Line2D([], [], marker=MK[m], ls="", color=COL[m], markersize=5.5, label=NAME[m]) for m in M], loc="upper left",
          ncol=2, frameon=False, fontsize=7.2, handletextpad=0.3, columnspacing=0.8)
cl = [r for r in csv.DictReader(open(f"{BASE}/benchmark/r28_clash.tsv"), delimiter="\t") if r["chem"] == "oxidation" and float(r["rmsd_added"]) > 2]
bx.axhspan(0, 2.2, color="#f6e3dc", lw=0, zorder=0); bx.text(3.45, 1.15, "clash\n< 2.2 Å", fontsize=6.8, color=MUTED, ha="right", va="center")
for i, m in enumerate(M):
    v = np.array([fl(r["min_dist_pred"]) for r in cl if r["model"] == m and fl(r["min_dist_pred"]) is not None])
    bx.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=14, color=COL[m], marker=MK[m], alpha=0.8, lw=0, zorder=2)
    bx.text(i, 5.75, f"{int((v < 2.2).sum())}/{len(v)}", ha="center", fontsize=7.4, color=INK, fontweight="bold")
bx.set_xticks(range(4)); bx.set_xticklabels(["RF", "Boltz", "Chai", "AF3"], fontsize=7.4, rotation=0); bx.tick_params(axis="x", length=0)
bx.set_ylim(0, 6.1); bx.set_xlim(-0.5, 3.5); bx.set_ylabel("closest approach (Å)"); bx.grid(axis="y", color=GRID, lw=0.6); bx.set_axisbelow(True)
title(bx, "B", "Their errors are clash-free", "catastrophic placements; n clashing / n")
def val(m, s):
    for r in MS.results_rows(m):
        if r["site"] == s: return float(r["rmsd_added"]), float(r["plddt_mod"])
cx = fig.add_axes([0.02, 0.07, 0.52, 0.36]); dx = fig.add_axes([0.60, 0.07, 0.36, 0.36])
cx.imshow(mpimg.imread(f"{FIG}/anatomy/MHO_9ubf_A_67_v5.png")[110:890, 200:1080]); cx.axis("off")   # v6 (2026-12-02): density to'ri + atom nomlari (p17e)
title(cx, "C", "Confidently wrong: MHO 67, PDB 9UBF", "oxygen misplaced; Boltz-2 and AlphaFold 3 invert the sulfur")
h = [Line2D([], [], marker="o", ls="-", color="#3a3a3a", markerfacecolor="red", label="crystal; mesh 2mFo−DFc 1.0σ")]
for m in M:
    r, p = val(m, "MHO_9ubf_A_67"); h.append(Line2D([], [], marker=MK[m], ls="-", color=COL[m], label=f"{NAME[m]}  {r:.2f} Å · pLDDT {p:.0f}"))
cx.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.02), fontsize=7, frameon=False, ncol=2, handlelength=1.5, columnspacing=1.0)

dx.imshow(mpimg.imread(f"{FIG}/anatomy/OCS_9ubf_A_46_b.png")[230:790, 140:800]); dx.axis("off")
title(dx, "D", "A dictionary flag deletes an oxygen", "OCS 46, PDB 9UBF, viewed down the sulfur")
hb = [Line2D([], [], marker="o", ls="", color="red", label="crystal: three oxygens"),
      Line2D([], [], marker="o", ls="", color=COL["af3"], label="AlphaFold 3: three (Chai-1 likewise, not drawn)"),
      Line2D([], [], marker="o", ls="", color=COL["boltz"], label="Boltz-2: two (CCD leaving atom)")]
dx.legend(handles=hb, loc="upper center", bbox_to_anchor=(0.5, 0.02), fontsize=7, frameon=False)
save(fig, "fig3_failure"); print("ok", {m: [round(float(np.median(v)), 2) for v in data[m]] for m in M})
