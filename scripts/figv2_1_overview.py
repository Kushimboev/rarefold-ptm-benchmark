#!/usr/bin/env python3
"""Manuscript v2, Fig. 1 — benchmark at a glance. A: workflow (census -> paired predictions -> local-frame measurement -> ruler).
B: the ruler (floor, oracle, guess) with each model's oxidised-Cys/Met added-atom median and 95 % UniProt-cluster CI (table1_ci.tsv)."""
import os
import csv, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
ci = {(r["model"], r["measure"]): r for r in csv.DictReader(open(f"{BASE}/benchmark/table1_ci.tsv"), delimiter="\t")}
fig = plt.figure(figsize=(7.4, 5.0))
ax = fig.add_axes([0.0, 0.47, 1.0, 0.50]); ax.set_xlim(0, 100); ax.set_ylim(0, 50); ax.axis("off")
ax.text(0.6, 49, "A  One benchmark, four steps", fontweight="bold", fontsize=9.5, color=INK, va="top")
boxes = [
 ("1  Census of the PDB", ["212 022 PTM residues", "X-ray, ≤ 2.0 Å", "released ≥ 2025-07-01,", "after all training cut-offs", "PTM unseen at the site",
                          "replication set: 2024–25"],
  "173 sites; oxidised Cys/Met:\n35 sites, 25 proteins"),
 ("2  Predict", ["with the modification", "with the parent residue", "identical MSA, no templates", "5 samples (RareFold: 1),", "model's own top-ranked"],
  "RareFold · Boltz-2\nChai-1 · AlphaFold 3"),
 ("3  Measure locally", ["local residue frame", "backbone gate ≤ 1 Å (±5)", "neighbour side chains", "parent and added atoms", "residue pLDDT"],
  "PTM-specific error:\nadded atoms vs neighbours"),
 ("4  Read on the ruler", ["floor: crystal vs crystal", "oracle: best library rotamer", "guess: commonest rotamer", "catastrophic: > 2 Å", "rules fixed in advance"],
  "skill S: guess 0, oracle 1"),
]
W, G, x0 = 22.6, 2.3, 1.0
for i, (head, lines, foot) in enumerate(boxes):
    x = x0 + i * (W + G)
    ax.add_patch(FancyBboxPatch((x, 3), W, 40.5, boxstyle="round,pad=0.25,rounding_size=1.2", fc=PALE, ec=GRID, lw=0.8))
    ax.text(x + 1.2, 41.3, head, fontweight="bold", fontsize=8.3, color=INK, va="top")
    for k, l in enumerate(lines): ax.text(x + 1.2, 35.4 - k * 3.95, l, fontsize=7.2, color=INK if k < 5 else EXP, va="top")
    ax.add_patch(FancyBboxPatch((x + 0.9, 4.2), W - 1.8, 8.6, boxstyle="round,pad=0.2,rounding_size=0.8", fc="white", ec=MUTED, lw=0.7))
    ax.text(x + W / 2, 8.5, foot, fontsize=7.3, color=INK, ha="center", va="center", fontweight="normal")
    if i < 3: ax.add_patch(FancyArrowPatch((x + W + 0.15, 23), (x + W + G - 0.15, 23), arrowstyle="-|>", mutation_scale=9, color=MUTED, lw=1))
bx = fig.add_axes([0.20, 0.08, 0.74, 0.30])
bx.axvspan(0, ORACLE, color="#dfeee6", lw=0, zorder=0); bx.axvspan(CATA, 4.6, color="#f6e3dc", lw=0, zorder=0)
bx.text((CATA + 4.6) / 2, 4.45, "catastrophic (> 2 Å)", ha="center", va="center", fontsize=6.8, color=MUTED)
for v, lab in ((FLOOR, f"floor {FLOOR}"), (ORACLE, f"oracle {ORACLE}"), (GUESS, f"guess {GUESS}")):
    bx.axvline(v, color=MUTED, lw=0.9, ls="--" if v != GUESS else ":", zorder=1)
for v, lab, ha in ((FLOOR, f"floor {FLOOR:.2f}", "right"), (ORACLE, f"oracle {ORACLE:.2f}", "left"), (GUESS, f"model-free guess {GUESS:.2f}", "left")):
    bx.text(v + (0.04 if ha == "left" else -0.04), -0.75, lab, ha=ha, va="center", fontsize=7, color=MUTED)
for j, m in enumerate(M):
    y = 3 - j; r = ci[(m, "median_rmsd_added")]; md, lo, hi = float(r["value"]), float(r["ci_lo"]), float(r["ci_hi"])
    bx.plot([lo, hi], [y, y], color=COL[m], lw=2.2, solid_capstyle="round", zorder=2)
    bx.scatter([md], [y], marker=MK[m], s=52, color=COL[m], edgecolor="white", lw=1.2, zorder=3)
    bx.text(md, y + 0.24, f"{md:.2f} Å", ha="center", va="bottom", fontsize=7.4, color=INK)   # v7: hamma qiymat marker ustida, bir xil
import main_sel as MS
ACC = {r["site"]: r["acc"] for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
NS = {m: [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"] for m in M}
bx.set_yticks([3, 2, 1, 0]); bx.set_yticklabels([f"{NAME[m]} ({len(NS[m])} sites)" for m in M], fontsize=7.8)
bx.set_xlim(0, 4.6); bx.set_ylim(-1.2, 5.0); bx.spines["left"].set_visible(False); bx.tick_params(axis="y", length=0)
bx.set_xlabel("Added-atom RMSD to the crystal structure (Å), oxidised Cys/Met")
bx.set_title("B  The all-atom models land between the oracle and the guess", loc="left", fontweight="bold", color=INK, x=-0.262, pad=14)
bx.text(-0.262, 1.02, "median and 95 % UniProt-clustered CI; shaded: within the oracle (green), catastrophic (red)", transform=bx.transAxes, fontsize=7.8, color=MUTED, va="bottom")
save(fig, "fig1_overview"); print("ok")
