#!/usr/bin/env python3
"""Manuscript v2, Fig. 4 — confidence and sampling. A: catastrophic rate per residue-pLDDT bin, oxidised Cys/Met, PTM added atoms
(solid) vs neighbouring canonical side chains of the same proteins (dashed) (r26_points_<model>.tsv). B: catastrophic rate at
pLDDT >= 90, canonical -> PTM, oxidation and all classes (R30b). C: R31 — the five samples at every top-ranked catastrophic
oxidation site (r31_samples.tsv); best-of-5 is a diagnostic only."""
import csv, sys, collections
import numpy as np
sys.path.insert(0, "/home/md/Desktop/Shavkat_PhD/RareFold_PTM/scripts")
from figstyle import *
from matplotlib.lines import Line2D
import main_sel as MS
# R34 (2026-11-25): kanonik nuqtalar = qo'shni qoldiqlarning distal (Cgamma dan keyingi) atomlari (r34_points); PTM nuqtalari o'zgarmagan
pts = {m: [dict(r, kind="canonical" if r["kind"] == "canonical_dplus" else r["kind"]) for r in csv.DictReader(open(f"{BASE}/benchmark/r34_points_{m}.tsv"), delimiter="\t")] for m in M}
BINS = [("< 80", 0, 80), ("80–90", 80, 90), ("≥ 90", 90, 101)]
def rate(rows, lo, hi, nmin=5):
    v = [int(r["catastrophic"]) for r in rows if lo <= float(r["plddt"]) < hi]
    return (100 * np.mean(v) if len(v) >= nmin else np.nan), len(v)
fig = plt.figure(figsize=(7.4, 6.6))
ax = fig.add_axes([0.08, 0.60, 0.40, 0.32]); bx = fig.add_axes([0.66, 0.60, 0.32, 0.32]); cx = fig.add_axes([0.08, 0.07, 0.90, 0.36])
for m in M:
    for kind, ls in (("ptm", "-"), ("canonical", "--")):
        rows = [r for r in pts[m] if r["kind"] == kind and r["chem"] == "oxidation"]
        ys = [rate(rows, lo, hi)[0] for _, lo, hi in BINS]
        ax.plot(range(3), ys, ls=ls, color=COL[m], lw=1.9 if kind == "ptm" else 1.1, marker=MK[m], markersize=5 if kind == "ptm" else 4,
                markerfacecolor=COL[m] if kind == "ptm" else "white", markeredgecolor=COL[m])
ax.set_xticks(range(3)); ax.set_xticklabels([b for b, _, _ in BINS]); ax.set_xlabel("residue pLDDT"); ax.set_xlim(-0.2, 2.2)
ax.set_ylabel("catastrophic, > 2 Å (%)"); ax.set_ylim(0, 100); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
title(ax, "A", "PTM error stays high at high confidence", "oxidised Cys/Met; solid: PTM, dashed: matched canonical atoms")
ax.legend(handles=[Line2D([], [], marker=MK[m], ls="-", color=COL[m], markersize=5, label=NAME[m]) for m in M], loc="upper right",
          frameon=False, fontsize=7, ncol=2, columnspacing=0.8, handlelength=1.4, bbox_to_anchor=(1.0, 1.0))
rowsB = []
for grp, f in (("oxidation", lambda r: r["chem"] == "oxidation"), ("all classes", lambda r: True)):
    for m in M[1:]:
        p, npn = rate([r for r in pts[m] if r["kind"] == "ptm" and f(r)], 90, 101)
        c, ncn = rate([r for r in pts[m] if r["kind"] == "canonical" and f(r)], 90, 101)
        rowsB.append((grp, m, p, c, npn))
for k, (grp, m, p, c, n) in enumerate(rowsB):
    y = len(rowsB) - 1 - k - (0.6 if grp == "all classes" else 0)
    bx.plot([c, p], [y, y], color=GRID, lw=4, solid_capstyle="round", zorder=1)
    bx.scatter([c], [y], marker=MK[m], s=34, facecolor="white", edgecolor=COL[m], lw=1.4, zorder=3)
    bx.scatter([p], [y], marker=MK[m], s=40, color=COL[m], zorder=3)
    bx.text(p + 2.5, y, f"{p:.0f} %", va="center", fontsize=7.2, color=INK)
    bx.text(-1.5, y, NAME[m], va="center", ha="right", fontsize=7.6, color=INK)
for grp, y in (("oxidised Cys/Met", 5.45), ("all PTM classes", 1.85)):
    bx.text(-1.5, y, grp, ha="right", va="center", fontsize=7.4, color=MUTED, fontstyle="italic")
bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xlim(0, 62); bx.set_ylim(-1.1, 5.9)
bx.set_xlabel("catastrophic at pLDDT ≥ 90 (%)"); bx.grid(axis="x", color=GRID, lw=0.6); bx.set_axisbelow(True)
title(bx, "B", "Confident placements fail more often", "○ matched canonical atoms  ● PTM added atoms")
S = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/benchmark/r31_samples.tsv"), delimiter="\t"):
    if r["chem"] == "oxidation": S[(r["model"], r["site"])].append((int(r["top"]), float(r["rmsd_added"])))
x = 0; ticks = []
cx.axhspan(0, 1.0, color="#dfeee6", lw=0, zorder=0); cx.axhline(CATA, color=MUTED, lw=0.8, zorder=1)
for m in ("boltz", "chai", "af3"):
    sites = [(s, v) for (mm, s), v in S.items() if mm == m and [x_ for t, x_ in v if t == 1][0] > 2]
    sites.sort(key=lambda sv: [x_ for t, x_ in sv[1] if t == 1][0])
    x0 = x; resc = 0
    for s, v in sites:
        top = [x_ for t, x_ in v if t == 1][0]; oth = [x_ for t, x_ in v if t == 0]; best = min(x_ for _, x_ in v)
        cx.plot([x, x], [min(x_ for _, x_ in v), max(x_ for _, x_ in v)], color=GRID, lw=2.2, zorder=1, solid_capstyle="round")
        cx.scatter([x] * len(oth), oth, s=16, facecolor="white", edgecolor=COL[m], lw=1.1, marker=MK[m], zorder=2)
        cx.scatter([x], [top], s=40, color=COL[m], marker=MK[m], zorder=3, edgecolor="white", lw=0.8)
        if best <= 1.0: resc += 1; cx.scatter([x], [best], s=120, facecolor="none", edgecolor=INK, lw=1.1, zorder=4)
        x += 1
    ticks.append(((x0 + x - 1) / 2, f"{NAME[m]}\nrescued {resc}/{len(sites)}"))
    x += 1.6
cx.set_xticks([t for t, _ in ticks]); cx.set_xticklabels([l for _, l in ticks], fontsize=8); cx.tick_params(axis="x", length=0)
cx.set_xlim(-1, x - 1.0); cx.set_ylim(0, 6.2); cx.set_ylabel("added-atom RMSD (Å)"); cx.grid(axis="y", color=GRID, lw=0.6); cx.set_axisbelow(True)
cx.text(x - 1.3, 0.5, "within 1 Å", ha="right", va="center", fontsize=7.2, color=MUTED); cx.text(x - 1.3, 2.15, "catastrophic", ha="right", va="bottom", fontsize=7.2, color=MUTED)
title(cx, "C", "Within one seed, the correct rotamer is rarely sampled",
      "every top-ranked catastrophic oxidation site; ● top-ranked sample, ○ the other four; black ring: a sample within 1 Å")
save(fig, "fig4_confidence"); print("ok", [(g, m, round(p), round(c, 1)) for g, m, p, c, n in rowsB])
