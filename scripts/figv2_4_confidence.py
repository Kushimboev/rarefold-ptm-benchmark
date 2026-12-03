#!/usr/bin/env python3
"""Manuscript Fig. 4 — confidence and sampling.
A: catastrophic rate per residue-pLDDT bin, oxidised Cys/Met, one small panel per model: PTM added atoms (solid) vs matched
   distal canonical atoms of the same proteins (dashed) (r34_points_<model>.tsv); number of PTM sites per bin under each bin.
B: catastrophic rate at pLDDT >= 90, canonical vs PTM, with the PTM/canonical ratio and its 95 % UniProt-clustered CI (S14; R42 post hoc).
C: R31 — the five samples at every top-ranked catastrophic oxidation site (r31_samples.tsv); best-of-5 is a diagnostic only.
D: R37 — median added-atom RMSD of the top-ranked and of the best sample, 5 samples of seed 42 -> 25 samples of five seeds
   (r37_samples.tsv for seed 42, r37_summary.tsv for 25 samples), same gated oxidation sites.
v7 (2026-12-03): redrawn after the external visual review (small multiples in A, wider B, panel D, printed width, palette)."""
import os, csv, sys, collections, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from matplotlib.lines import Line2D
import main_sel as MS
pts = {m: [dict(r, kind="canonical" if r["kind"] == "canonical_dplus" else r["kind"]) for r in csv.DictReader(open(f"{BASE}/benchmark/r34_points_{m}.tsv"), delimiter="\t")] for m in M}
BINS = [("< 80", 0, 80), ("80–90", 80, 90), ("≥ 90", 90, 101)]
def rate(rows, lo, hi, nmin=5):
    v = [int(r["catastrophic"]) for r in rows if lo <= float(r["plddt"]) < hi]
    return (100 * np.mean(v) if len(v) >= nmin else np.nan), len(v)
fig = plt.figure(figsize=(FIGW, 6.9))
# ---------------- A: small multiples ----------------
AX = {}; L, B_, Wd, Ht, gx, gy = 0.085, 0.585, 0.19, 0.128, 0.03, 0.088
for k, m in enumerate(M):
    r_, c_ = divmod(k, 2)
    a = fig.add_axes([L + c_ * (Wd + gx), B_ + (1 - r_) * (Ht + gy), Wd, Ht]); AX[m] = a
    ptm = [r for r in pts[m] if r["kind"] == "ptm" and r["chem"] == "oxidation"]
    can = [r for r in pts[m] if r["kind"] == "canonical" and r["chem"] == "oxidation"]
    yp = [rate(ptm, lo, hi) for _, lo, hi in BINS]; yc = [rate(can, lo, hi)[0] for _, lo, hi in BINS]
    a.plot([x + 0.05 for x in range(3)], yc, ls=(0, (3, 1.6)), color=COL[m], lw=1.2, marker=MK[m], markersize=4, markerfacecolor="white", markeredgecolor=COL[m])
    a.plot([x - 0.05 for x in range(3)], [y for y, _ in yp], ls="-", color=COL[m], lw=2.0, marker=MK[m], markersize=5)   # small dodge: PTM and canonical markers never hide each other
    for j, (y, n) in enumerate(yp):
        if np.isnan(y): a.text(j, 93, "PTM n < 5", ha="center", va="center", fontsize=7.2, color=MUTED, fontstyle="italic")
    a.set_xticks(range(3)); a.set_xticklabels([f"{b}\n({n})" for (b, _, _), (_, n) in zip(BINS, yp)], fontsize=7.2)
    a.set_xlim(-0.35, 2.35); a.set_ylim(0, 100); a.set_yticks([0, 50, 100]); a.tick_params(axis="y", labelsize=7.2); a.grid(axis="y", color=GRID, lw=0.6); a.set_axisbelow(True)
    a.set_title(NAME[m], loc="left", fontsize=7.4, fontweight="bold", color=INK, pad=2)
    if c_ == 1: a.set_yticklabels([])
fig.text(L - 0.005, 0.975, "A  PTM error stays high at high pLDDT", fontweight="bold", fontsize=9.5, color=INK, va="bottom")
fig.text(L - 0.005, 0.957, "oxidised Cys/Met; solid: PTM; dashed: matched canonical", fontsize=7.6, color=MUTED, va="bottom")
fig.text(0.02, B_ + Ht + gy / 2, "catastrophic, > 2 Å (%)", rotation=90, ha="center", va="center", fontsize=8.4, color=INK)
fig.text(L + Wd + gx / 2, B_ - 0.075, "residue pLDDT (PTM sites per bin)", ha="center", va="center", fontsize=8.4, color=INK)
# ---------------- B ----------------
bx = fig.add_axes([0.70, 0.585, 0.275, 0.365])
S14 = {(r[0], r[1]): r for r in csv.reader(open(f"{BASE}/paper/supplement/S14_matched_distal_control.tsv"), delimiter="\t")}
R42 = json.load(open(f"{BASE}/benchmark/r42_strata.json"))
def _ci(s):
    a, b = s.split(" [", 1); lo, hi = b.rstrip("]").split("–"); return float(a), float(lo), float(hi)
rowsB = []
for grp, f, src in (("oxidised Cys/Met", lambda r: r["chem"] == "oxidation", "oxidised Cys/Met"), ("all PTM classes", lambda r: True, "all classes"),
                    ("all but methyl-Lys (post hoc)", lambda r: r["chem"] != "methyl", None)):
    for m in M[1:]:
        p, npn = rate([r for r in pts[m] if r["kind"] == "ptm" and f(r)], 90, 101)
        c, ncn = rate([r for r in pts[m] if r["kind"] == "canonical" and f(r)], 90, 101)
        if src: q, lo, hi = _ci(S14[(NAME[m], src)][10])
        else: x = R42[m]["A2"]["no_methyl"]; q, lo, hi = x["ratio"], x["ratio_ci"][0], x["ratio_ci"][1]
        rowsB.append((grp, m, p, c, npn, q, lo, hi))
ys = []; y = 0
for k, row in enumerate(rowsB):
    if k and row[0] != rowsB[k - 1][0]: y -= 1.25
    ys.append(y); y -= 1.0
for y, (grp, m, p, c, n, q, lo, hi) in zip(ys, rowsB):
    sig = lo > 1.0
    bx.plot([c, p], [y, y], color=GRID if sig else "#efeeea", lw=4, solid_capstyle="round", zorder=1)
    bx.scatter([c], [y], marker=MK[m], s=28, facecolor="white", edgecolor=COL[m], lw=1.3, zorder=3)
    bx.scatter([p], [y], marker=MK[m], s=34, color=COL[m], zorder=3)
    _f = lambda v: f"{v:.2f}" if 0.95 < v < 1.05 else f"{v:.1f}"
    bx.text(52, y, f"{q:.1f}× [{_f(lo)}–{hi:.1f}]", va="center", fontsize=7.2, color=INK if sig else MUTED, fontstyle="normal" if sig else "italic", clip_on=False)
    bx.text(-2, y, NAME[m], va="center", ha="right", fontsize=7.2, color=INK)
for grp in dict.fromkeys(r[0] for r in rowsB):
    y0 = ys[[r[0] for r in rowsB].index(grp)] + 0.72
    bx.text(0.5, y0, grp, ha="left", va="center", fontsize=7.2, color=MUTED, fontstyle="italic")
bx.text(52, max(ys) + 0.72, "ratio [95 % CI]", fontsize=7.2, color=MUTED, va="center", clip_on=False)
bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xlim(0, 85); bx.set_xticks([0, 20, 40]); bx.spines["bottom"].set_bounds(0, 50); bx.set_ylim(min(ys) - 0.7, max(ys) + 1.3)
bx.set_xlabel("catastrophic at pLDDT ≥ 90 (%)", x=0.30); bx.set_axisbelow(True)
for gx_ in (20, 40): bx.plot([gx_, gx_], [min(ys) - 0.7, max(ys) + 1.3], color=GRID, lw=0.6, zorder=0)
bx.set_title("B  Failures at pLDDT ≥ 90", loc="left", fontweight="bold", color=INK, x=-0.34, pad=14)
bx.text(-0.34, 1.015, "open: canonical; filled: PTM; grey italic: CI spans 1", transform=bx.transAxes, fontsize=7.6, color=MUTED, va="bottom")
# ---------------- C ----------------
cx = fig.add_axes([0.085, 0.075, 0.545, 0.37])
S = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/benchmark/r31_samples.tsv"), delimiter="\t"):
    if r["chem"] == "oxidation": S[(r["model"], r["site"])].append((int(r["top"]), float(r["rmsd_added"])))
x = 0; ticks = []
cx.axhspan(0, 1.0, facecolor="#e8eef4", lw=0, zorder=0); cx.axhline(CATA, color=MUTED, lw=0.8, zorder=1); cx.axhline(1.0, color="#9fb3c8", lw=0.8, ls=(0, (3, 2)), zorder=1)
for m in ("boltz", "chai", "af3"):
    sites = [(s, v) for (mm, s), v in S.items() if mm == m and [x_ for t, x_ in v if t == 1][0] > 2]
    sites.sort(key=lambda sv: [x_ for t, x_ in sv[1] if t == 1][0])
    x0 = x; resc = 0
    for s, v in sites:
        top = [x_ for t, x_ in v if t == 1][0]; oth = [x_ for t, x_ in v if t == 0]; best = min(x_ for _, x_ in v)
        cx.plot([x, x], [min(x_ for _, x_ in v), max(x_ for _, x_ in v)], color=GRID, lw=2.2, zorder=1, solid_capstyle="round")
        cx.scatter([x] * len(oth), oth, s=15, facecolor="white", edgecolor=COL[m], lw=1.1, marker=MK[m], zorder=2)
        cx.scatter([x], [top], s=36, color=COL[m], marker=MK[m], zorder=3, edgecolor="white", lw=0.7)
        if best <= 1.0: resc += 1; cx.scatter([x], [best], s=110, facecolor="none", edgecolor=INK, lw=1.1, zorder=4)
        x += 1
    ticks.append(((x0 + x - 1) / 2, f"{NAME[m]}\nrescued {resc}/{len(sites)}"))
    x += 1.6
cx.set_xticks([t for t, _ in ticks]); cx.set_xticklabels([l for _, l in ticks], fontsize=7.6); cx.tick_params(axis="x", length=0)
cx.set_xlim(-1, x + 2.6); cx.set_ylim(0, 6.2); cx.set_ylabel("added-atom RMSD (Å)"); cx.grid(axis="y", color=GRID, lw=0.6); cx.set_axisbelow(True)
cx.text(x + 2.5, 0.5, "≤ 1 Å", ha="right", va="center", fontsize=7.2, color=MUTED); cx.text(x + 2.5, 2.12, "> 2 Å", ha="right", va="bottom", fontsize=7.2, color=MUTED)
title(cx, "C", "One seed rarely samples the right rotamer", "catastrophic sites; filled: top-ranked, open: other four; ring: best ≤ 1 Å")
# ---------------- D ----------------
dx = fig.add_axes([0.765, 0.075, 0.125, 0.37])
R37 = list(csv.DictReader(open(f"{BASE}/benchmark/r37_samples.tsv"), delimiter="\t"))
SUM = {r["model"]: r for r in csv.DictReader(open(f"{BASE}/benchmark/r37_summary.tsv"), delimiter="\t")}
D = {}
for m in ("boltz", "chai", "af3"):
    gate = {r["site"] for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"}
    by = collections.defaultdict(list)
    for r in R37:
        if r["model"] == m and r["site"] in gate and r["seed"] == "42": by[r["site"]].append(r)
    top5 = np.median([float([x for x in v if x["top_within_seed"] == "1"][0]["rmsd_added"]) for v in by.values()])
    best5 = np.median([min(float(x["rmsd_added"]) for x in v) for v in by.values()])
    assert len(by) == int(SUM[m]["sites"]), (m, len(by))
    D[m] = (top5, float(SUM[m]["top25_median"]), best5, float(SUM[m]["best25_median"]))
for m in ("boltz", "chai", "af3"):     # slopegraph: 5 samples (seed 42) -> 25 samples (five seeds); small dodge so close markers (0.48, 0.49 Å) stay visible
    t5, t25, b5, b25 = D[m]; o_ = {"boltz": 0.0, "chai": -0.035, "af3": 0.035}[m]
    dx.plot([o_, 1 + o_], [t5, t25], color=COL[m], lw=1.6, zorder=2); dx.plot([o_, 1 + o_], [b5, b25], color=COL[m], lw=1.2, ls=(0, (3, 1.5)), zorder=2)
    for x_, (a_, f_) in ((o_, (t5, True)), (1 + o_, (t25, True)), (o_, (b5, False)), (1 + o_, (b25, False))):
        dx.scatter([x_], [a_], marker=MK[m], s=30, color=COL[m] if f_ else "white", edgecolor=COL[m], lw=1.2, zorder=3)
dx.axhline(ORACLE, color=MUTED, lw=0.8, ls=(0, (6, 2, 1, 2)), zorder=1); dx.text(0.5, ORACLE - 0.04, "oracle", fontsize=7.2, color=MUTED, ha="center", va="top")
tops = sorted(((D[m][1], m) for m in ("boltz", "chai", "af3")), reverse=True)
for k_, (v_, m) in enumerate(tops):
    dx.text(1.13, v_, NAME[m], fontsize=7.2, color=INK, va="center")
dx.text(1.13, np.mean([D[m][3] for m in D]), "best sample\n(dashed)", fontsize=7.2, color=MUTED, va="center", fontstyle="italic")
dx.text(1.13, max(D[m][1] for m in D) + 0.2, "top-ranked\n(solid)", fontsize=7.2, color=MUTED, va="center", fontstyle="italic")
dx.set_xticks([0, 1]); dx.set_xticklabels(["5", "25"], fontsize=7.6); dx.set_xlim(-0.2, 1.1); dx.set_ylim(0.3, 1.8)
dx.set_xlabel("samples per site"); dx.set_ylabel("median RMSD (Å)", fontsize=7.6); dx.tick_params(axis="y", labelsize=7.2); dx.grid(axis="y", color=GRID, lw=0.6); dx.set_axisbelow(True)
dx.set_title("D  The top pick stays", loc="left", fontweight="bold", color=INK, x=-0.42, pad=14)
dx.text(-0.42, 1.015, "median, oxidised Cys/Met", transform=dx.transAxes, fontsize=7.6, color=MUTED, va="bottom")
save(fig, "fig4_confidence"); print("ok", {m: [round(v, 2) for v in D[m]] for m in D})
