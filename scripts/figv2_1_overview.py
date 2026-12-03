#!/usr/bin/env python3
"""Manuscript Fig. 1 — the benchmark at a glance.
A: workflow (census -> paired predictions -> local-frame measurement -> ruler), with a sketch of the local frame.
B: the ruler (floor, oracle, guess) with each model's oxidised-Cys/Met added-atom median and 95 % UniProt-cluster CI
   (table1_ci.tsv), the matched distal canonical neighbours (r34_sites.tsv) and, for the three all-atom models, the
   independent replication set (r44/benchmark/r44_cc_sites.tsv; same bootstrap as p18: UniProt clusters, 10 000, seed 42).
v7 (2026-12-03): redrawn after the external visual review (printed width, palette, replication and neighbours added)."""
import os, csv, sys, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import main_sel as MS
ci = {(r["model"], r["measure"]): r for r in csv.DictReader(open(f"{BASE}/benchmark/table1_ci.tsv"), delimiter="\t")}
NS = {m: [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"] for m in M}
NB = {r["model"]: float(r["neighbour_dplus_median"]) for r in []}
nb = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/benchmark/r34_sites.tsv"), delimiter="\t"):
    if r["chem"] == "oxidation" and r["neighbour_dplus_median"] not in ("", "None"): nb[r["model"]].append(float(r["neighbour_dplus_median"]))
NB = {m: float(np.median(v)) for m, v in nb.items()}
nbr = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/r44/benchmark/r34_sites.tsv"), delimiter="\t"):
    if r["site"].split("_")[0] in ("CSO", "CSD") and r["neighbour_dplus_median"] not in ("", "None"): nbr[r["model"]].append(float(r["neighbour_dplus_median"]))
NBR = {m: float(np.median(v)) for m, v in nbr.items()}
import json as _json
ORR = _json.load(open(f"{BASE}/r44/benchmark/r44_cc_stats.json"))["oracle"]   # replication oracle (CSO+CSD, pre-2024 library)
rep = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(f"{BASE}/r44/benchmark/r44_cc_sites.tsv"), delimiter="\t"): rep[r["model"]][r["acc"]].append(float(r["added"]))
rng = np.random.default_rng(42)
def boot(cl, n=10000):
    keys = list(cl); v = [np.median([x for k in rng.choice(keys, len(keys)) for x in cl[k]]) for _ in range(n)]
    return np.percentile(v, [2.5, 97.5])
REP = {}
for m in ("boltz", "chai", "af3"):
    allv = [x for v in rep[m].values() for x in v]; lo, hi = boot(rep[m]); REP[m] = (float(np.median(allv)), lo, hi, len(allv), len(rep[m]))

fig = plt.figure(figsize=(FIGW, 5.9))
# ---------------- A ----------------
ax = fig.add_axes([0.0, 0.49, 1.0, 0.49]); ax.set_xlim(0, 100); ax.set_ylim(0, 50); ax.axis("off")
ax.text(0.6, 49.5, "A  One benchmark, four steps", fontweight="bold", fontsize=9.5, color=INK, va="top")
boxes = [
 ("1  Census of the PDB", ["212 022 PTM residues", "X-ray, ≤ 2.0 Å", "released ≥ 2025-07-01", "PTM unseen at the site", "replication set: 2024–25"],
  "173 sites; 35 oxidised\nCys/Met in 25 proteins"),
 ("2  Predict", ["modified residue", "parent residue (control)", "same MSA, no templates", "5 samples, top-ranked", "(RareFold: 1 sample)"],
  "RareFold · Boltz-2\nChai-1 · AlphaFold 3"),
 ("3  Measure locally", None, "added vs neighbours;\nbackbone ≤ 1 Å"),
 ("4  Read on the ruler", ["floor: crystal vs crystal", "oracle: best rotamer", "guess: commonest rotamer", "catastrophic: > 2 Å", "rules fixed in advance"],
  "skill S:\nguess 0, oracle 1"),
]
W, G, x0 = 22.9, 2.0, 0.8
for i, (head, lines, foot) in enumerate(boxes):
    x = x0 + i * (W + G)
    ax.add_patch(FancyBboxPatch((x, 2.5), W, 41.5, boxstyle="round,pad=0.25,rounding_size=1.2", fc=PALE, ec=GRID, lw=0.8))
    ax.text(x + 1.0, 42.2, head, fontweight="bold", fontsize=8.0, color=INK, va="top")
    if lines:
        for k, l in enumerate(lines):
            ax.text(x + 1.0, 36.0 - k * 4.3, l, fontsize=7.3, color=INK if k < 4 or i != 0 else MUTED, va="top", fontstyle="italic" if (i == 0 and k == 4) else "normal")
    else:   # local-frame sketch: frame atoms N, CA, C (ink), parent atoms (grey), added atom (accent), a neighbour (light)
        P = {"N": (x + 3.0, 24.0), "CA": (x + 7.4, 27.0), "C": (x + 11.8, 24.0), "CB": (x + 7.4, 32.0), "SG": (x + 10.6, 35.2), "OD": (x + 14.4, 37.2)}
        Q = {"CA2": (x + 16.2, 27.0), "CB2": (x + 17.0, 22.0), "CG2": (x + 20.4, 20.0)}
        for a, b, c, lw in (("N", "CA", INK, 2.2), ("CA", "C", INK, 2.2), ("CA", "CB", "#9a9993", 2.0), ("CB", "SG", "#9a9993", 2.0), ("SG", "OD", EXP, 2.0)):
            ax.plot(*zip(P[a], P[b]), color=c, lw=lw, solid_capstyle="round", zorder=3)
        ax.plot(*zip(P["C"], Q["CA2"]), color="#c9c8c2", lw=1.6, zorder=2)
        for a, b in (("CA2", "CB2"), ("CB2", "CG2")): ax.plot(*zip(Q[a], Q[b]), color="#c9c8c2", lw=1.8, zorder=2, solid_capstyle="round")
        for k, (pt, c) in enumerate([(P["N"], INK), (P["CA"], INK), (P["C"], INK), (P["CB"], "#9a9993"), (P["SG"], "#9a9993"), (P["OD"], EXP)]):
            ax.scatter(*pt, s=22, color=c, zorder=4, edgecolor="white", lw=0.6)
        ax.text(P["CA"][0] - 0.4, P["CA"][1] - 4.6, "N, Cα, C frame", ha="center", va="top", fontsize=7.3, color=INK)
        ax.text(P["CB"][0] - 1.0, P["CB"][1] + 1.2, "parent", ha="right", va="center", fontsize=7.3, color="#6b6a64")
        ax.text(P["OD"][0] + 0.9, P["OD"][1], "added", ha="left", va="center", fontsize=7.3, color=EXP, fontweight="bold")
        ax.text(Q["CB2"][0] + 1.2, Q["CG2"][1] - 2.2, "neighbour", ha="center", va="top", fontsize=7.3, color=MUTED)
    ax.add_patch(FancyBboxPatch((x + 0.9, 3.7), W - 1.8, 8.4, boxstyle="round,pad=0.2,rounding_size=0.8", fc="white", ec=MUTED, lw=0.7))
    ax.text(x + W / 2, 7.9, foot, fontsize=7.4, color=INK, ha="center", va="center", linespacing=1.15)
    if i < 3: ax.add_patch(FancyArrowPatch((x + W + 0.1, 23), (x + W + G - 0.1, 23), arrowstyle="-|>", mutation_scale=8, color=MUTED, lw=1))
# ---------------- B ----------------
bx = fig.add_axes([0.235, 0.075, 0.745, 0.33])
XMAX = 4.4
bx.axvspan(0, ORACLE, color="#dfeee6", lw=0, zorder=0)
bx.axvspan(CATA, XMAX, facecolor="#f6e3dc", edgecolor="#e8c9bd", hatch="///", lw=0, zorder=0)
rows = []; y = 0.0
for m in M:
    rows.append((m, "hold", y)); y -= 0.62
    if m in REP: rows.append((m, "rep", y)); y -= 0.62
    y -= 0.38
ytop, ybot = 1.15, y + 0.25
bx.text(ORACLE + 0.05, ytop - 0.08, "◂ within the oracle", ha="left", va="top", fontsize=7.4, color=MUTED)
bx.text((CATA + XMAX) / 2, ytop - 0.08, "catastrophic (> 2 Å)", ha="center", va="top", fontsize=7.4, color=MUTED)
for v, ls in ((FLOOR, (0, (4, 2))), (ORACLE, (0, (6, 2, 1, 2))), (GUESS, (0, (1, 2)))):
    bx.axvline(v, color="#a8a7a1", lw=0.9, ls=ls, zorder=1)
for v, lab, ha, dx in ((FLOOR, f"floor\n{FLOOR:.2f}", "right", -0.03), (ORACLE, f"oracle {ORACLE:.2f}", "left", 0.04), (GUESS, f"guess {GUESS:.2f}", "left", 0.04)):
    bx.text(v + dx, ybot + 0.05, lab, ha=ha, va="bottom", fontsize=7.4, color=MUTED, clip_on=False, linespacing=1.0)
labels = []
for m, kind, yy in rows:
    if kind == "hold":
        r = ci[(m, "median_rmsd_added")]; md, lo, hi = float(r["value"]), float(r["ci_lo"]), float(r["ci_hi"])
        bx.plot([lo, hi], [yy, yy], color=COL[m], lw=2.4, solid_capstyle="round", zorder=2)
        bx.scatter([md], [yy], marker=MK[m], s=48, color=COL[m], edgecolor="white", lw=1.0, zorder=4)
        bx.scatter([NB[m]], [yy - 0.2], marker="|", s=55, color=INK, lw=1.6, zorder=3)
        bx.text(md, yy + 0.17, f"{md:.2f}", ha="center", va="bottom", fontsize=7.5, color=INK)
        labels.append((yy, f"{NAME[m]}  hold-out ({len(NS[m])})"))
    else:
        md, lo, hi, n, npr = REP[m]
        bx.plot([lo, hi], [yy, yy], color=COL[m], lw=1.3, solid_capstyle="round", zorder=2, ls=(0, (3, 1.5)))
        bx.scatter([md], [yy], marker=MK[m], s=40, facecolor="white", edgecolor=COL[m], lw=1.4, zorder=4)
        bx.scatter([NBR[m]], [yy - 0.2], marker="|", s=55, color=INK, lw=1.6, zorder=3)
        bx.plot([ORR, ORR], [yy - 0.22, yy + 0.22], color=MUTED, lw=1.0, ls=(0, (1.5, 1)), zorder=2)
        if m == "boltz": bx.text(ORR + 0.03, yy + 0.05, f"oracle {ORR:.2f}", fontsize=7.2, color=MUTED, va="bottom", ha="left")
        bx.text(hi + 0.06, yy, f"{md:.2f}", ha="left", va="center", fontsize=7.5, color=INK)
        labels.append((yy, f"replication CSO+CSD ({n})"))
bx.set_yticks([l[0] for l in labels]); bx.set_yticklabels([l[1] for l in labels], fontsize=7.6)
for t, (yy, l) in zip(bx.get_yticklabels(), labels): t.set_color(INK if "hold-out" in l else MUTED)
bx.set_xlim(0, XMAX); bx.set_ylim(ybot, ytop); bx.spines["left"].set_visible(False); bx.tick_params(axis="y", length=0)
bx.set_xlabel("Added-atom RMSD to the crystal structure (Å), oxidised Cys/Met")
bx.set_title("B  The all-atom models land between the oracle and the guess", loc="left", fontweight="bold", color=INK, x=-0.31, pad=14)
bx.text(-0.31, 1.02, "median, 95 % UniProt-clustered CI; filled: hold-out; open: replication 2024–25; |: distal canonical neighbours",
        transform=bx.transAxes, fontsize=7.3, color=MUTED, va="bottom")
save(fig, "fig1_overview"); print("ok", {m: [round(x, 2) for x in REP[m][:3]] + list(REP[m][3:]) for m in REP}, {m: round(v, 2) for m, v in NB.items()})
