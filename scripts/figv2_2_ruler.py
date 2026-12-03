#!/usr/bin/env python3
"""Manuscript v2, Fig. 2 — the model-free ruler. A: added-atom noise floor per PTM code (pairs of independent crystal structures,
local backbone <= 0.5 A; same data as v1 Fig. 1A). B: same vs different crystal form (S2; codes with >= 10 pairs in both).
C: floor / oracle / guess per class, medians over the class's hold-out sites of the per-code values (as Table 1). Oxidised Cys/Met (main claim) in ink, other classes grey."""
import os
import csv, collections, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
OX = set("CSO CSD OCS MHO".split())   # v5 (2026-12-02): maqoladagi ta'rif bilan bir xil — 4 kod (CSX "Other" da)
CLASS = {**{c: "Cys/Met oxidation" for c in OX}, **{c: "Phosphorylation" for c in "SEP TPO PTR".split()},
         **{c: "Lys methyl/acetyl" for c in "MLY MLZ M3L ALY".split()}}
cls = lambda c: CLASS.get(c, "Other")
fl = lambda x: float(x) if x not in ("", "None", "nan") else None
by = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/benchmark/noise_floor.tsv"), delimiter="\t"):
    if (fl(r["bb_rmsd"]) or 9) > 0.5: continue
    if fl(r["loc_added"]) is not None: by[r["code"]].append(fl(r["loc_added"]))
rows = sorted([(c, np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v)) for c, v in by.items() if len(v) >= 5 and c != "MSE"], key=lambda r: r[1])
s2 = [r for r in csv.reader(open(f"{BASE}/paper/supplement/S2_noise_floor_crystal_form.tsv"), delimiter="\t")][1:]
s2 = sorted([(c, float(a), float(b), int(n1), int(n2), float(q)) for c, n1, a, n2, b, q, *_ in s2 if int(n1) >= 10 and int(n2) >= 10], key=lambda r: r[5])   # v5: nisbat S2 dagi yaxlitlanmagan qiymatdan
HO = list(csv.DictReader(open(f"{BASE}/benchmark/results_boltz_s5.tsv"), delimiter="\t"))   # hold-out saytlar, p5 dagi kod qiymatlari
lad = {}
for k in ["Cys/Met oxidation", "Phosphorylation", "Lys methyl/acetyl", "Other"]:
    # v6 (2026-12-02): Table 1 bilan bir xil ta'rif — sinfning hold-out saytlari bo'yicha kod qiymatlarining medianasi
    sites = [r for r in HO if r["status"] == "OK" and cls(r["code"]) == k]
    g = lambda col: [fl(r[col]) for r in sites if fl(r[col]) is not None]
    lad[k] = (np.median(g("floor_added")), np.median(g("oracle_added")), np.median(g("modal_added")))
fig = plt.figure(figsize=(7.4, 5.4))
ax = fig.add_axes([0.10, 0.08, 0.33, 0.80]); bx = fig.add_axes([0.58, 0.50, 0.40, 0.38]); cx = fig.add_axes([0.58, 0.08, 0.40, 0.27])
for i, (c, m, a, b, n) in enumerate(rows):
    col = EXP if c in OX else "#a9a8a2"
    ax.plot([a, b], [i, i], color=col, lw=1.8, solid_capstyle="round", zorder=2)
    ax.scatter([m], [i], s=24, color=col, lw=0, zorder=3)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{r[0]} ({r[4]})" for r in rows], fontsize=7.3)
for t, r in zip(ax.get_yticklabels(), rows): t.set_color(EXP if r[0] in OX else MUTED); t.set_fontweight("bold" if r[0] in OX else "normal")
ax.set_xlim(0, 3.4); ax.grid(axis="x", color=GRID, lw=0.7); ax.set_axisbelow(True)
ax.set_xlabel("Added-atom RMSD, crystal vs crystal (Å)")
title(ax, "A", "Small PTMs reproduce to 0.2–0.3 Å", "median and IQR per code (pairs); oxidised Cys/Met in purple")
for i, (c, same, diff, n1, n2, q) in enumerate(s2):
    col = EXP if c in OX else "#a9a8a2"
    bx.plot([same, diff], [i, i], color=GRID if c not in OX else "#bdbcb6", lw=3, solid_capstyle="round", zorder=1)
    bx.scatter([same], [i], s=30, color=col, zorder=3); bx.scatter([diff], [i], s=30, facecolor="white", edgecolor=col, lw=1.4, zorder=3)
    if q >= 2.4: bx.text(diff + 0.07, i, f"{q:.1f}×", va="center", fontsize=7.2, color=INK)
bx.set_yticks(range(len(s2))); bx.set_yticklabels([r[0] for r in s2], fontsize=7.4)
for t, r in zip(bx.get_yticklabels(), s2): t.set_color(EXP if r[0] in OX else MUTED); t.set_fontweight("bold" if r[0] in OX else "normal")
bx.set_xlim(0, 3.0); bx.grid(axis="x", color=GRID, lw=0.7); bx.set_axisbelow(True); bx.set_xlabel("Added-atom RMSD, crystal vs crystal (Å)")
title(bx, "B", "Long side chains vary with crystal form", "● same crystal form   ○ different form")
keys = list(lad)
for j, k in enumerate(keys):
    f_, o_, m_ = lad[k]; y = len(keys) - 1 - j; col = EXP if k == "Cys/Met oxidation" else "#8f8e88"
    cx.plot([f_, m_], [y, y], color=GRID, lw=5, solid_capstyle="round", zorder=1)
    cx.scatter([f_], [y], marker="o", s=34, color=col, zorder=3); cx.scatter([o_], [y], marker="D", s=30, color=col, zorder=3)
    cx.scatter([m_], [y], marker="s", s=34, facecolor="white", edgecolor=col, lw=1.5, zorder=3)
    cx.text(m_ + 0.28, y, f"{m_:.2f} Å = {m_/o_:.0f}× oracle", va="center", fontsize=7.2, color=EXP if k == "Cys/Met oxidation" else MUTED)
cx.set_yticks(range(len(keys))); cx.set_yticklabels(list(reversed(keys)), fontsize=7.6)
cx.get_yticklabels()[-1].set_fontweight("bold")
cx.set_xlim(0, 7.2); cx.set_ylim(-0.6, len(keys) - 0.4); cx.grid(axis="x", color=GRID, lw=0.7); cx.set_axisbelow(True)
cx.set_xlabel("Added-atom RMSD to the crystal (Å)")
title(cx, "C", "A near-correct rotamer almost always exists", "● floor   ◆ oracle   □ model-free guess")
save(fig, "fig2_ruler"); print({k: [round(x, 2) for x in v] for k, v in lad.items()})
