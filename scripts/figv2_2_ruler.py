#!/usr/bin/env python3
"""Manuscript Fig. 2 — the model-free ruler.
A: added-atom noise floor per PTM code (pairs of independent crystal structures whose ±5-residue backbones agree within 0.5 Å,
   GATE_FLOOR of p5; number of pairs per code in parentheses). B: same vs different crystal form (S2; codes with >= 10 pairs in both).
C: floor / oracle / guess per class of Table 2 (chem of the result tables), medians over the class's hold-out sites of the
   per-code values; logarithmic axis so that floor and oracle separate.
v7 (2026-12-03): redrawn after the external visual review (printed width, Table 2 classes, log axis in C, B markers never hidden)."""
import os, csv, collections, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
OX = set("CSO CSD OCS MHO".split())
fl = lambda x: float(x) if x not in ("", "None", "nan") else None
by = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/benchmark/noise_floor.tsv"), delimiter="\t"):
    if (fl(r["bb_rmsd"]) or 9) > 0.5: continue
    if fl(r["loc_added"]) is not None: by[r["code"]].append(fl(r["loc_added"]))
rows = sorted([(c, np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v)) for c, v in by.items() if len(v) >= 5 and c != "MSE"], key=lambda r: r[1])
s2 = [r for r in csv.reader(open(f"{BASE}/paper/supplement/S2_noise_floor_crystal_form.tsv"), delimiter="\t")][1:]
s2 = sorted([(c, float(a), float(b), int(n1), int(n2), float(q)) for c, n1, a, n2, b, q, *_ in s2 if int(n1) >= 10 and int(n2) >= 10], key=lambda r: r[5])
HO = list(csv.DictReader(open(f"{BASE}/benchmark/results_boltz_s5.tsv"), delimiter="\t"))   # hold-out sites; ruler columns do not depend on the model
CLS = [("oxidation", "Oxidation"), ("methyl", "Methyl-Lys"), ("phospho", "Phospho"), ("adduct", "Adducts"), ("other", "LLP, PCA")]
lad = {}
for k, lab in CLS:
    sites = [r for r in HO if r["status"] == "OK" and r["chem"] == k]
    g = lambda col: [fl(r[col]) for r in sites if fl(r[col]) is not None]
    lad[lab] = (np.median(g("floor_added")), np.median(g("oracle_added")), np.median(g("modal_added")), len(sites))
fig = plt.figure(figsize=(FIGW, 5.5))
ax = fig.add_axes([0.13, 0.08, 0.30, 0.83]); bx = fig.add_axes([0.60, 0.55, 0.38, 0.36]); cx = fig.add_axes([0.60, 0.08, 0.38, 0.30])
GREY = "#9f9e98"
for i, (c, m, a, b, n) in enumerate(rows):
    col = EXP if c in OX else GREY
    ax.plot([a, b], [i, i], color=col, lw=1.8, solid_capstyle="round", zorder=2)
    ax.scatter([m], [i], s=22, color=col, lw=0, zorder=3)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{r[0]} ({r[4]})" for r in rows], fontsize=7.3)
for t, r in zip(ax.get_yticklabels(), rows): t.set_color(EXP if r[0] in OX else INK); t.set_fontweight("bold" if r[0] in OX else "normal")
ax.set_xlim(0, 3.4); ax.set_xticks([0, 1, 2, 3]); ax.grid(axis="x", color=GRID, lw=0.7); ax.set_axisbelow(True)
ax.set_xlabel("Added-atom RMSD, crystal vs crystal (Å)")
title(ax, "A", "Small PTMs reproduce to 0.2–0.3 Å", "median and IQR (pairs); oxidised Cys/Met bold")
for i, (c, same, diff, n1, n2, q) in enumerate(s2):
    col = EXP if c in OX else GREY
    bx.plot([same, diff], [i, i], color="#d9d8d2" if c not in OX else "#c4b6d6", lw=3, solid_capstyle="round", zorder=1)
    bx.scatter([diff], [i], s=34, facecolor="none", edgecolor=col, lw=1.4, zorder=3)          # open = different form, transparent centre
    bx.scatter([same], [i], s=16, color=col, lw=0, zorder=4)                                   # filled = same form, drawn on top
    if q >= 2.4: bx.text(max(same, diff) + 0.08, i, f"{q:.1f}×", va="center", fontsize=7.2, color=INK)
bx.set_yticks(range(len(s2))); bx.set_yticklabels([r[0] for r in s2], fontsize=7.3)
for t, r in zip(bx.get_yticklabels(), s2): t.set_color(EXP if r[0] in OX else INK); t.set_fontweight("bold" if r[0] in OX else "normal")
bx.set_xlim(0, 3.4); bx.set_xticks([0, 1, 2, 3]); bx.grid(axis="x", color=GRID, lw=0.7); bx.set_axisbelow(True); bx.set_xlabel("Added-atom RMSD, crystal vs crystal (Å)")
title(bx, "B", "Crystal form moves long PTMs", "filled: same crystal form; open: different form")
keys = list(lad)
for j, k in enumerate(keys):
    f_, o_, m_, n = lad[k]; y = len(keys) - 1 - j; col = EXP if k == "Oxidation" else "#5f5e58"
    cx.plot([o_, m_], [y, y], color=GRID, lw=4, solid_capstyle="round", zorder=1)
    cx.scatter([f_], [y], marker="o", s=30, facecolor="white", edgecolor=col, lw=1.3, zorder=3)
    cx.scatter([o_], [y], marker="D", s=24, color=col, zorder=4)
    cx.scatter([m_], [y], marker="s", s=30, facecolor="white", edgecolor=col, lw=1.4, zorder=3)
    cx.text(m_ * 1.12, y, f"{m_:.2f} Å ({m_/o_:.0f}×)", va="center", fontsize=7.2, color=INK)
cx.set_yticks(range(len(keys))); cx.set_yticklabels([f"{k} ({lad[k][3]})" for k in reversed(keys)], fontsize=7.3)
cx.get_yticklabels()[-1].set_fontweight("bold"); cx.get_yticklabels()[-1].set_color(EXP)
cx.set_xscale("log"); cx.set_xlim(0.2, 12); cx.set_xticks([0.2, 0.5, 1, 2, 5, 10]); cx.set_xticklabels(["0.2", "0.5", "1", "2", "5", "10"])
cx.set_ylim(-0.6, len(keys) - 0.4); cx.grid(axis="x", color=GRID, lw=0.7); cx.set_axisbelow(True)
cx.set_xlabel("Added-atom RMSD to the crystal (Å), log scale")
title(cx, "C", "A near-correct rotamer exists", "○ floor  ◆ oracle  □ guess (× oracle)")
save(fig, "fig2_ruler"); print({k: [round(x, 2) for x in v[:3]] + [v[3]] for k, v in lad.items()}, "pairs", sum(r[4] for r in rows))
