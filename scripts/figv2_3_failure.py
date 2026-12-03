#!/usr/bin/env python3
"""Manuscript Fig. 3 — where and how the models fail (oxidised Cys/Met, main mode R29).
A: per-site RMSD (dots) and median (bar) for neighbouring canonical side chains, parent atoms (unmodified prediction), added atoms.
B: physical-validity audit (R28): closest approach of added atoms to another residue, catastrophic placements only.
C, D (v7, 2026-12-03): Newman projections of two sites, crystal and every model in the same view, drawn from the superposed
site structures of paper/figures/anatomy (p17_anatomy_prep); density values from r35_density.tsv, sulfur configuration from r39.
FIG3_NAME sets the output name (default fig3_failure)."""
import os
import csv, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from matplotlib.lines import Line2D
import main_sel as MS
fl = lambda x: float(x) if x not in ("", "None", "nan", None) else None
rng = np.random.default_rng(7)
data = {}
for m in M:
    R = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    nb = [fl(r["neighbour_dplus_median"]) for r in csv.DictReader(open(f"{BASE}/benchmark/r34_sites.tsv"), delimiter="\t") if r["model"] == m and r["chem"] == "oxidation"]
    data[m] = [[x for x in nb if x is not None], [fl(r["rmsd_canon_parent"]) for r in R if fl(r["rmsd_canon_parent"]) is not None],
               [fl(r["rmsd_added"]) for r in R if fl(r["rmsd_added"]) is not None]]
fig = plt.figure(figsize=(7.4, 9.0))
ax = fig.add_axes([0.08, 0.67, 0.53, 0.29]); bx = fig.add_axes([0.76, 0.67, 0.22, 0.29])
cats = ["neighbouring canonical\nresidues, beyond Cγ", "parent atoms\n(unmodified prediction)", "added atoms\nof the PTM"]
LO = 0.015
for j in range(3):
    if j == 2: ax.axvspan(j - 0.48, j + 0.48, color=PALE, zorder=0, lw=0)
    for i, m in enumerate(M):
        v = np.array(data[m][j]); x = j + (i - 1.5) * 0.2
        assert (v >= LO).all(), (m, j, v.min())
        ax.scatter(x + rng.uniform(-0.05, 0.05, len(v)), v, s=7, color=COL[m], alpha=0.45, lw=0, zorder=2, marker=MK[m])
        md = np.median(v); ax.plot([x - 0.08, x + 0.08], [md, md], color=COL[m], lw=2.6, solid_capstyle="round", zorder=4)
        ax.plot([x - 0.08, x + 0.08], [md, md], color="white", lw=4.2, solid_capstyle="round", zorder=3)
        if j == 2: ax.text(x, 7.6, f"{md:.2f}", ha="center", fontsize=6.9, color=COL[m], fontweight="bold")
ax.text(2.0, 10.6, "site medians", ha="center", fontsize=6.6, color=MUTED)
ax.set_yscale("log"); ax.set_ylim(LO, 14); ax.set_yticks([0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5]); ax.set_yticklabels(["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5"])
for v, lab, ls, dy in ((FLOOR, "floor", "--", 1.0), (CATA, "catastrophic", "-", 0.86), (GUESS, "guess", ":", 1.16)):
    ax.axhline(v, color=MUTED, lw=0.8, ls=ls, zorder=1); ax.text(2.52, v * dy, lab, fontsize=6.8, color=MUTED, va="center")
ax.set_xticks(range(3)); ax.set_xticklabels(cats, fontsize=7.8); ax.tick_params(axis="x", length=0); ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("RMSD to crystal, local frame (Å)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
title(ax, "A", "All-atom models err at the added atoms", "dots: sites; bars: medians; RareFold errs everywhere")
ax.legend(handles=[Line2D([], [], marker=MK[m], ls="", color=COL[m], markersize=5.5, label=NAME[m]) for m in M], loc="upper left",
          ncol=2, frameon=False, fontsize=7.2, handletextpad=0.3, columnspacing=0.8)
cl = [r for r in csv.DictReader(open(f"{BASE}/benchmark/r28_clash.tsv"), delimiter="\t") if r["chem"] == "oxidation" and float(r["rmsd_added"]) > 2]
bx.axhspan(0, 2.2, color="#f6e3dc", lw=0, zorder=0); bx.text(3.45, 1.15, "clash\n< 2.2 Å", fontsize=6.8, color=MUTED, ha="right", va="center")
ncl = {}
for i, m in enumerate(M):
    v = np.array([fl(r["min_dist_pred"]) for r in cl if r["model"] == m and fl(r["min_dist_pred"]) is not None])
    ncl[m] = (int((v < 2.2).sum()), len(v))
    bx.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=14, color=COL[m], marker=MK[m], alpha=0.8, lw=0, zorder=2)
    bx.text(i, 5.75, f"{ncl[m][0]}/{ncl[m][1]}", ha="center", fontsize=7.4, color=COL[m], fontweight="bold")
aa = [sum(ncl[m][k] for m in ("boltz", "chai", "af3")) for k in (0, 1)]
bx.set_xticks(range(4)); bx.set_xticklabels(["RF", "Boltz", "Chai", "AF3"], fontsize=7.4); bx.tick_params(axis="x", length=0)
for t, m in zip(bx.get_xticklabels(), M): t.set_color(COL[m])
bx.set_ylim(0, 6.1); bx.set_xlim(-0.5, 3.5); bx.set_ylabel("closest approach (Å)"); bx.grid(axis="y", color=GRID, lw=0.6); bx.set_axisbelow(True)
title(bx, "B", "Errors rarely clash", "clashing / all; all-atom: 1 in 33")
assert aa == [1, 33], aa

# ---------- C, D: Newman projections ----------
AN = f"{FIG}/anatomy"
def load(f):
    d = {}
    for l in open(f):
        if l.startswith(("ATOM", "HETATM")): d[l[12:16].strip()] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return d
def dih(a, b, c, e):
    b1 = (c - b) / np.linalg.norm(c - b); v = (a - b) - np.dot(a - b, b1) * b1; w = (e - c) - np.dot(e - c, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))
def lone(a, s, subs):   # the free tetrahedral position at s (lone pair of the sulfoxide; missing oxygen of an incomplete OCS)
    u = sum((a[x] - a[s]) / np.linalg.norm(a[x] - a[s]) for x in subs); return a[s] - 1.5 * u / np.linalg.norm(u)
dens = {(r["model"], r["site"]): r for r in csv.DictReader(open(f"{BASE}/benchmark/r35_density.tsv"), delimiter="\t")}
cfg = {(r["model"], r["site"]): r["predicted_vs_crystal"] for r in csv.DictReader(open(f"{BASE}/benchmark/r39_mho_config.tsv"), delimiter="\t")}
res = {m: {r["site"]: r for r in MS.results_rows(m)} for m in M}
ORDER = ["exp", "af3", "boltz", "chai", "rarefold"]
def pos(th, r): t = np.radians(th); return r * np.sin(t), r * np.cos(t)          # torsion clockwise from the front reference bond (up)
def wheel(axw, back, ghost, col, ref_lab, labels):
    """Newman projection: back atom = disc; front bond (reference, up) drawn inside the disc; back substituents outside at their torsion."""
    axw.set_xlim(-2.15, 2.15); axw.set_ylim(-4.75, 2.3); axw.set_aspect("equal"); axw.axis("off")
    axw.add_patch(plt.Circle((0, 0), 1.0, fc="#f4f3ef", ec=MUTED, lw=0.9, zorder=1))
    axw.plot([0, 0], [0, 0.97], color="#3a3a3a", lw=2.2, zorder=3, solid_capstyle="butt"); axw.plot(0, 0, "o", ms=3.5, color="#3a3a3a", zorder=4)
    if labels: axw.text(0.13, 0.62, ref_lab, ha="left", va="center", fontsize=7.4, color=INK, zorder=5)
    for th, kind in ghost:
        axw.scatter(*[[c] for c in pos(th, 1.6)], s=95, facecolor="none", edgecolor="red" if kind == "O" else "#555555", lw=0.9, ls=(0, (2, 1.5)), zorder=2)
    for lab, th, kind in back:
        x0, y0 = pos(th, 1.0); x, y = pos(th, 1.6)
        if kind == "lp":
            axw.scatter([pos(th, 1.45)[0]], [pos(th, 1.45)[1]], s=16, marker="x", color=MUTED, lw=1.0, zorder=5)
            continue
        if kind == "miss":
            axw.scatter([x], [y], s=95, facecolor="white", edgecolor=col, lw=1.1, ls=(0, (1, 1.2)), zorder=4)
            axw.text(*pos(th, 2.1), lab, ha="center", va="center", fontsize=7.0, color=col, zorder=5); continue
        axw.plot([x0, x], [y0, y], color="#7a7a7a", lw=1.6, zorder=2, solid_capstyle="round")
        fc = ("red" if col == "exp" else col) if kind == "O" else "#555555"
        axw.scatter([x], [y], s=95, color=fc, edgecolor="#8b0000" if kind == "O" else "#333333", lw=0.8, zorder=4)
        if labels: axw.text(*pos(th, 2.0 + 0.35 * abs(np.sin(np.radians(th)))), lab, ha="center", va="center", fontsize=7.4, color=INK, zorder=5)
def caption(axw, lines):
    for k, (t, c, w) in enumerate(lines):
        axw.text(0, -2.15 - 0.5 * k, t, ha="center", va="top", fontsize=7.4, color=c, fontweight=w)
W, X0, GAP = 0.19, 0.025, 0.003
# C: MHO 67 — Newman projection down Cγ→Sδ (front Cγ, reference Cβ; back Sδ with Cε, Oδ and lone pair)
site = "MHO_9ubf_A_67"; e = load(f"{AN}/{site}/exp_target.pdb")
def mho(a): return {"CE": dih(a["CB"], a["CG"], a["SD"], a["CE"]), "O": dih(a["CB"], a["CG"], a["SD"], a["OD1"]),
                    "lp": dih(a["CB"], a["CG"], a["SD"], lone(a, "SD", ("CG", "CE", "OD1")))}
E = mho(e); den_exp = float(dens[("af3", site)]["dep_2fofc_mean_sigma"])
VERD = {"af3": ["carbons as in crystal", "S inverted"],
        "boltz": ["Cε rotated (χ3)", "S inverted"],
        "chai": ["Cε rotated (χ3)", "S as in crystal"],
        "rarefold": ["side chain shifted", "S distorted"]}
for k, m in enumerate(ORDER):
    axw = fig.add_axes([X0 + k * (W + GAP), 0.33, W, 0.25])
    if m == "exp":
        wheel(axw, [("Cε", E["CE"], "C"), ("Oδ", E["O"], "O"), ("lp", E["lp"], "lp")], [], "exp", "Cβ", True)
        caption(axw, [("Crystal", INK, "bold"), (f"density at Oδ {den_exp:.1f}σ", INK, "normal"), ("× lone pair", MUTED, "normal")])
        title(axw, "C", "Confidently wrong: no prediction puts the oxygen in the density",
              "MHO 67, PDB 9UBF; Newman projection down Cγ→Sδ, Cβ up; dashed open circles: crystal Cε and Oδ; ×, lone pair")
        continue
    a = load(f"{AN}/{site}/{m}.pdb"); P = mho(a); r = res[m][site]
    assert (cfg[(m, site)] == "inverted") == (m in ("boltz", "af3")), (m, cfg[(m, site)])
    wheel(axw, [("Cε", P["CE"], "C"), ("O", P["O"], "O"), ("lp", P["lp"], "lp")], [(E["CE"], "C"), (E["O"], "O")], COL[m], "Cβ", False)
    caption(axw, [(NAME[m], COL[m], "bold"), (f"{float(r['rmsd_added']):.2f} Å · pLDDT {float(r['plddt_mod']):.0f}", INK, "normal"),
                  (f"density at O {float(dens[(m, site)]['pred_2fofc_mean_sigma']):.1f}σ".replace("-", "−"), INK, "normal")] + [(t, MUTED, "normal") for t in VERD[m]])
# D: OCS 46 — Newman projection down Cβ→Sγ (front Cβ, reference Cα; back Sγ with three oxygens)
site = "OCS_9ubf_A_46"; e = load(f"{AN}/{site}/exp_target.pdb")
def ocs(a): return {o: dih(a["CA"], a["CB"], a["SG"], a[o]) for o in ("OD1", "OD2", "OD3") if o in a}
E = ocs(e); den_exp = float(dens[("af3", site)]["dep_2fofc_mean_sigma"])
for k, m in enumerate(ORDER):
    axw = fig.add_axes([X0 + k * (W + GAP), 0.025, W, 0.25])
    if m == "exp":
        wheel(axw, [(o, t, "O") for o, t in E.items()], [], "exp", "Cα", True)
        caption(axw, [("Crystal", INK, "bold"), ("three oxygens", MUTED, "normal")])
        title(axw, "D", "A dictionary flag deletes an oxygen", "OCS 46, PDB 9UBF; Newman projection down Cβ→Sγ, Cα up; dashed open circles: crystal oxygens")
        continue
    a = load(f"{AN}/{site}/{m}.pdb"); P = ocs(a); r = res[m][site]
    back = [("O", t, "O") for o, t in P.items()]
    lines = [(NAME[m], COL[m], "bold")]
    if len(P) < 3:
        assert m == "boltz" and "OD2" not in P
        back.append(("OD2 not built", dih(a["CA"], a["CB"], a["SG"], lone(a, "SG", ("CB", "OD1", "OD3"))), "miss"))
        lines += [(f"pLDDT {float(r['plddt_mod']):.0f} · excluded", INK, "normal"), ("OD2: CCD leaving atom", MUTED, "normal")]
    else:
        lines += [(f"{float(r['rmsd_added']):.2f} Å · pLDDT {float(r['plddt_mod']):.0f}", INK, "normal"), ("three oxygens", MUTED, "normal")]
    wheel(axw, back, [(t, "O") for t in E.values()], COL[m], "Cα", False)
    caption(axw, lines)
save(fig, os.environ.get("FIG3_NAME", "fig3_failure")); print("ok", {m: [round(float(np.median(v)), 2) for v in data[m]] for m in M}, "clash", ncl)
