#!/usr/bin/env python3
"""Manuscript Fig. 3 — where and how the models fail (oxidised Cys/Met, main mode R29).
A: per-site RMSD (dots) and median (bar) for neighbouring canonical side chains (distal atoms), parent atoms (unmodified prediction), added atoms.
B: physical-validity audit (R28): closest approach of added atoms to another residue, catastrophic placements only.
C, D: Newman projections of two sites, crystal and every model, from the superposed site structures of paper/figures/anatomy
(p17_anatomy_prep); torsions in each structure's own frame; density at the predicted oxygen from r35_density.tsv; sulfur
configuration checked against r39. Bond lengths are read from the coordinates: a bond more than 0.3 Å from the crystal value is drawn
broken and its length printed. FIG3_NAME sets the output name.
v7 (2026-12-03): redrawn after the external visual review (printed width, palette, letters in atoms, one model order)."""
import os, csv, sys
import numpy as np
from decimal import Decimal, ROUND_HALF_UP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from matplotlib.lines import Line2D
import main_sel as MS
fl = lambda x: float(x) if x not in ("", "None", "nan", None) else None
hu = lambda x, d: str(Decimal(str(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)).replace("-", "−")   # half-up, true minus
rng = np.random.default_rng(7)
data = {}
for m in M:
    R = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    nb = [fl(r["neighbour_dplus_median"]) for r in csv.DictReader(open(f"{BASE}/benchmark/r34_sites.tsv"), delimiter="\t") if r["model"] == m and r["chem"] == "oxidation"]
    data[m] = [[x for x in nb if x is not None], [fl(r["rmsd_canon_parent"]) for r in R if fl(r["rmsd_canon_parent"]) is not None],
               [fl(r["rmsd_added"]) for r in R if fl(r["rmsd_added"]) is not None]]
fig = plt.figure(figsize=(FIGW, 7.35))
ax = fig.add_axes([0.095, 0.70, 0.455, 0.25]); bx = fig.add_axes([0.745, 0.70, 0.235, 0.25])
cats = ["neighbours,\nbeyond Cγ", "parent atoms\n(no PTM)", "added atoms\nof the PTM"]
LO = 0.015
for j in range(3):
    if j == 2: ax.axvspan(j - 0.48, j + 0.48, color=PALE, zorder=0, lw=0)
    for i, m in enumerate(M):
        v = np.array(data[m][j]); x = j + (i - 1.5) * 0.2
        assert (v >= LO).all(), (m, j, v.min())
        ax.scatter(x + rng.uniform(-0.05, 0.05, len(v)), v, s=11, color=COL[m], alpha=0.6, lw=0, zorder=2, marker=MK[m])
        md = np.median(v); ax.plot([x - 0.085, x + 0.085], [md, md], color=COL[m], lw=2.8, solid_capstyle="round", zorder=4)
        ax.plot([x - 0.085, x + 0.085], [md, md], color="white", lw=4.4, solid_capstyle="round", zorder=3)
        if j == 2: ax.text(x, 10.5 if i % 2 == 0 else 7.2, f"{md:.2f}", ha="center", fontsize=7.3, color=INK)
ax.text(2.0, 17.5, "site medians", ha="center", fontsize=7.3, color=MUTED)
ax.set_yscale("log"); ax.set_ylim(LO, 28); ax.set_yticks([0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5]); ax.set_yticklabels(["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5"])
for v, lab, ls, dy in ((FLOOR, "floor", (0, (4, 2)), 1.0), (CATA, "catastrophic", "-", 0.84), (GUESS, "guess", (0, (1, 2)), 1.18)):
    ax.axhline(v, color=MUTED, lw=0.8, ls=ls, zorder=1); ax.text(2.53, v * dy, lab, fontsize=7.2, color=MUTED, va="center")
ax.set_xticks(range(3)); ax.set_xticklabels(cats, fontsize=7.6); ax.tick_params(axis="x", length=0); ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("RMSD to crystal, local frame (Å)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
title(ax, "A", "All-atom models err at the added atoms", "dots: sites; bars: medians; RareFold errs everywhere")
ax.legend(handles=[Line2D([], [], marker=MK[m], ls="", color=COL[m], markersize=5, label=NAME[m]) for m in ("rarefold", "chai", "boltz", "af3")],
          loc="upper left", ncol=2, frameon=False, fontsize=7.3, handletextpad=0.2, columnspacing=0.8)   # column-major fill: rows read RareFold, Boltz-2 / Chai-1, AlphaFold 3
cl = [r for r in csv.DictReader(open(f"{BASE}/benchmark/r28_clash.tsv"), delimiter="\t") if r["chem"] == "oxidation" and float(r["rmsd_added"]) > 2]
bx.axhspan(0, 2.2, facecolor="#eeeeee", edgecolor="#cfcfcf", hatch="\\\\\\", lw=0, zorder=0); bx.text(3.45, 1.1, "clash\n< 2.2 Å", fontsize=7.2, color=MUTED, ha="right", va="center")
ncl = {}
for i, m in enumerate(M):
    v = np.array([fl(r["min_dist_pred"]) for r in cl if r["model"] == m and fl(r["min_dist_pred"]) is not None])
    ncl[m] = (int((v < 2.2).sum()), len(v))
    bx.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=15, color=COL[m], marker=MK[m], alpha=0.85, lw=0, zorder=2)
    bx.text(i, 5.75, f"{ncl[m][0]}/{ncl[m][1]}", ha="center", fontsize=7.4, color=INK, fontweight="bold")
aa = [sum(ncl[m][k] for m in ("boltz", "chai", "af3")) for k in (0, 1)]; assert aa == [1, 33], aa
bx.set_xticks(range(4)); bx.set_xticklabels([NAME[m] for m in M], fontsize=7.2, rotation=35, ha="right", rotation_mode="anchor"); bx.tick_params(axis="x", length=0)
bx.set_ylim(0, 6.1); bx.set_xlim(-0.5, 3.5); bx.set_ylabel("closest approach (Å)"); bx.grid(axis="y", color=GRID, lw=0.6); bx.set_axisbelow(True)
title(bx, "B", "Errors rarely clash", "clashing / catastrophic")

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
dist = lambda a, b: float(np.linalg.norm(a - b))
def lone(a, s, subs):   # the free tetrahedral position at s (sulfoxide lone pair)
    u = sum((a[x] - a[s]) / np.linalg.norm(a[x] - a[s]) for x in subs); return a[s] - 1.5 * u / np.linalg.norm(u)
dens = {(r["model"], r["site"]): r for r in csv.DictReader(open(f"{BASE}/benchmark/r35_density.tsv"), delimiter="\t")}
cfg = {(r["model"], r["site"]): r["predicted_vs_crystal"] for r in csv.DictReader(open(f"{BASE}/benchmark/r39_mho_config.tsv"), delimiter="\t")}
res = {m: {r["site"]: r for r in MS.results_rows(m)} for m in M}
ORDER = ["exp"] + M
def pos(th, r): t = np.radians(th); return r * np.sin(t), r * np.cos(t)          # torsion clockwise from the front reference bond (up)
def atom(axw, xy, fc, letter, ec):
    axw.scatter([xy[0]], [xy[1]], s=160, color=fc, edgecolor=ec, lw=0.8, zorder=4)
    axw.text(xy[0], xy[1], letter, ha="center", va="center", fontsize=7.3, color=INK if fc == COL["rarefold"] else "white", fontweight="bold", zorder=5)   # ink on the light orange
def wheel(axw, back, ghost, col, ref_lab, labels):
    """Newman projection: back atom = disc; front reference bond (up) inside the disc; back substituents outside at their torsion.
    back: (label, torsion, kind, broken) with kind O / C / lp."""
    axw.set_xlim(-2.2, 2.2); axw.set_ylim(-4.6, 2.6); axw.set_aspect("equal"); axw.axis("off")
    axw.add_patch(plt.Circle((0, 0), 1.0, fc="#f4f3ef", ec=MUTED, lw=0.9, zorder=1))
    axw.plot([0, 0], [0, 0.97], color="#3a3a3a", lw=2.2, zorder=3, solid_capstyle="butt"); axw.plot(0, 0, "o", ms=3.5, color="#3a3a3a", zorder=4)
    if labels: axw.text(0.14, 0.6, ref_lab, ha="left", va="center", fontsize=7.2, color=INK, zorder=5)
    for th, kind in ghost:
        axw.scatter(*[[c] for c in pos(th, 1.65)], s=150, facecolor="none", edgecolor="#d62728" if kind == "O" else "#555555", lw=1.0,
                    ls=(0, (2, 1.4)) if kind == "O" else (0, (0.8, 1.2)), zorder=2)
    for lab, th, kind, broken in back:
        x0, y0 = pos(th, 1.0); x, y = pos(th, 2.05 if broken and kind == "O" and lab == "O" else 1.65)   # a broken S–O bond is drawn long
        if kind == "lp":
            axw.scatter([pos(th, 1.42)[0]], [pos(th, 1.42)[1]], s=18, marker="x", color=MUTED, lw=1.1, zorder=5); continue
        axw.plot([x0, x], [y0, y], color="#7a7a7a", lw=1.6, zorder=2, solid_capstyle="round", ls=(0, (1.5, 1.5)) if broken else "-")
        fc = (("#d62728" if col == "exp" else col) if kind == "O" else "#555555")
        atom(axw, (x, y), fc, "O" if kind == "O" else "C", "#7f0000" if kind == "O" else "#222222")
        if labels and lab: axw.text(*pos(th, 2.15 + 0.3 * abs(np.sin(np.radians(th)))), lab, ha="center", va="center", fontsize=7.2, color=INK, zorder=5)
def caption(axw, lines):
    for k, (t, c, w) in enumerate(lines):
        axw.text(0, -2.2 - 0.5 * k, t, ha="center", va="top", fontsize=7.3, color=c, fontweight=w)
W, X0, GAP = 0.192, 0.02, 0.004
# C: MHO 67 — Newman projection down Cγ→Sδ (front Cγ, reference Cβ; back Sδ with Cε, Oδ and lone pair)
site = "MHO_9ubf_A_67"; e = load(f"{AN}/{site}/exp_target.pdb")
def mho(a): return {"CE": dih(a["CB"], a["CG"], a["SD"], a["CE"]), "O": dih(a["CB"], a["CG"], a["SD"], a["OD1"]),
                    "lp": dih(a["CB"], a["CG"], a["SD"], lone(a, "SD", ("CG", "CE", "OD1"))), "SO": dist(a["SD"], a["OD1"]), "CEO": dist(a["CE"], a["OD1"])}
E = mho(e); den_exp = float(dens[("af3", site)]["dep_2fofc_mean_sigma"])
VERD = {"af3": ["carbons as in crystal", "S inverted"], "boltz": ["Cε rotated (χ3)", "S inverted"], "chai": ["Cε rotated (χ3)", "S as in crystal"]}
for k, m in enumerate(ORDER):
    axw = fig.add_axes([X0 + k * (W + GAP), 0.315, W, 0.235])
    if m == "exp":
        wheel(axw, [("Cε", E["CE"], "C", False), ("Oδ", E["O"], "O", False), ("", E["lp"], "lp", False)], [], "exp", "Cβ", True)
        caption(axw, [("Crystal", INK, "bold"), (f"density at Oδ {hu(den_exp, 1)}σ", INK, "normal"), ("× lone pair", MUTED, "normal")])
        title(axw, "C", "Confidently wrong: no prediction puts the oxygen in the density",
              "MHO 67, PDB 9UBF; Newman projection down Cγ→Sδ, Cβ up; dashed ring: crystal O, dotted ring: crystal Cε")
        continue
    a = load(f"{AN}/{site}/{m}.pdb"); P = mho(a); r = res[m][site]
    assert (cfg[(m, site)] == "inverted") == (m in ("boltz", "af3")), (m, cfg[(m, site)])
    broken = abs(P["SO"] - E["SO"]) > 0.3; shifted = dist(a["SD"], e["SD"]) > 1.0
    ghost = [] if shifted else [(E["CE"], "C"), (E["O"], "O")]
    wheel(axw, [("Cε", P["CE"], "C", False), ("O", P["O"], "O", broken), ("", P["lp"], "lp", False)], ghost, COL[m], "Cβ", False)
    lines = [(NAME[m], INK, "bold"), (f"{hu(r['rmsd_added'], 2)} Å · pLDDT {hu(r['plddt_mod'], 0)}", INK, "normal"),
             (f"density at O {hu(dens[(m, site)]['pred_2fofc_mean_sigma'], 1)}σ", INK, "normal")]
    if m == "rarefold":
        assert broken and shifted
        lines += [(f"S–O {P['SO']:.1f} Å, O–Cε {P['CEO']:.2f} Å", MUTED, "normal"), (f"Sδ {dist(a['SD'], e['SD']):.1f} Å off: no rings", MUTED, "normal")]
    else:
        assert not broken and not shifted, m
        lines += [(t, MUTED, "normal") for t in VERD[m]]
    caption(axw, lines)
# D: OCS 46 — Newman projection down Cβ→Sγ (front Cβ, reference Cα; back Sγ with its oxygens)
site = "OCS_9ubf_A_46"; e = load(f"{AN}/{site}/exp_target.pdb")
def ocs(a): return {o: dih(a["CA"], a["CB"], a["SG"], a[o]) for o in ("OD1", "OD2", "OD3") if o in a}
def sol(a): return [dist(a["SG"], a[o]) for o in ("OD1", "OD2", "OD3") if o in a]
E = ocs(e); SOe = float(np.mean(sol(e)))
for k, m in enumerate(ORDER):
    axw = fig.add_axes([X0 + k * (W + GAP), 0.012, W, 0.235])
    if m == "exp":
        wheel(axw, [("", t, "O", False) for t in E.values()], [], "exp", "Cα", True)
        caption(axw, [("Crystal", INK, "bold"), ("three equivalent O", MUTED, "normal")])
        title(axw, "D", "A dictionary flag deletes an oxygen", "OCS 46, PDB 9UBF; Newman projection down Cβ→Sγ, Cα up; dashed rings: crystal oxygens")
        continue
    a = load(f"{AN}/{site}/{m}.pdb"); P = ocs(a); r = res[m][site]; so = sol(a)
    bad = [abs(x - SOe) > 0.15 for x in so]
    wheel(axw, [("", t, "O", b) for (o, t), b in zip(P.items(), bad)], [(t, "O") for t in E.values()], COL[m], "Cα", False)
    lines = [(NAME[m], INK, "bold")]
    if len(P) < 3:
        assert m == "boltz" and "OD2" not in P
        ang = float(np.degrees(np.arccos(np.dot(a["CB"] - a["SG"], a["OD1"] - a["SG"]) / np.linalg.norm(a["CB"] - a["SG"]) / np.linalg.norm(a["OD1"] - a["SG"]))))
        lines += [(f"pLDDT {hu(r['plddt_mod'], 0)} · excluded", INK, "normal"), ("2 of 3 O built (OD2", MUTED, "normal"), ("= CCD leaving atom)", MUTED, "normal"),
                  (f"Cβ–S–O {ang:.0f}°", MUTED, "normal")]
    else:
        lines += [(f"{hu(r['rmsd_added'], 2)} Å · pLDDT {hu(r['plddt_mod'], 0)}", INK, "normal")]
        lines += [(f"S–O {min(so):.2f}–{max(so):.2f} Å", MUTED, "normal")] if any(bad) else [("three O", MUTED, "normal")]
    caption(axw, lines)
save(fig, os.environ.get("FIG3_NAME", "fig3_failure")); print("ok", {m: [round(float(np.median(v)), 2) for v in data[m]] for m in M}, "clash", ncl)
