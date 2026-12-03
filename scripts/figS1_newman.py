#!/usr/bin/env python3
"""Supporting Figure S1 (v7, 2026-12-03): Newman projections of MHO 67 and OCS 46 of PDB 9UBF, crystal and every model, moved
from manuscript Fig. 3C/D when those panels became renders (scripts/fig3_render.py). Torsions in each structure's own frame;
density at the predicted oxygen from r35_density.tsv; sulfur configuration checked against r39."""
import os, csv, sys
import numpy as np
from decimal import Decimal, ROUND_HALF_UP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
import main_sel as MS
hu = lambda x, d: str(Decimal(str(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)).replace("-", "−")
fig = plt.figure(figsize=(FIGW, 4.9))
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
    axw = fig.add_axes([X0 + k * (W + GAP), 0.50, W, 0.42])
    if m == "exp":
        wheel(axw, [("Cε", E["CE"], "C", False), ("Oδ", E["O"], "O", False), ("", E["lp"], "lp", False)], [], "exp", "Cβ", True)
        caption(axw, [("Crystal", INK, "bold"), (f"density at Oδ {hu(den_exp, 1)}σ", INK, "normal"), ("× lone pair", MUTED, "normal")])
        title(axw, "A", "MHO 67 (author 263), PDB 9UBF: where each model puts the oxygen",
              "Newman projection down Cγ→Sδ, Cβ up; dashed ring: crystal O, dotted ring: crystal Cε; ×, lone pair")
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
    axw = fig.add_axes([X0 + k * (W + GAP), 0.0, W, 0.42])
    if m == "exp":
        wheel(axw, [("", t, "O", False) for t in E.values()], [], "exp", "Cα", True)
        caption(axw, [("Crystal", INK, "bold"), ("three equivalent O", MUTED, "normal")])
        title(axw, "B", "OCS 46 (author 242), PDB 9UBF: the oxygens each model builds", "Newman projection down Cβ→Sγ, Cα up; dashed rings: crystal oxygens; dashed bonds: S–O > 0.15 Å from the crystal")
        continue
    a = load(f"{AN}/{site}/{m}.pdb"); P = ocs(a); r = res[m][site]; so = sol(a)
    bad = [abs(x - SOe) > 0.15 for x in so]
    wheel(axw, [("", t, "O", b) for (o, t), b in zip(P.items(), bad)], [(t, "O") for t in E.values()], COL[m], "Cα", False)
    lines = [(NAME[m], INK, "bold")]
    if len(P) < 3:
        assert m == "boltz" and "OD2" not in P
        ang = float(np.degrees(np.arccos(np.dot(a["CB"] - a["SG"], a["OD1"] - a["SG"]) / np.linalg.norm(a["CB"] - a["SG"]) / np.linalg.norm(a["OD1"] - a["SG"]))))
        lines += [(f"pLDDT {hu(r['plddt_mod'], 0)} · excluded", INK, "normal"), ("2 of 3 O built (OD2", MUTED, "normal"), ("= CCD leaving atom)", MUTED, "normal"),
                  (f"Cβ–S–O {hu(ang, 0)}°", MUTED, "normal")]
    else:
        lines += [(f"{hu(r['rmsd_added'], 2)} Å · pLDDT {hu(r['plddt_mod'], 0)}", INK, "normal")]
        lines += [(f"S–O {min(so):.2f}–{max(so):.2f} Å", MUTED, "normal")] if any(bad) else [("three O", MUTED, "normal")]
    caption(axw, lines)
save(fig, "figS1_newman"); print("ok")
