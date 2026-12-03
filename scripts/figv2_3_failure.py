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
fig = plt.figure(figsize=(FIGW, 6.75))
ax = fig.add_axes([0.095, 0.745, 0.455, 0.215]); bx = fig.add_axes([0.745, 0.745, 0.235, 0.215])
cats = ["neighbours,\nbeyond Cγ", "parent residue\n(unmodified run)", "added atoms\nof the PTM"]
LO = 0.012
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

# ---------- C, D: renders (scripts/fig3_render.py) and the error profile around the site (scripts/p51_site_profile.py) ----------
import matplotlib.image as mpimg, json as _json
from matplotlib.patches import Rectangle, ConnectionPatch
RD = f"{FIG}/render"
def crop(img, pad=25, square=False):
    mm = (img[..., :3] < 0.975).any(axis=2); ys, xs = np.where(mm); y0, y1, x0, x1 = ys.min(), ys.max(), xs.min(), xs.max()
    if square:
        cy, cx, h = (y0 + y1) // 2, (x0 + x1) // 2, max(y1 - y0, x1 - x0) // 2; y0, y1, x0, x1 = cy - h, cy + h, cx - h, cx + h
    return img[max(y0 - pad, 0):y1 + pad, max(x0 - pad, 0):x1 + pad], (max(y0 - pad, 0), max(x0 - pad, 0))
ov, (oy, ox) = crop(mpimg.imread(f"{RD}/mho67_overview.png")); from zoom_crop import zoom_crop; zm, zmk = zoom_crop(RD); ZW = zm.shape[1] - 1; ZH = zm.shape[0] - 1
mk = mpimg.imread(f"{RD}/mho67_overview_mask.png"); sel = (mk[..., 0] > 0.8) & (mk[..., 1] < 0.3) & (mk[..., 2] > 0.8); sy, sx = np.where(sel); cy, cx = sy.mean() - oy, sx.mean() - ox
HB = _json.load(open(f"{RD}/mho67_zoom_hbonds.json"))
fig.text(0.02, 0.638, "C  Confidently wrong: no prediction puts the oxygen in the density", fontweight="bold", fontsize=9.5, color=INK, va="bottom")
fig.text(0.02, 0.619, "MHO 67 (author 263), PDB 9UBF: the model, the site in the crystal (2mFo−DFc, 1σ) and the error along the chain",
         fontsize=7.6, color=MUTED, va="bottom")
a1 = fig.add_axes([0.0, 0.365, 0.255, 0.245]); a1.imshow(ov); a1.axis("off")
a2 = fig.add_axes([0.275, 0.365, 0.30, 0.245]); a2.imshow(zm); a2.axis("off")
r_ = 0.09 * ov.shape[1]; a1.add_patch(Rectangle((cx - r_, cy - r_), 2 * r_, 2 * r_, fill=False, ec=INK, lw=0.9))
pl67 = float([r for r in MS.results_rows("af3") if r["site"] == "MHO_9ubf_A_67"][0]["plddt_mod"])
a1.annotate(f"MHO 67\npLDDT {pl67:.0f}", xy=(cx - r_, cy), xytext=(0.02, 0.08), textcoords="axes fraction", fontsize=7.3, color=INK, ha="left", va="bottom",
            arrowprops=dict(arrowstyle="-", color=INK, lw=0.7))
for (xa, ya), (xb, yb) in (((cx + r_, cy - r_), (0, 0)), ((cx + r_, cy + r_), (0, ZH))):
    fig.add_artist(ConnectionPatch((xa, ya), (xb, yb), "data", "data", axesA=a1, axesB=a2, color=MUTED, lw=0.7, ls=(0, (3, 2))))
a2.add_patch(Rectangle((0, 0), ZW, ZH, fill=False, ec=INK, lw=0.9))
# direct labels on the four oxygens (positions from a flat-colour mask of the same view)
pos_ = {}
for k, rgb in (("exp", (1, 0, 0)), ("boltz", (0, 1, 0)), ("chai", (0, 0, 1)), ("af3", (1, 0, 1)), ("t64", (0, 1, 1))):
    yy, xx = np.where(np.all(np.abs(zmk - np.array(rgb)) < 0.25, axis=2))
    if len(yy): pos_[k] = (xx.mean(), yy.mean())
DEN = {r["model"]: r for r in csv.DictReader(open(f"{BASE}/benchmark/r35_density.tsv"), delimiter="\t") if r["site"] == "MHO_9ubf_A_67"}
from decimal import Decimal as _D, ROUND_HALF_UP as _HU
sg = lambda v: f"{_D(str(v)).quantize(_D('0.1'), rounding=_HU)}σ".replace("-", "−")   # half-up, as in Figure S1
LAB = {"exp": f"crystal O  {sg(DEN['af3']['dep_2fofc_mean_sigma'])}"}
LAB.update({m: f"{NAME[m]}\n{sg(DEN[m]['pred_2fofc_mean_sigma'])}" for m in ("boltz", "chai", "af3")})
ys_ = sorted(("boltz", "chai", "af3"), key=lambda m: pos_[m][1]); xl_ = min(pos_[m][0] for m in ys_) - 0.08 * ZW
for n_, m in enumerate(ys_):          # model labels stacked on the left, in the vertical order of their oxygens
    x_, y_ = pos_[m]; ty = pos_[ys_[1]][1] + (n_ - 1) * 0.17 * ZW
    a2.annotate(LAB[m], xy=(x_, y_), xytext=(xl_, ty), fontsize=7.3, color=INK, ha="right", va="center",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=4))
x_, y_ = pos_["exp"]
a2.annotate(LAB["exp"], xy=(x_, y_), xytext=(x_, y_ + 0.22 * ZW), fontsize=7.3, color=INK, ha="center", va="center", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=4))
if "t64" in pos_: a2.text(pos_["t64"][0], pos_["t64"][1] - 0.07 * ZW, "Thr 64", fontsize=7.3, color=MUTED, ha="center", va="bottom")
a1.legend(handles=[Line2D([], [], marker="s", ls="", color=c_, markersize=5.5, label=l) for c_, l in (("#0053D6", "> 90"), ("#65CBF3", "70–90"), ("#FFDB13", "50–70"), ("#FF7D45", "< 50"))],
          loc="upper left", bbox_to_anchor=(0.0, 0.03), ncol=2, frameon=False, fontsize=7.2, handletextpad=0.1, columnspacing=0.6, title="AlphaFold 3 pLDDT", title_fontsize=7.2, alignment="left")
a2.legend(handles=[Line2D([], [], marker="s", ls="", color="#9EBFE3", markeredgecolor="#7f9fc4", markersize=8, label="electron density at 1σ (cloud);\nvalue at each oxygen in the labels"),
                   Line2D([], [], ls=(0, (2, 1.5)), color="#333333", lw=1.2, label=f"H-bond to Thr 64 ({HB['hbond_N']:.1f}, {HB['hbond_OG1']:.1f} Å)")],
          loc="upper left", bbox_to_anchor=(-0.02, 0.0), ncol=1, frameon=False, fontsize=7.2, handletextpad=0.4)
PR = list(csv.DictReader(open(f"{BASE}/benchmark/site_profile_MHO_9ubf_A_67.tsv"), delimiter="\t"))
c3 = fig.add_axes([0.675, 0.40, 0.31, 0.165])
c3.axhspan(0, FLOOR, color="#dfeee6", lw=0, zorder=0); c3.axhline(CATA, color=MUTED, lw=0.8, zorder=1); c3.axvspan(-0.45, 0.45, color=PALE, lw=0, zorder=0)
for k, m in enumerate(("boltz", "chai", "af3")):
    dx_ = (k - 1) * 0.22; rows = [r for r in PR if r["model"] == m]
    sc_ = [(int(r["offset"]) + dx_, float(r["rmsd"])) for r in rows if r["atoms"] == "distal" and r["rmsd"]]
    c3.scatter([x for x, _ in sc_], [y for _, y in sc_], s=11, marker=MK[m], color=COL[m], lw=0, zorder=3, alpha=0.9)
    ad = [r for r in rows if r["atoms"] == "added"][0]; c3.scatter([dx_], [float(ad["rmsd"])], s=40, marker=MK[m], color=COL[m], edgecolor="white", lw=0.6, zorder=4)
g73 = [r for r in PR if r["offset"] == "6" and r["model"] == "af3"][0]
c3.annotate(f"{g73['residue'].capitalize()} {67 + 6}", xy=(6.2, 3.05), xytext=(3.2, 3.35), fontsize=7.2, color=INK, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
c3.set_xlim(-8.6, 8.6); c3.set_ylim(0, 3.6); c3.set_yticks([0, 1, 2, 3]); c3.set_xticks([-8, -4, 0, 4, 8]); c3.set_xticklabels(["−8", "−4", "MHO 67", "+4", "+8"], fontsize=7.2)
c3.set_xlabel("residue position", fontsize=7.6); c3.set_ylabel("RMSD (Å)", fontsize=7.6); c3.tick_params(axis="y", labelsize=7.2); c3.grid(axis="y", color=GRID, lw=0.6); c3.set_axisbelow(True)
c3.text(-8.4, CATA - 0.06, "catastrophic", ha="left", va="top", fontsize=7.2, color=MUTED); c3.text(-8.4, FLOOR + 0.04, "floor", ha="left", va="bottom", fontsize=7.2, color=MUTED)
c3.legend(handles=[Line2D([], [], marker=MK[m], ls="", color=COL[m], markersize=4.5, label=NAME[m]) for m in ("boltz", "chai", "af3")], loc="upper center",
          bbox_to_anchor=(0.45, -0.36), ncol=3, frameon=False, fontsize=7.2, handletextpad=0.1, columnspacing=0.6, title="small: distal atoms; large: added O", title_fontsize=7.2)
for r in [r for r in PR if r["model"] == "af3"]:
    p_ = float(r["plddt"]); cl = "#0053D6" if p_ > 90 else "#65CBF3" if p_ > 70 else "#FFDB13" if p_ > 50 else "#FF7D45"
    c3.add_patch(Rectangle((int(r["offset"]) - 0.45, 3.85), 0.9, 0.35, color=cl, clip_on=False, lw=0))
c3.text(-9.1, 4.02, "AF3 pLDDT", fontsize=7.2, color=MUTED, va="center", ha="right")
# D: OCS 46, three structures in the same orientation
fig.text(0.02, 0.232, "D  A dictionary flag deletes an oxygen", fontweight="bold", fontsize=9.5, color=INK, va="bottom")
fig.text(0.02, 0.213, "OCS 46 (author 242), PDB 9UBF, same orientation; Boltz-2 omits OD2, the CCD leaving atom, at all its OCS sites", fontsize=7.6, color=MUTED, va="bottom")
for k, (m, lab) in enumerate((("exp", "Crystal: three O"), ("boltz", "Boltz-2: two O"), ("af3", "AlphaFold 3: three O"))):
    ad = fig.add_axes([0.04 + k * 0.215, 0.03, 0.165, 0.165]); im, _ = crop(mpimg.imread(f"{RD}/ocs46_{m}.png"), 30, square=True); ad.imshow(im); ad.axis("off")
    ad.text(0.5, -0.04, lab, transform=ad.transAxes, ha="center", va="top", fontsize=7.4, color=INK, fontweight="bold" if m == "exp" else "normal")
r46 = {m: [r for r in MS.results_rows(m) if r["site"] == "OCS_9ubf_A_46"][0] for m in ("boltz", "chai", "af3")}
fig.text(0.685, 0.11, f"Boltz-2 pLDDT {float(r46['boltz']['plddt_mod']):.0f}: incomplete, excluded\nChai-1 and AlphaFold 3 build all three\n({float(r46['chai']['rmsd_added']):.2f} and {float(r46['af3']['rmsd_added']):.2f} Å)",
         fontsize=7.4, color=INK, va="center", linespacing=1.3)
save(fig, os.environ.get("FIG3_NAME", "fig3_failure")); print("ok", {m: [round(float(np.median(v)), 2) for v in data[m]] for m in M}, "clash", ncl)
