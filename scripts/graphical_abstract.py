#!/usr/bin/env python3
"""Graphical abstract (v7, 2026-12-03, redrawn after the third visual review): left, one confident failure — AlphaFold 3 model of 9UBF
coloured by pLDDT and MHO 67 (author 263) in the crystal with its 2mFo-DFc density and the three models' oxygens, labelled directly;
right, the two cohort numbers of the abstract — distal neighbour atoms vs added oxygens (site medians, Table 1 / R34) and the
catastrophic rate at pLDDT >= 90 for PTM vs matched canonical atoms (r34 points, same rule as Fig. 4B). No number is typed by hand.
Renders from scripts/fig3_render.py. Output: paper/figures/graphical_abstract.{png,pdf}"""
import os, csv, sys, json, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
import matplotlib.image as mpimg
from matplotlib.patches import Rectangle, ConnectionPatch
from matplotlib.lines import Line2D
import main_sel as MS
RD = f"{FIG}/render"; M3 = ("boltz", "chai", "af3")
# ---- cohort numbers (oxidised Cys/Met hold-out), from the same files as Fig. 1B and Fig. 4B ----
ci = {(r["model"], r["measure"]): r for r in csv.DictReader(open(f"{BASE}/benchmark/table1_ci.tsv"), delimiter="\t")}
PTM = {m: float(ci[(m, "median_rmsd_added")]["value"]) for m in M3}
nb = collections.defaultdict(list)
for r in csv.DictReader(open(f"{BASE}/benchmark/r34_sites.tsv"), delimiter="\t"):
    if r["chem"] == "oxidation" and r["neighbour_dplus_median"] not in ("", "None"): nb[r["model"]].append(float(r["neighbour_dplus_median"]))
NB = {m: float(np.median(nb[m])) for m in M3}
def rate90(rows):
    v = [int(r["catastrophic"]) for r in rows if float(r["plddt"]) >= 90]; return 100 * np.mean(v)
pts = {m: list(csv.DictReader(open(f"{BASE}/benchmark/r34_points_{m}.tsv"), delimiter="\t")) for m in M3}
HI_P = {m: rate90([r for r in pts[m] if r["kind"] == "ptm" and r["chem"] == "oxidation"]) for m in M3}
HI_C = {m: rate90([r for r in pts[m] if r["kind"] == "canonical_dplus" and r["chem"] == "oxidation"]) for m in M3}
print("neighbours", NB, "PTM", PTM, "pLDDT>=90 PTM", HI_P, "canonical", HI_C)
# ---- renders ----
def crop(img, pad=25):
    mm = (img[..., :3] < 0.975).any(axis=2); ys, xs = np.where(mm)
    return img[max(ys.min() - pad, 0):ys.max() + pad, max(xs.min() - pad, 0):xs.max() + pad], (max(ys.min() - pad, 0), max(xs.min() - pad, 0))
ov, (oy, ox) = crop(mpimg.imread(f"{RD}/mho67_overview.png")); from zoom_crop import zoom_crop; zm, zmk = zoom_crop(RD, FL=0.43); ZW = zm.shape[1] - 1; ZH = zm.shape[0] - 1
mk = mpimg.imread(f"{RD}/mho67_overview_mask.png"); sel = (mk[..., 0] > 0.8) & (mk[..., 1] < 0.3) & (mk[..., 2] > 0.8); sy, sx = np.where(sel); cy, cx = sy.mean() - oy, sx.mean() - ox
FS, FL = 10, 9.5                       # body and label font sizes: a graphical abstract is shown small
fig = plt.figure(figsize=(FIGW * 1.25, 4.0))
fig.text(0.01, 0.975, "High pLDDT does not verify a modified side chain", fontweight="bold", fontsize=13, color=INK, va="top")
fig.text(0.01, 0.905, "Oxidised Cys/Met, hold-out crystal structures: neighbours placed right, added oxygens wrong, confidence high",
         fontsize=FS, color=MUTED, va="top")
a1 = fig.add_axes([0.0, 0.17, 0.235, 0.62]); a1.imshow(ov); a1.axis("off")
a2 = fig.add_axes([0.265, 0.07, 0.30, 0.72]); a2.imshow(zm); a2.axis("off")
r_ = 0.09 * ov.shape[1]; a1.add_patch(Rectangle((cx - r_, cy - r_), 2 * r_, 2 * r_, fill=False, ec=INK, lw=1.0))
for (xa, ya), (xb, yb) in (((cx + r_, cy - r_), (0, 0)), ((cx + r_, cy + r_), (0, ZH))):
    fig.add_artist(ConnectionPatch((xa, ya), (xb, yb), "data", "data", axesA=a1, axesB=a2, color=MUTED, lw=0.8, ls=(0, (3, 2))))
a2.add_patch(Rectangle((0, 0), ZW, ZH, fill=False, ec=INK, lw=1.0))
pl67 = float([r for r in MS.results_rows("af3") if r["site"] == "MHO_9ubf_A_67"][0]["plddt_mod"])
a1.text(0.5, 1.02, "AlphaFold 3 model, 9UBF", transform=a1.transAxes, fontsize=FL, color=INK, ha="center", va="bottom")
a1.annotate(f"MHO 67\npLDDT {pl67:.0f}", xy=(cx - r_, cy + r_ * 0.6), xytext=(-0.02, -0.06), textcoords="axes fraction", fontsize=FL, color=INK, ha="left", va="bottom",
            fontweight="bold", arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
a1.legend(handles=[Line2D([], [], marker="s", ls="", color=c_, markersize=8, label=l) for c_, l in (("#0053D6", "> 90"), ("#65CBF3", "70–90"), ("#FFDB13", "50–70"), ("#FF7D45", "< 50"))],
          loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=FL - 0.5, handletextpad=0.1, columnspacing=0.8, title="pLDDT", title_fontsize=FL - 0.5)
a2.text(0.5, 1.02, "MHO 67 in the crystal", transform=a2.transAxes, fontsize=FL, color=INK, ha="center", va="bottom")
a2.text(0.5, -0.01, "cloud: electron density at 1σ\ndashes: H-bonds to Thr 64\nlabels: density at each oxygen", transform=a2.transAxes, fontsize=FL, color=INK, ha="center", va="top")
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
    a2.annotate(LAB[m], xy=(x_, y_), xytext=(xl_, ty), fontsize=FL, color=INK, ha="right", va="center",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=4))
x_, y_ = pos_["exp"]
a2.annotate(LAB["exp"], xy=(x_, y_), xytext=(x_, y_ + 0.22 * ZW), fontsize=FL, color=INK, ha="center", va="center", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=4))
if "t64" in pos_: a2.text(pos_["t64"][0], pos_["t64"][1] - 0.07 * ZW, "Thr 64", fontsize=FL, color=MUTED, ha="center", va="bottom")
# ---- right: the two cohort contrasts, one row per model ----
def dumbbell(ax, left, right, xlab, fmt, xmax, lab_l, lab_r):
    for k, m in enumerate(M3):
        y = 2 - k
        ax.plot([left[m], right[m]], [y, y], color="#e6e5e0", lw=4, solid_capstyle="round", zorder=1)
        ax.scatter([left[m]], [y], marker=MK[m], s=55, facecolor="white", edgecolor=COL[m], lw=1.6, zorder=3)
        ax.scatter([right[m]], [y], marker=MK[m], s=65, color=COL[m], zorder=3)
        ax.text(right[m] + 0.07 * xmax, y, fmt(right[m]), fontsize=FL, color=INK, va="center")
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels([NAME[m] for m in M3], fontsize=FL); ax.set_ylim(-0.6, 3.0); ax.set_xlim(0, xmax)
    ax.tick_params(axis="x", labelsize=FL - 0.5); ax.set_xlabel(xlab, fontsize=FS); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.text(min(left.values()), 2.55, lab_l, fontsize=FL, color=MUTED, ha="center", va="bottom")
    ax.text(np.mean(list(right.values())), 2.55, lab_r, fontsize=FL, color=INK, ha="center", va="bottom", fontweight="bold")
b1 = fig.add_axes([0.70, 0.50, 0.24, 0.27]); dumbbell(b1, NB, PTM, "median error (Å)", lambda v: f"{v:.2f}", 2.15, "neighbours", "added O")
b2 = fig.add_axes([0.70, 0.08, 0.24, 0.27]); dumbbell(b2, HI_C, HI_P, "wrong by > 2 Å at pLDDT ≥ 90 (%)", lambda v: f"{v:.0f} %", 50, "canonical", "PTM")
save(fig, "graphical_abstract"); print("ok")
