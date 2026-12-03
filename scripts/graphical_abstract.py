#!/usr/bin/env python3
"""Graphical abstract (v7, 2026-12-03): the Fig. 3C story on its own — AlphaFold 3 model of 9UBF by pLDDT, MHO 67 in the crystal with its
electron density and the three models' side chains, and the error along the chain. Renders from scripts/fig3_render.py, profile from
scripts/p51_site_profile.py. Output: paper/figures/graphical_abstract.{png,pdf}"""
import os, csv, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
import matplotlib.image as mpimg
from matplotlib.patches import Rectangle, ConnectionPatch
from matplotlib.lines import Line2D
RD = f"{FIG}/render"
def crop(img, pad=25):
    mm = (img[..., :3] < 0.975).any(axis=2); ys, xs = np.where(mm)
    return img[max(ys.min() - pad, 0):ys.max() + pad, max(xs.min() - pad, 0):xs.max() + pad], (max(ys.min() - pad, 0), max(xs.min() - pad, 0))
ov, (oy, ox) = crop(mpimg.imread(f"{RD}/mho67_overview.png")); zm = mpimg.imread(f"{RD}/mho67_zoom.png"); ZW = zm.shape[0] - 1
mk = mpimg.imread(f"{RD}/mho67_overview_mask.png"); sel = (mk[..., 0] > 0.8) & (mk[..., 1] < 0.3) & (mk[..., 2] > 0.8); sy, sx = np.where(sel); cy, cx = sy.mean() - oy, sx.mean() - ox
fig = plt.figure(figsize=(FIGW, 2.9))
fig.text(0.01, 0.97, "Confident but misplaced: the models put the oxygen where the crystal has none",
         fontweight="bold", fontsize=9, color=INK, va="top")
a1 = fig.add_axes([0.0, 0.14, 0.27, 0.70]); a1.imshow(ov); a1.axis("off")
a2 = fig.add_axes([0.29, 0.14, 0.31, 0.70]); a2.imshow(zm); a2.axis("off")
r_ = 0.09 * ov.shape[1]; a1.add_patch(Rectangle((cx - r_, cy - r_), 2 * r_, 2 * r_, fill=False, ec=INK, lw=0.9))
for (xa, ya), (xb, yb) in (((cx + r_, cy - r_), (0, 0)), ((cx + r_, cy + r_), (0, ZW))):
    fig.add_artist(ConnectionPatch((xa, ya), (xb, yb), "data", "data", axesA=a1, axesB=a2, color=MUTED, lw=0.7, ls=(0, (3, 2))))
a2.add_patch(Rectangle((0, 0), ZW, ZW, fill=False, ec=INK, lw=0.9))
a1.text(0.02, 1.0, "AlphaFold 3 model by pLDDT (blue > 90)", transform=a1.transAxes, fontsize=7.4, color=INK, va="bottom")
a2.text(0.0, 1.01, "crystal O in its density; models' O outside", transform=a2.transAxes, fontsize=7.4, color=INK, va="bottom")
a2.legend(handles=[Line2D([], [], marker="o", ls="", color="#d62728", markersize=5.5, label="crystal")] + [Line2D([], [], marker="o", ls="", color=COL[m], markersize=5.5, label=NAME[m]) for m in ("boltz", "chai", "af3")],
          loc="upper left", bbox_to_anchor=(-0.03, 0.0), ncol=4, frameon=False, fontsize=7.0, handletextpad=0.05, columnspacing=0.4)
PR = list(csv.DictReader(open(f"{BASE}/benchmark/site_profile_MHO_9ubf_A_67.tsv"), delimiter="\t"))
c3 = fig.add_axes([0.70, 0.22, 0.29, 0.52])
c3.axhspan(0, FLOOR, color="#dfeee6", lw=0, zorder=0); c3.axhline(CATA, color=MUTED, lw=0.8, zorder=1); c3.axvspan(-0.45, 0.45, color=PALE, lw=0, zorder=0)
for k, m in enumerate(("boltz", "chai", "af3")):
    dx_ = (k - 1) * 0.22; rows = [r for r in PR if r["model"] == m]
    sc_ = [(int(r["offset"]) + dx_, float(r["rmsd"])) for r in rows if r["atoms"] == "side_chain" and r["rmsd"]]
    c3.scatter([x for x, _ in sc_], [y for _, y in sc_], s=10, marker=MK[m], color=COL[m], lw=0, zorder=3, alpha=0.9)
    ad = [r for r in rows if r["atoms"] == "added"][0]; c3.scatter([dx_], [float(ad["rmsd"])], s=38, marker=MK[m], color=COL[m], edgecolor="white", lw=0.6, zorder=4)
c3.set_xlim(-8.6, 8.6); c3.set_ylim(0, 3.6); c3.set_yticks([0, 1, 2, 3]); c3.set_xticks([-8, 0, 8]); c3.set_xticklabels(["−8", "PTM", "+8"], fontsize=7.2)
c3.tick_params(axis="y", labelsize=7.2); c3.set_ylabel("error (Å)", fontsize=7.6); c3.grid(axis="y", color=GRID, lw=0.6); c3.set_axisbelow(True)
c3.text(0, 3.95, "neighbours right, PTM wrong", ha="center", fontsize=7.4, color=INK, va="bottom")
save(fig, "graphical_abstract"); print("ok")
