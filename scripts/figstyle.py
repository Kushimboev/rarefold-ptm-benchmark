"""Shared figure style for the manuscript figures (one palette, one type scale).
v7 (2026-12-03, after the external visual review): model colours re-chosen for colour-vision deficiency and greyscale
(minimum CIE76 distance of any pair: deuteranopia 34, protanopia 19, tritanopia 31; greyscale L* 71/34/59/44), always paired
with a distinct marker; small text in ink, never in a model colour. Figures are drawn at the printed width FIGW (A4 text
width 6.46 in) with no text below 7 pt."""
import matplotlib
import os
matplotlib.use("Agg")
import matplotlib.pyplot as plt
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); FIG = f"{BASE}/paper/figures"
M = ["rarefold", "boltz", "chai", "af3"]
NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
COL = {"rarefold": "#E69F00", "boltz": "#1F4E9C", "chai": "#2CA25F", "af3": "#B03A84"}
FIGW = 6.4                     # printed width (in); the manuscript embeds every figure at this width
MK = {"rarefold": "s", "boltz": "o", "chai": "^", "af3": "D"}
INK, MUTED, GRID, PALE = "#1f1f1e", "#6b6a64", "#e6e5e0", "#f2f1ec"
EXP = "#6a3d9a"   # 2026-12-02: oksidlangan Cys/Met, faqat eksperiment rasmlari (Fig. 2) uchun urg'u rangi; model ranglariga o'xshamaydi
FLOOR, ORACLE, GUESS, CATA = 0.32, 0.4, 2.52, 2.0   # v7 (2026-12-03): kutubxona auth-zanjir tuzatishidan keyin (v6: 0.32, 0.41, 4.37)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9.5, "axes.labelsize": 9,
                     "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.8, "savefig.dpi": 300})
def title(ax, letter, finding, sub=None):
    """Panel title = letter + the panel's finding (bold); optional grey sub-line."""
    ax.set_title(f"{letter}  {finding}", loc="left", fontweight="bold", color=INK, pad=14 if sub else 6)
    if sub: ax.text(0, 1.015, sub, transform=ax.transAxes, fontsize=7.6, color=MUTED, va="bottom")
def save(fig, name):
    for ext in ("png", "pdf"): fig.savefig(f"{FIG}/{name}.{ext}", facecolor="white", bbox_inches="tight")
