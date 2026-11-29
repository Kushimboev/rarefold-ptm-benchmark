#!/usr/bin/env python3
"""Ustoz uchun inglizcha ko'rsatma hujjati: nima qilindi, asosiy natijalar, to'rt figurani qanday o'qish kerak.
Ishlatish: python3 scripts/p39_overview_doc.py && soffice --headless --convert-to pdf --outdir paper paper/RareFold_PTM_overview.docx"""
import os, docx
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = f"{B}/paper/figures"
d = docx.Document()
for s in d.sections:
    s.top_margin = s.bottom_margin = Cm(1.8); s.left_margin = s.right_margin = Cm(2.0)
st = d.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(10)
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.12
GREY = RGBColor(0x55, 0x55, 0x55)

def H(t, sz=13, before=12):
    p = d.add_paragraph(); r = p.add_run(t); r.bold = True; r.font.size = Pt(sz)
    p.paragraph_format.space_before = Pt(before); p.paragraph_format.space_after = Pt(4); return p
def P(t, size=10, italic=False, grey=False, after=6):
    p = d.add_paragraph(); r = p.add_run(t); r.font.size = Pt(size); r.italic = italic
    if grey: r.font.color.rgb = GREY
    p.paragraph_format.space_after = Pt(after); return p
def B_(head, t):
    p = d.add_paragraph(style="List Bullet"); p.paragraph_format.space_after = Pt(3)
    r = p.add_run(head); r.bold = True; p.add_run(t); return p
def NUM(head, t):
    p = d.add_paragraph(style="List Number"); p.paragraph_format.space_after = Pt(4)
    r = p.add_run(head); r.bold = True; p.add_run(t); return p
def fig(name, h_cm, title, shows, read):
    d.add_picture(f"{FIG}/{name}.png", width=Cm(16.4))
    d.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = d.add_paragraph(); p.paragraph_format.space_before = Pt(2)
    r = p.add_run(title); r.bold = True; r.font.size = Pt(9.5)
    q = d.add_paragraph(); q.paragraph_format.space_after = Pt(10)
    r = q.add_run("What it shows. "); r.bold = True; r.font.size = Pt(9.5)
    r = q.add_run(shows + "  "); r.font.size = Pt(9.5)
    r = q.add_run("How to read it. "); r.bold = True; r.font.size = Pt(9.5)
    r = q.add_run(read); r.font.size = Pt(9.5)

# ---------- title ----------
p = d.add_paragraph(); r = p.add_run("Do AI structure predictors put modified residues where crystallography finds them?")
r.bold = True; r.font.size = Pt(15); p.paragraph_format.space_after = Pt(2)
P("An overview of the RareFold_PTM benchmark, written to be read before the manuscript.", 10.5, italic=True, after=2)
P("S. Qoshimboyev, J. Razzokov  ·  26 November 2026  ·  preprint on bioRxiv: doi.org/10.64898/2026.11.26.769521  ·  data and code: doi.org/10.5281/zenodo.24490115", 9, grey=True, after=10)

H("1. The question, and why it is ours", 13, 4)
P("AI structure predictors now accept post-translationally modified residues. You declare the modification in the input "
  "— oxidised cysteine, methionine sulfoxide, phosphoserine, methyl-lysine — and a complete atomic model comes back. "
  "Nobody had asked the plain question: are the added atoms (the oxygens of a sulfoxide, the methyl groups of a methylated "
  "lysine) where crystallography finds them, and does the model's own confidence say when they are not?")
P("For our programme the question is not academic. Where the added oxygens point decides whether an oxidation blocks a "
  "binding site, rewires a hydrogen bond, or does nothing at all. If a predictor places those atoms correctly, it can "
  "screen oxidation sites before any simulation; if it does not, molecular dynamics remains the only way to see them.")

H("2. What was done")
NUM("Census. ", "Every modified residue in the PDB, then three filters: X-ray at 2.0 Å or better; deposited on or after "
    "1 July 2025, i.e. after the training cut-off of every model tested; and the same modification never seen at that same "
    "site before the cut-off. 176 sites survive, 35 of them oxidised Cys/Met in 25 proteins; depending on the model, 29 to 34 of those also pass the per-site completeness and backbone checks and enter the main table. The set is small because the "
    "PDB is — it is a census, not a selection.")
NUM("A ruler built from experiment alone, before any model was run. ", "Three lines: the noise floor (the same site in two "
    "independent crystals, 0.32 Å), the oracle (the closest rotamer in a library built only from pre-cut-off structures, "
    "0.41 Å) and a model-free guess (the commonest rotamer, 4.17 Å). The distance between oracle and guess is the whole "
    "task: a nearly correct conformation almost always exists, so the problem is selection, not invention.")
NUM("Predictions. ", "Four models with identical inputs and the same ColabFold alignments: RareFold (a 49-letter alphabet "
    "trained on noncanonical residues), Boltz-2, Chai-1 and AlphaFold 3. Every site is predicted twice — once with the "
    "modification declared and once as the plain parent residue — so the modification's own contribution can be separated. "
    "Five diffusion samples per site for the main table, and for oxidation four further seeds, 25 samples per site.")
NUM("Measurement in a local frame. ", "The prediction is superposed on the crystal using only the backbone window around "
    "the site, then the error is split in two: the parent atoms (the ordinary part of the side chain) and the added atoms "
    "(the chemistry the model is being asked about). Everything is judged on the added atoms.")
NUM("Rules fixed before the numbers. ", "Every threshold was written into a dated, version-controlled plan before the "
    "corresponding number existed — 39 rules in all. Rules whose conditions were not met are reported without a verdict "
    "rather than quietly dropped. This is what makes the result hard to argue with.")

d.add_page_break()
H("3. The ruler", 13, 0)
fig("fig2_ruler", 11.0, "Figure 2 of the manuscript — experiment sets the ruler.",
    "How reproducible the added atoms are in experiment itself, per modification type, and how far the model-free guess sits.",
    "Rigid redox modifications (oxidised Cys, methionine sulfoxide) repeat to about 0.3 Å between independent crystals — "
    "that is the best any model could possibly do. Long flexible modifications (phosphoserine, acetyl-lysine) scatter much "
    "more, and panel B shows why: a large part of that scatter comes from the crystal lattice, not from the chemistry. "
    "This is why the benchmark's main claim is made on oxidation, where the experimental line is sharp.")

H("4. The main result")
P("On oxidised Cys/Met, all four models land between the guess and the oracle — closer to the guess than to experiment.")
t = d.add_table(rows=1, cols=4); t.style = "Table Grid"; t.alignment = WD_TABLE_ALIGNMENT.CENTER
for i, x in enumerate(["model", "added atoms, Å", "catastrophic (> 2 Å)", "neighbouring distal atoms, Å"]):
    c = t.rows[0].cells[i]; c.text = ""; r = c.paragraphs[0].add_run(x); r.bold = True; r.font.size = Pt(9)
for row in [["RareFold", "2.77", "83 %", "3.00"], ["Boltz-2", "1.51", "41 %", "0.38"],
            ["Chai-1", "1.34", "29 %", "0.38"], ["AlphaFold 3", "1.19", "30 %", "0.35"],
            ["experiment (noise floor)", "0.32", "—", "—"], ["oracle rotamer", "0.41", "—", "—"],
            ["model-free guess", "4.17", "—", "—"]]:
    cells = t.add_row().cells
    for i, x in enumerate(row):
        cells[i].text = ""; r = cells[i].paragraphs[0].add_run(x); r.font.size = Pt(9); r.bold = (i == 0)
P("The last column is the control that makes the finding specific. In the same proteins, at the same depth along the side "
  "chain, the three all-atom models place ordinary canonical atoms to 0.35–0.38 Å — essentially perfectly. They build the "
  "neighbourhood correctly and then choose the wrong rotamer for the modified residue. RareFold is a different case: it "
  "misplaces ordinary side chains too (3.00 Å), so its PTM error is inherited from a general weakness.", after=10)
fig("fig1_overview", 11.0, "Figure 1 of the manuscript — the benchmark at a glance.",
    "Panel A is the four-step protocol; panel B is the table above, drawn on the ruler with clustered confidence intervals.",
    "Read panel B left to right: the shaded band on the left is experimental reproducibility, the band on the right is "
    "catastrophic error. Every model sits in between. The intervals are clustered by protein, so repeated structures of the "
    "same protein cannot inflate the significance.")

d.add_page_break()
H("5. Where the error sits", 13, 0)
fig("fig3_failure", 14.7, "Figure 3 of the manuscript — where and how the models fail.",
    "Panel A splits the error by atom class; panel B asks whether the wrong placements are physically impossible; panels C "
    "and D are two real sites.",
    "Panel A is the core picture: neighbouring canonical atoms and the parent atoms are placed accurately, the added atoms "
    "are not — the error is specific to the modification. Panel B shows the wrong rotamers are clash-free, i.e. they look "
    "physically reasonable, which is exactly why confidence does not catch them. In panel C the three all-atom models put "
    "the sulfoxide oxygen 2.7–3.2 Å from where the crystal has it, with confidence scores of 90–96.")
P("We then asked crystallography to arbitrate. For 34 sites the electron-density maps were downloaded and the density was "
  "measured at the deposited position and at each predicted position. The deposited rotamer is supported in 31 of 34 sites; "
  "of the catastrophic predictions, 85 % sit where the reference is supported and the prediction is not, and none of them "
  "has any unexplained density at the predicted position. The models are not finding an alternative conformation that the "
  "depositor missed — they are simply wrong.", after=10)

H("6. Confidence, and whether more sampling helps")
fig("fig4_confidence", 13.2, "Figure 4 of the manuscript — confidence does not flag the error.",
    "Panel A: how the error rate varies with the model's own per-residue confidence, for modified atoms (solid) and for "
    "matched canonical atoms in the same proteins (dashed). Panel B: the same at high confidence only. Panel C: all samples "
    "at sites where the top-ranked one is wrong.",
    "In panel A the dashed lines fall as confidence rises — for ordinary atoms, high pLDDT means a correct side chain. The "
    "solid lines stay high: at pLDDT ≥ 90, a quarter to a half of modified-residue placements are still catastrophic, "
    "3.5–5 times the rate for matched canonical atoms. Panel C answers the obvious objection: with five seeds the correct "
    "rotamer does appear among the 25 samples more often (31 %, 20 % and 40 % of failed sites are rescued), but the model's "
    "own ranking does not pick it — the top-ranked sample of 25 is no better than the top-ranked of five.")

d.add_page_break()
H("7. Six controls that could have overturned this, and did not", 13, 0)
B_("Matched control. ", "The canonical comparison was tightened to the same atoms at the same depth (beyond Cγ) — the gap survives in all three all-atom models.")
B_("Electron density. ", "The deposited positions are density-supported; the predicted ones are not.")
B_("Crystal environment. ", "Lattice contacts explain part of the scatter for long lysine modifications, which is why the main claim is restricted to oxidation; they do not explain the model error.")
B_("Site quality. ", "Restricting to fully occupied, low-B, short-chain sites changes every number slightly and no verdict at all.")
B_("Sampling. ", "Five seeds, 25 samples per site — more sampling, same conclusion about the top-ranked answer.")
B_("Origin of the oxidation. ", "No protein in the set has evidence for its oxidation that is independent of the PDB entry, so part of it may be radiation-induced. This is stated openly: the benchmark measures the placement of atoms that are in the crystal, and the biological reading stops there.")

H("8. What is claimed, and what is not")
P("Claimed: on oxidised Cys/Met, three independent all-atom predictors place neighbouring ordinary atoms essentially "
  "perfectly and the added atoms wrongly, as clash-free rotamers the density does not support; their confidence does not "
  "separate the two; more sampling generates the right answer more often but their ranking does not select it; the same "
  "gap appears for methyl-lysine.")
P("Not claimed: that the gap holds for every PTM chemistry (the pre-set rule for that was not met, and this is reported as "
  "such); that one all-atom model is statistically better than another (the differences are not significant once clustered "
  "by protein); that the oxidations are biological rather than radiation-induced; and no recommendation to use atom-level "
  "confidence as a filter (its discrimination fell below the threshold fixed in advance).")
P("Two reproducibility findings sit in the Methods rather than in the title: RareFold's published prediction script places "
  "the modified residue at the wrong index — we ran the benchmark with the corrected code, which is the fairest condition "
  "for it — and the three all-atom models interpret one official chemical-component flag differently, so the same code "
  "produces a different atom set in each.", after=8)

H("9. Where it stands")
P("The preprint is posted on bioRxiv (27 November 2026, doi.org/10.64898/2026.11.26.769521). The data package — inputs, alignments, all predictions "
  "of all four models, per-site tables, scripts and the dated rules — is public at doi.org/10.5281/zenodo.24490115, and the "
  "analysis code at github.com/Kushimboev/rarefold-ptm-benchmark. The target journal is Proteins: Structure, Function, and "
  "Bioinformatics (Wiley; subscription route, no article-processing charge), with JCIM and JMGM as alternatives.")
P("What we would like from you: your reading of the manuscript and any corrections, confirmation of the journal, and three "
  "or four suggested reviewers for the cover letter.")
P("Files in this folder: 01/02 the manuscript, to read and to edit; 03/04 the Supporting Information (Tables S1–S19).", 9, grey=True)

out = f"{B}/paper/RareFold_PTM_overview.docx"
d.save(out); print("yozildi:", out, "| xatboshilar:", len(d.paragraphs))
