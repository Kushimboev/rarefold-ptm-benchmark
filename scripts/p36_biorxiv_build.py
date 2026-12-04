#!/usr/bin/env python3
"""bioRxiv uchun topshirish to'plami: qator raqamlarisiz maqola (Proteins versiyasi tegilmaydi) + supplement PDF +
formaga ko'chirish uchun metadata fayli. Ishlatish:
  python3 scripts/p36_biorxiv_build.py && NODE_PATH=~/.local/lib/node_docx/node_modules node paper/build_manuscript_v4_biorxiv.js
  soffice --headless --convert-to pdf --outdir paper/biorxiv paper/RareFold_PTM_manuscript_v4_biorxiv.docx"""
import os, re, docx
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); P = f"{B}/paper"
MS = os.environ.get("RFPTM_MS", "v4")                     # v4 = bioRxiv v1 (2026-11-26); v7 = bioRxiv v2 (2026-12-03)
OUT = f"{P}/biorxiv" if MS == "v4" else f"{P}/biorxiv_{ {'v7': 'v2'}.get(MS, MS) }"
os.makedirs(OUT, exist_ok=True)
js = open(f"{P}/build_manuscript_{MS}.js").read()
old = ", lineNumbers: { countBy: 1, restart: LineNumberRestartFormat.CONTINUOUS }"
assert js.count(old) == 1, "lineNumbers topilmadi"
js = js.replace(old, "").replace(f'"/RareFold_PTM_manuscript_{MS}.docx"', f'"/RareFold_PTM_manuscript_{MS}_biorxiv.docx"')
assert f"_{MS}_biorxiv.docx" in js
open(f"{P}/build_manuscript_{MS}_biorxiv.js", "w").write(js)

d = docx.Document(f"{P}/RareFold_PTM_manuscript_{MS}.docx"); t = [p.text.strip() for p in d.paragraphs]
def after(h, n=1):
    i = t.index(h); return "\n".join(x for x in t[i + 1:i + 1 + n] if x)
abstract = t[t.index("Abstract") + 1]
title = t[0]
import subprocess
def pages(f):
    try: return re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", f], capture_output=True, text=True).stdout).group(1)
    except Exception: return "?"
if MS == "v4":
    FILES = [f"BIORXIV_1_manuscript.pdf      (figuralar ichida, qator raqamlarisiz, {len(d.paragraphs)} xatboshi / 17 bet)",
             "BIORXIV_2_supplementary.pdf   (Tables S1-S19, 14 bet, landshaft)"]
    REVISION = ""
else:
    FILES = [f"BIORXIV_1_manuscript_v2.pdf      (figuralar ichida, qator raqamlarisiz, {pages(f'{OUT}/BIORXIV_1_manuscript_v2.pdf')} bet)",
             f"BIORXIV_2_supplementary_v2.pdf   (Tables S1-S27, Figure S1, {pages(f'{OUT}/BIORXIV_2_supplementary_v2.pdf')} bet)"]
    REVISION = """
[15] BU — REVIZIYA (bioRxiv v2), YANGI TOPSHIRISH EMAS
  bioRxiv hisobida: BIORXIV/2026/769521 -> "Submit a revision". DOI o'zgarmaydi (10.64898/2026.11.26.769521), v2 qo'shiladi.
  Yuklashdan OLDIN: Zenodo v2 publish qilingan bo'lishi kerak (Data Availability "version 2 accompanies this article" deydi).

[16] REVISION SUMMARY (formadagi "summary of changes" maydoniga, inglizcha)
Version 2 adds an independent replication and corrects errors found after version 1.
(1) Independent replication on a set specified before any prediction (61 sites from PDB entries released 2024-01-02 to 2025-06-30;
Boltz-2, Chai-1 and AlphaFold 3): the PTM-specific excess over matched canonical atoms replicated in all three models and the size of the
error in Boltz-2 and Chai-1, but not in AlphaFold 3 (partial replication by the pre-set rule; new Section 2.6, Section 3.5, Table 3, Tables S24-S27).
(2) Corrected inputs and gates: the unmodified-parent inputs of the all-atom models were corrected and 86 predictions repeated; the
backbone gate is computed on the scored prediction.
(3) Corrected census and ruler: the census matched annotations by the label rather than the author chain identifier, which admitted three
sites modified before the cut-off (now excluded; 173 sites analysed); solvent accessibility and the pre-cut-off rotamer library are matched by
author chain (model-free guess 2.52 A). RareFold now lies beyond the model-free guess; the other verdicts are unchanged.
(4) Post hoc analyses, marked as such: leakage against each model's own training cut-off, alternate conformers, confidence by class,
contact types, covalent geometry of pyridoxal-lysine. Supporting Information now has Tables S1-S27 and Figure S1; data package version 2 at Zenodo (10.5281/zenodo.24820531).
"""
meta = f"""bioRxiv TOPSHIRISH — KO'CHIRIB QO'YISH UCHUN MAYDONLAR
=========================================================
(Har maydonni formadagi tegishli joyga ko'chiring. Kutilmagan savol chiqsa — qayd etib boring.)

[1] SUBMISSION TYPE
New Results

[2] SUBJECT CATEGORY
Bioinformatics

[3] TITLE
{title}

[4] ABSTRACT ({len(abstract.split())} so'z — formadagi chegara odatda kattaroq, qisqartirish shart emas)
{abstract}

[5] AUTHORS (tartibi shu; 1-chi — corresponding va submitting author)
1) Shavkatjon Qoshimboyev | qushimboyevshavkatjon@gmail.com | ORCID 0009-0002-0291-6912 | CORRESPONDING
   Affiliation 1: Institute for Advanced Studies, New Uzbekistan University, Tashkent 100000, Uzbekistan
   Affiliation 2: Centre for Advanced Technologies, Universitet 7, 100174 Tashkent, Uzbekistan
2) Jamoliddin Razzokov | jrazzokov@gmail.com | ORCID 0000-0002-3098-0797
   Affiliation 3: Institute of Fundamental and Applied Research, National Research University TIIAME, Tashkent 100000, Uzbekistan
   Affiliation 4: Department of Natural Sciences, Karshi State Technical University, Mustaqillik Avenue Street 225, Kashkadarya 180100, Uzbekistan
   Affiliation 5: Department of Biotechnology, Tashkent State Technical University, Universitet 2, Tashkent 100095, Uzbekistan

[6] LICENSE
CC BY 4.0 (CC-BY)

[7] COMPETING / CONFLICT OF INTEREST
{after("Conflicts of Interest")}

[8] FUNDING
{after("Funding")}

[9] ACKNOWLEDGMENTS (so'ralsa)
{after("Acknowledgments")}

[10] AUTHOR CONTRIBUTIONS (so'ralsa)
{after("Author Contributions")}

[11] DATA AVAILABILITY (so'ralsa)
{after("Data Availability Statement")}

[12] CLINICAL TRIAL / ETHICS / ANIMAL-HUMAN SUBJECTS
Yo'q — hisoblash ishi, odam yoki hayvon ishtirok etmagan, klinik sinov emas.

[13] JURNALGA TOPSHIRILGANMI?
Hali yo'q. Rejalashtirilgan jurnal: Proteins: Structure, Function, and Bioinformatics (Wiley).
bioRxiv "transfer to journal" (B2J) taklif qilsa — RAD ETING, jurnalga o'zimiz topshiramiz.

[14] YUKLANADIGAN FAYLLAR
  Manuscript (asosiy fayl)  -> {FILES[0]}
  Supplementary Material    -> {FILES[1]}
  Cover letter YUKLANMAYDI  (u jurnal uchun, bioRxiv so'ramaydi)
{REVISION}"""
open(f"{OUT}/BIORXIV_METADATA.txt", "w").write(meta)
print(f"build_manuscript_{MS}_biorxiv.js va {OUT}/BIORXIV_METADATA.txt tayyor")
