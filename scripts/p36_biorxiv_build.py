#!/usr/bin/env python3
"""bioRxiv uchun topshirish to'plami: qator raqamlarisiz maqola (Proteins versiyasi tegilmaydi) + supplement PDF +
formaga ko'chirish uchun metadata fayli. Ishlatish:
  python3 scripts/p36_biorxiv_build.py && NODE_PATH=~/.local/lib/node_docx/node_modules node paper/build_manuscript_v4_biorxiv.js
  soffice --headless --convert-to pdf --outdir paper/biorxiv paper/RareFold_PTM_manuscript_v4_biorxiv.docx"""
import os, re, docx
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); P = f"{B}/paper"; OUT = f"{P}/biorxiv"
os.makedirs(OUT, exist_ok=True)
js = open(f"{P}/build_manuscript_v4.js").read()
old = ", lineNumbers: { countBy: 1, restart: LineNumberRestartFormat.CONTINUOUS }"
assert js.count(old) == 1, "lineNumbers topilmadi"
js = js.replace(old, "").replace('"/RareFold_PTM_manuscript_v4.docx"', '"/RareFold_PTM_manuscript_v4_biorxiv.docx"')
open(f"{P}/build_manuscript_v4_biorxiv.js", "w").write(js)

d = docx.Document(f"{P}/RareFold_PTM_manuscript_v4.docx"); t = [p.text.strip() for p in d.paragraphs]
def after(h, n=1):
    i = t.index(h); return "\n".join(x for x in t[i + 1:i + 1 + n] if x)
abstract = t[t.index("Abstract") + 1]
title = t[0]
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
  Manuscript (asosiy fayl)  -> BIORXIV_1_manuscript.pdf      (figuralar ichida, qator raqamlarisiz, {len(d.paragraphs)} xatboshi / 17 bet)
  Supplementary Material    -> BIORXIV_2_supplementary.pdf   (Tables S1-S19, 14 bet, landshaft)
  Cover letter YUKLANMAYDI  (u jurnal uchun, bioRxiv so'ramaydi)
"""
open(f"{OUT}/BIORXIV_METADATA.txt", "w").write(meta)
print("build_manuscript_v4_biorxiv.js va BIORXIV_METADATA.txt tayyor")
