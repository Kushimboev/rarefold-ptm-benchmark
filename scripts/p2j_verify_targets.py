#!/usr/bin/env python3
"""Bosqich B-12 — nishon qoldiqni MAJBURIY tekshirish (p0c_verify ning to'liq hold-out varianti).

NEGA (2026-11-22, run paytida topildi): to'liq hold-out ga kengaytirishda (p2e -> p2i) dastlabki
quvurdagi qoldiq-nomi tekshiruvi (p0c_verify) TUSHIB QOLGAN edi. Natijada 202 saytdan 14 tasida
model kirishidagi nishon pozitsiyasida kutilgan modifikatsiya kodi YO'Q edi:
  - raqamlash siljigan (auth vs label): masalan 9rag C dagi 6 ta SEP o'rnida LYS/SER/ILE/ASP/GLU;
  - entity ketma-ketligi ota-qoldiqni ko'rsatadi (atomlar CSO, poly_seq CYS);
  - zanjirlar o'rtasida kodlar almashgan (9ih9).
Bir NCAA li zanjirda bu XATO BERMAYDI — "mod" bashorati jim ravishda kanonik yoki butunlay boshqa
qoldiq bo'lib qoladi. Shuning uchun bu tekshiruv tahlildan OLDIN majburiy.

Qoida: model fasta'sida nishon kodi '-CODE-' bo'lib kamida bir marta uchrashi va standart
qoldiq nomi NCAA sifatida yozilmagan bo'lishi shart. O'tmaganlar tahlildan chiqariladi.
Chiqish: benchmark/target_verify.tsv (site, ok, sabab)
"""
import os, re
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
STD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
rows = []
for s in sorted(os.listdir(f"{BASE}/benchmark/sites2")):
    seq = open(f"{BASE}/benchmark/sites2/{s}/{s}.fasta").read().split("\n", 1)[1].replace("\n", "")
    toks = re.findall(r'-([A-Z0-9]{3})-', seq)
    code = s.split("_")[0]
    std = [t for t in toks if t in STD]
    if std: rows.append((s, 0, f"standart qoldiq NCAA sifatida: {','.join(std)} (raqamlash/entity mos emas)"))
    elif code not in toks: rows.append((s, 0, f"nishon kodi {code} ketma-ketlikda yo'q: {toks}"))
    elif "X" in seq.replace("-", ""): rows.append((s, 0, "alifbodan tashqari qoldiq (X)"))
    else: rows.append((s, 1, ""))
with open(f"{BASE}/benchmark/target_verify.tsv", "w") as o:
    o.write("site\tok\treason\n")
    for r in rows: o.write(f"{r[0]}\t{r[1]}\t{r[2]}\n")
ok = sum(r[1] for r in rows)
print(f"sayt {len(rows)} · o'tdi {ok} · chiqarildi {len(rows)-ok}")
for r in rows:
    if not r[1]: print(f"  {r[0]:22} {r[2]}")
