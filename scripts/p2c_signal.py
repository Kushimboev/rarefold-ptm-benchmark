#!/usr/bin/env python3
"""Bosqich B-4 — SIGNAL vs SHOVQIN hukmi (R5). Model kerak emas; tayyor TSV lardan hisoblanadi.

NEGA BU FAYL ALOHIDA: p2b_delta.py xom o'lchovni beradi, lekin uning xulosasi FILTRSIZ edi va
shu sababli CHALG'ITUVCHI — fosfo guruhida Δ 3.24 A ko'rinardi, aslida o'sha juftliklarda
backbone oynasining o'zi moslashmagan (PTR da bb medianasi 3.24 A!). Masalan PTR_9vfl_X_9 —
9 qoldiqli sintetik peptid, u butun oqsilning 187-qoldig'i bilan solishtirilgan: bir xil
UniProt sayt, butunlay boshqa strukturaviy kontekst. O'sha "signal" fosforillanishdan emas,
kontekstdan kelgan.

R5b (MAJBURIY FILTR, bu hisobdan oldin yozildi): har qanday juftlik tahlilida juftlik
FAQAT backbone oynasi mos kelganda (bb RMSD <= 0.5 A, shovqin polining p90 i ~0.56 A)
strukturaviy taqqoslanadigan deb hisoblanadi. Shovqin poli ham AYNAN SHU filtr bilan
qayta hisoblanadi, aks holda taqqoslash adolatsiz.

Chiqish: benchmark/signal_summary.txt
"""
import collections
import os

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
OUT  = f"{BASE}/benchmark"
GATE = 0.5
GRP = {"oksidlangan Cys/Met": {"CSO","CSD","CSS","OCS","CSX","CME","YCM","CAS","CAF","MHO"},
       "fosfo": {"SEP","TPO","PTR"},
       "metil/atsetil-Lys": {"MLY","M3L","MLZ","ALY"}}

def load(p):
    out = []
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        for l in f:
            r = dict(zip(h, l.rstrip("\n").split("\t")))
            if "status" in r and r["status"] != "OK": continue
            out.append(r)
    return out

def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None

def q(a, p):
    a = sorted(a); return a[int(len(a) * p)] if a else float("nan")

d = load(f"{OUT}/delta_exp.tsv")
n = load(f"{OUT}/noise_floor.tsv")

L = ["=== R5: 'model Δ ni sezdimi?' figurasi uchun SIGNAL BORMI? ===",
     f"Filtr (R5b): backbone oynasi bb RMSD <= {GATE} A — ikkala tomonda ham.",
     "Δ FAQAT kanonik ota atomlari bo'yicha (mod va WT da umumiy bo'lgan atomlar).", "",
     f"{'guruh':24} {'Δ juft':>7} {'Δ med':>7} {'Δ p75':>7} | {'pol juft':>9} {'pol med':>8} | {'nisbat':>7} {'Δ>pol':>6}",
     "-" * 92]
verdict = {}
for g, cs in list(GRP.items()) + [("HAMMASI", None)]:
    dv = [fl(r["d_window"]) for r in d if (cs is None or r["code"] in cs)
          and (fl(r["bb_window"]) or 9) <= GATE and fl(r["d_window"]) is not None]
    nv = [fl(r["sc_rmsd"]) for r in n if (cs is None or r["code"] in cs)
          and (fl(r["bb_rmsd"]) or 9) <= GATE and fl(r["sc_rmsd"]) is not None]
    if not dv or not nv: continue
    pm = q(nv, .5); rt = q(dv, .5) / pm if pm > 0 else float("nan")
    frac = 100 * sum(1 for x in dv if x > pm) / len(dv)
    verdict[g] = (len(dv), q(dv, .5), pm, rt)
    L.append(f"{g:24} {len(dv):7} {q(dv,.5):7.2f} {q(dv,.75):7.2f} | {len(nv):9} {pm:8.2f} | {rt:6.1f}x {frac:5.0f}%")

L += ["", "filtr nimani tashladi (juftlikning strukturaviy konteksti mos kelmagani uchun):"]
for g, cs in GRP.items():
    tot = [r for r in d if r["code"] in cs]
    kept = [r for r in tot if (fl(r["bb_window"]) or 9) <= GATE]
    L.append(f"  {g:24} {len(kept):5}/{len(tot):5} = {100*len(kept)/max(1,len(tot)):3.0f}% qoldi")

L += ["", f"{'kod':5} {'Δ juft':>7} {'Δ med':>7} | {'pol juft':>9} {'pol med':>8} | {'nisbat':>7}"]
bc = collections.defaultdict(list); bn = collections.defaultdict(list)
for r in d:
    if (fl(r["bb_window"]) or 9) <= GATE and fl(r["d_window"]) is not None:
        bc[r["code"]].append(fl(r["d_window"]))
for r in n:
    if (fl(r["bb_rmsd"]) or 9) <= GATE and fl(r["sc_rmsd"]) is not None:
        bn[r["code"]].append(fl(r["sc_rmsd"]))
for c in sorted(bc, key=lambda c: -len(bc[c])):
    if len(bc[c]) < 8 or len(bn.get(c, [])) < 5: continue
    pm = q(bn[c], .5); rt = q(bc[c], .5) / pm if pm > 0 else float("nan")
    L.append(f"{c:5} {len(bc[c]):7} {q(bc[c],.5):7.2f} | {len(bn[c]):9} {pm:8.2f} | {rt:6.1f}x"
             + ("  <-- signal" if rt >= 1.5 else ""))

ox = verdict.get("oksidlangan Cys/Met")
L += ["", "=== HUKM ===",
      "R5 chegarasi (o'lchovdan OLDIN yozilgan): nisbat < 1.5x => SIGNAL YO'Q.", ""]
if ox and ox[3] < 1.5:
    L += [f"ASOSIY ARM (oksidlangan Cys/Met): nisbat {ox[3]:.1f}x => SIGNAL YO'Q.",
          "",
          "Ya'ni WT -> oksidlangan o'tishda yon zanjirning UMUMIY (ota) atomlari kristallografik",
          "shovqindan KO'PROQ siljimaydi. Bu nosozlik emas — o'lchangan fizik haqiqat, va u o'zi",
          "nashrga arziydigan xulosa:",
          "",
          "  'PDB rezolyutsiyasida PTM o'z yon zanjirining umumiy atomlarini o'lchanadigan darajada",
          "   siljitmaydi; modifikatsiyaning strukturaviy izi QO'SHILGAN atomlarda, ota atomlarning",
          "   siljishida emas.'",
          "",
          "MAQOLAGA TA'SIRI (uchta, aniq):",
          "1. 'Model Δ ni sezdimi?' matched-pair figurasi ASOSIY figura BO'LA OLMAYDI. U yordamchi",
          "   nazoratga tushadi: 'eksperimental Δ shovqin polida, demak modelni bu Δ ni qaytargani",
          "   uchun maqtash ham, qaytarmagani uchun ayblash ham mumkin emas'. Bu halol va kerakli gap.",
          "2. Maqolaning o'qi butunlay R2c ga ko'chadi (joylashtirish aniqligi, uch mos yozuv chizig'i).",
          "   Oksidlangan Cys/Met shu uchun ENG YAXSHI arm bo'lib qoladi, chunki uning poli eng past",
          "   (0.27-0.36 A) => joylashtirish xatosi o'lchanadigan.",
          "3. 'canon vs mod' nazorati YANADA MUHIM bo'ldi: agar ota atomlar baribir bir joyda bo'lsa,",
          "   kanonik qoldiqni bashorat qilgan model ota atomlarda TO'G'RI chiqadi. Demak modelning",
          "   PTM ni 'bilishi'ni faqat QO'SHILGAN ATOMLAR (O, P, CH3) ko'rsatadi. Metrikani shunga",
          "   qarab ajratish kerak: (a) ota atomlar RMSD, (b) qo'shilgan atomlar RMSD — (b) hal qiluvchi.",
          ]
else:
    L += ["Asosiy armda signal bor — matched-pair figurasi o'z joyida qoladi."]
L += ["", "⚠ Fosfo guruhida filtrdan keyin faqat 45 juft qoldi (25%): o'sha juftliklarning ko'pi",
      "   peptid-kompleks vs butun oqsil edi. Filtrsiz ko'ringan 3.24 A 'signal' ARTEFAKT edi."]

open(f"{OUT}/signal_summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
print("SIGNAL_DONE")
