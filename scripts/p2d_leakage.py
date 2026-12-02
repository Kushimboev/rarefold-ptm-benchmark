#!/usr/bin/env python3
"""Bosqich B-6 — DATA LEAKAGE tekshiruvi (sana cutoff'i yetarli emas).

Savol: "2025-07-01 dan keyin relize bo'lgan" degani oqsil modelga yangi degani EMAS —
o'sha oqsilning eski strukturasi o'qitish to'plamida bo'lishi mumkin (95-100% bir xil).

Bu skript MMseqs2 dan KUCHLIROQ va ANIQROQ tekshiruv qiladi: SIFTS orqali har saytning
UniProt accession'ini olib, o'sha accession'ga bog'langan BARCHA PDB yozuvlarini topadi va
ularning relize sanasini PDBe dan so'raydi. Agar cutoff'dan OLDIN relize bo'lgan yozuv bo'lsa,
bu 40% identlik emas — AYNAN O'SHA OQSIL, ya'ni eng yomon holatdagi leakage.

Natija uchta guruh:
  seen_exact   — o'sha UniProt oqsilning cutoff'dan oldingi PDB yozuvi BOR (eng yomon)
  seen_family  — yo'q, lekin SIFTS da boshqa yaqin yozuv bor (hozircha ishlatilmaydi)
  novel        — o'sha oqsilning cutoff'dan oldin PDB yozuvi YO'Q (toza)

Chiqish: benchmark/leakage.tsv, benchmark/leakage_summary.txt
"""
import os, gzip, json, collections, urllib.request, time

BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
SIFTS = os.environ.get("RFPTM_SIFTS", "/home/md/rarefold_db/sifts/uniprot_segments_observed.tsv.gz")
CUTOFF = 20250701
UA = "RareFoldPTM-benchmark/0.1"

# 1) nishon saytlarning accession'lari
sites = {}
with open(f"{BASE}/dataset/pairs_verified.tsv") as f:
    h = f.readline().rstrip("\n").split("\t")
    for l in f:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        sid = f"{r['code']}_{r['mod_pdb']}_{r['mod_chain']}_{r['mod_res']}"
        sites[sid] = (r["acc"], r["mod_pdb"], r["code"], int(r["mod_release"]))
accs = sorted({v[0] for v in sites.values()})
print(f"sayt {len(sites)} · unikal UniProt accession {len(accs)}", flush=True)

# 2) SIFTS: accession -> barcha PDB yozuvlari
acc2pdb = collections.defaultdict(set)
want = set(accs)
with gzip.open(SIFTS, "rt", errors="replace") as fh:
    fh.readline()
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < 3: continue
        pdb, acc = p[0].lower(), p[2]
        if acc in want: acc2pdb[acc].add(pdb)
tot = sum(len(v) for v in acc2pdb.values())
print(f"SIFTS: {len(acc2pdb)} accession uchun {tot} PDB yozuvi", flush=True)

# 3) relize sanalari (PDBe batch)
allp = sorted({p for v in acc2pdb.values() for p in v})
print(f"sana so'raladigan yozuv: {len(allp)}", flush=True)
rel = {}
API = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/"
B = 200
for i in range(0, len(allp), B):
    chunk = allp[i:i+B]
    for attempt in range(4):
        try:
            req = urllib.request.Request(API, data=",".join(chunk).encode(),
                                         headers={"User-Agent": UA,
                                                  "Content-Type": "application/x-www-form-urlencoded"})
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.loads(r.read().decode())
            for k, v in d.items():
                try:
                    dd = v[0].get("release_date")
                    if dd: rel[k.lower()] = int(str(dd)[:8])
                except Exception: pass
            break
        except Exception as e:
            time.sleep(5 * (attempt + 1))
    if (i // B) % 5 == 0: print(f"  {i+len(chunk)}/{len(allp)} · sana topilgan {len(rel)}", flush=True)

# 4) hukm
rows = []
for sid, (acc, mpdb, code, mrel) in sorted(sites.items()):
    others = {p for p in acc2pdb.get(acc, set()) if p != mpdb}
    pre = sorted(p for p in others if rel.get(p, 99999999) < CUTOFF)
    rows.append(dict(site=sid, code=code, acc=acc, mod_pdb=mpdb, mod_release=mrel,
                     n_other=len(others), n_pre_cutoff=len(pre),
                     verdict=("seen_exact" if pre else "novel"),
                     examples=",".join(pre[:4])))
with open(f"{BASE}/benchmark/leakage.tsv", "w") as o:
    cols = "site code acc mod_pdb mod_release n_other n_pre_cutoff verdict examples".split()
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")

cnt = collections.Counter(r["verdict"] for r in rows)
GRP = {"oksidlangan Cys/Met": {"CSO","CSD","CSS","OCS","CSX","CME","YCM","CAS","CAF","MHO"},
       "fosfo": {"SEP","TPO","PTR"}, "metil/atsetil-Lys": {"MLY","M3L","MLZ","ALY"}}
L = ["=== DATA LEAKAGE: sana cutoff'i yetarlimi? ===",
     f"nishon sayt: {len(rows)} · unikal UniProt: {len(accs)}",
     f"SIFTS orqali tekshirilgan PDB yozuvi: {len(allp)} · relize sanasi topilgan: {len(rel)}", "",
     "Hukm: 'seen_exact' = o'SHA OQSILNING cutoff'dan oldingi PDB yozuvi BOR",
     "      (bu 40% identlik emas — aynan o'sha oqsil, eng yomon holat).", "",
     f"  seen_exact : {cnt.get('seen_exact',0)} ({100*cnt.get('seen_exact',0)/max(1,len(rows)):.0f}%)",
     f"  novel      : {cnt.get('novel',0)} ({100*cnt.get('novel',0)/max(1,len(rows)):.0f}%)", "",
     "guruh\tsayt\tseen_exact\tnovel"]
for g, cs in GRP.items():
    sub = [r for r in rows if r["code"] in cs]
    if not sub: continue
    se = sum(1 for r in sub if r["verdict"] == "seen_exact")
    L.append(f"{g}\t{len(sub)}\t{se}\t{len(sub)-se}")
L += ["", "kod\tsayt\tseen_exact\tnovel"]
bc = collections.defaultdict(list)
for r in rows: bc[r["code"]].append(r)
for c, rs in sorted(bc.items(), key=lambda x: -len(x[1])):
    se = sum(1 for r in rs if r["verdict"] == "seen_exact")
    L.append(f"{c}\t{len(rs)}\t{se}\t{len(rs)-se}")
open(f"{BASE}/benchmark/leakage_summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L), flush=True)
print("LEAKAGE_DONE", flush=True)
