#!/usr/bin/env python3
"""R38 (REJA §5, O'LCHOVDAN OLDIN, 2026-11-25, commit 4c51184; faqat tavsifiy): oksidlanish saytlarining UniProt annotatsiyasi.
Aynan shu UniProt pozitsiyasida "Modified residue" (sulfenic/sulfinic/sulfonic acid, methionine sulfoxide) va dalil kodlari.
PDB/avtomatik bo'lmagan dalil (ECO:0007829 va ECO:0007744 dan boshqa) bor oqsillar soni k/n. -> benchmark/r38_ox_origin.tsv"""
import os, sys, csv, json, time, urllib.request
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); sys.path.insert(0, f"{BASE}/scripts"); os.environ["RFPTM_MAIN"] = "s5"
import main_sel as MS
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
S = sorted({r["site"] for m in ("rarefold", "boltz", "chai", "af3") for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"})
AUTO = {"ECO:0007829", "ECO:0007744"}
def get(u):
    for k in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "rfptm-benchmark/1.0"}), timeout=60).read()
        except Exception as e: time.sleep(3 * (k + 1)); err = e
    raise err
cache = {}; rows = []
for s in S:
    a = ann[s]; acc = a["acc"]; pos = a["unp_pos"]
    if acc not in cache: cache[acc] = json.loads(get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
    j = cache[acc]; hit = []
    for f in j.get("features", []):
        if f.get("type") != "Modified residue": continue
        st, en = f["location"]["start"].get("value"), f["location"]["end"].get("value")
        if pos and str(st) == str(pos) and str(en) == str(pos):
            ev = sorted({e.get("evidenceCode", "") for e in f.get("evidences", [])})
            hit.append((f.get("description", ""), ev))
    ox = [(d, ev) for d, ev in hit if any(w in d.lower() for w in ("sulfen", "sulfin", "sulfon", "sulfoxide", "cysteine sulf"))]
    indep = any(set(ev) - AUTO for _, ev in ox)
    rows.append(dict(site=s, acc=acc, pos=pos, reviewed=j.get("entryType", ""), ann="; ".join(f"{d} [{','.join(ev)}]" for d, ev in ox) or "-",
                     label="independent" if indep else ("PDB/automatic only" if ox else "none")))
with open(f"{BASE}/benchmark/r38_ox_origin.tsv", "w") as o:
    o.write("site\tuniprot\tunp_pos\tentry_type\toxidation_annotation\tlabel\n")
    for x in rows: o.write(f"{x['site']}\t{x['acc']}\t{x['pos']}\t{x['reviewed']}\t{x['ann']}\t{x['label']}\n")
by = {}
for x in rows: by.setdefault(x["acc"], set()).add(x["label"])
k = sum("independent" in v for v in by.values()); n = len(by)
print(f"R38: {len(rows)} sayt, {n} UniProt. Mustaqil dalilli oqsillar {k}/{n}; faqat PDB/avtomatik {sum(v == {'PDB/automatic only'} for v in by.values())}; "
      f"annotatsiyasiz {sum(v == {'none'} for v in by.values())}")
for x in rows:
    if x["label"] != "none": print("  ", x["site"], x["acc"], x["pos"], x["ann"][:120])
