#!/usr/bin/env python3
"""R33 (2026-11-25, post hoc, TAVSIFIY) — rejadagi sayt filtrlari qo'llanmaganini tekshirish va sezgirlik tahlili.

TOPILDI (tashqi taqriz 19 "800 vs 1060" ziddiyatini ko'rsatgani sabab to'liq tekshiruv): REJA §3 (2026-11-21)
dagi uchta sayt filtri — okkupantlik 1.0, qoldiq B-faktori < 2 × struktura medianasi, zanjir <= 800 qoldiq —
`p2e_holdout_select.py` da (11-22 da to'plam qayta qurilganda) AMALGA OSHIRILMAGAN. Qo'llangan filtrlar:
X-ray, <= 2.0 Å, relize >= 2025-07-01, tier-3 toza, UniProt sayt bo'yicha bitta vakil, kutilgan modifikatsiya tasdig'i.
Alternativ konformerli qoldiqlarda tahlil A konformerini oladi (`p5_analyse.py`), faqat B da bo'lganlar chiqadi.

Bu skript: (1) har 176 sayt uchun og'ir atomlar bo'yicha okkupantlik, altloc, B nisbati, zanjir uzunligini yozadi;
(2) asosiy jadval (oksidlanish, R18 darvozasi + R17c) ni qat'iy filtrlangan to'plamda qayta hisoblaydi.
Hech qanday asosiy raqam o'zgarmaydi; natija Supplement (Table S13) va Methods §2.5 dagi og'ish izohiga kiradi.
Chiqish: dataset/site_qc.tsv, benchmark/r33_filter_sensitivity.tsv, paper/supplement/S13_filter_sensitivity.tsv
"""
import csv, gzip, statistics, collections, sys, os
import numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
sys.path.insert(0, f"{BASE}/scripts"); import main_sel as MS
CIF = os.environ.get("RFPTM_CIF", "/home/md/rarefold_db/cif")
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
man = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/benchmark/manifest2.tsv"), delimiter="\t")}
tv = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/benchmark/target_verify.tsv"), delimiter="\t")}
sites = [s for s, r in man.items() if r["status"] == "OK" and tv.get(s, {}).get("ok") == "1"]

_cache = {}
def atoms(pdb):
    if pdb in _cache: return _cache[pdb]
    lines = gzip.open(f"{CIF}/{pdb}.cif.gz", "rt", errors="replace").read().split("\n")
    i, hdr, rows = 0, [], []
    while i < len(lines):
        if lines[i].startswith("_atom_site."):
            while lines[i].startswith("_atom_site."): hdr.append(lines[i].strip()); i += 1
            while i < len(lines) and lines[i].startswith(("ATOM", "HETATM")): rows.append(lines[i].split()); i += 1
            break
        i += 1
    ix = {h: k for k, h in enumerate(hdr)}
    heavy = [r for r in rows if r[ix["_atom_site.type_symbol"]] not in ("H", "D")]
    _cache.clear(); _cache[pdb] = (ix, heavy); return _cache[pdb]

qc = {}
for s in sorted(sites, key=lambda s: man[s]["pdb"]):
    a = man[s]; ix, rows = atoms(a["pdb"]); g = lambda x, k: x[ix[k]]
    medB = statistics.median(float(g(x, "_atom_site.B_iso_or_equiv")) for x in rows)
    res = [x for x in rows if g(x, "_atom_site.auth_asym_id") == a["chain"] and g(x, "_atom_site.label_seq_id") == a["res_num"]
           and g(x, "_atom_site.label_comp_id") == a["code"]]
    alts = sorted({g(x, "_atom_site.label_alt_id") for x in res} - {".", "?"})
    use = [x for x in res if g(x, "_atom_site.label_alt_id") in (".", "?", "A")]
    if not use:
        qc[s] = dict(occ_min="", altloc=",".join(alts), b_ratio="", chain_len=int(a["n"]), note="modification only in alternate conformer B"); continue
    occ = min(float(g(x, "_atom_site.occupancy")) for x in use)
    br = statistics.mean(float(g(x, "_atom_site.B_iso_or_equiv")) for x in use) / medB
    qc[s] = dict(occ_min=round(occ, 3), altloc=",".join(alts), b_ratio=round(br, 2), chain_len=int(a["n"]), note="")
with open(f"{BASE}/dataset/site_qc.tsv", "w") as f:
    f.write("site\tcode\toccupancy_min_heavy\taltloc\tB_ratio_to_structure_median\tchain_length\tnote\n")
    for s in sorted(qc): q = qc[s]; f.write(f"{s}\t{man[s]['code']}\t{q['occ_min']}\t{q['altloc']}\t{q['b_ratio']}\t{q['chain_len']}\t{q['note']}\n")

def strict(s):
    q = qc[s]; return q["occ_min"] == 1.0 and q["b_ratio"] != "" and q["b_ratio"] < 2 and q["chain_len"] <= 800
allq = list(qc.values())
print(f"176 sayt: okkupantlik < 1 (og'ir atomlar, A konformer) {sum(1 for q in allq if q['occ_min'] != '' and q['occ_min'] < 1)} · "
      f"B >= 2x {sum(1 for q in allq if q['b_ratio'] != '' and q['b_ratio'] >= 2)} · zanjir > 800 {sum(1 for q in allq if q['chain_len'] > 800)} · "
      f"faqat B konformer {sum(1 for q in allq if q['note'])} · eng uzun zanjir {max(q['chain_len'] for q in allq)}")

NAME = {"rarefold": "RareFold", "boltz": "Boltz-2", "chai": "Chai-1", "af3": "AlphaFold 3"}
_ox = [r for r in csv.DictReader(open(f"{BASE}/benchmark/results_boltz_s5.tsv"), delimiter="\t") if r["status"] == "OK" and r["code"] in ("CSO", "CSD", "OCS", "MHO")]
GUESS, ORACLE = (float(np.median([float(r[k]) for r in _ox])) for k in ("modal_added", "oracle_added"))   # v7: avval 4.165, 0.406 qattiq yozilgan edi
L = [["Model", "Set", "Sites (proteins)", "Added atoms, median (Å)", "Catastrophic (> 2 Å)", "Neighbouring canonical (Å)", "R6 verdict", "PTM-specific gap (R22a/R27a)"]]
out = ["model\tset\tn\tuniprot\tadded\tcat\tneigh"]
for m in ("rarefold", "boltz", "chai", "af3"):
    R = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    nb = {r["site"]: float(r["neighbor_sc_rmsd_median"]) for r in csv.DictReader(open(f"{BASE}/benchmark/neighbors_{m}{MS.SUF}.tsv"), delimiter="\t") if r["chem"] == "oxidation"}
    for lab, rs in (("all sites (main analysis)", R), ("occupancy 1.0, B < 2 × median, chain ≤ 800", [r for r in R if strict(r["site"])])):
        v = np.array([float(r["rmsd_added"]) for r in rs]); up = {ann[r["site"]]["acc"] for r in rs}
        nv = [nb[r["site"]] for r in rs if r["site"] in nb]
        med, cat, nmed = float(np.median(v)), 100 * float(np.mean(v > 2)), float(np.median(nv))
        verdict = "between guess and oracle" if ORACLE < med < GUESS else ("≤ oracle" if med <= ORACLE else "≥ guess")
        gap = "—" if m == "rarefold" else ("yes" if nmed <= 0.50 and med > 2 * ORACLE else "no")
        L.append([NAME[m], lab, f"{len(v)} ({len(up)})", f"{med:.2f}", f"{cat:.0f} %", f"{nmed:.2f}", verdict, gap])
        out.append(f"{m}\t{lab}\t{len(v)}\t{len(up)}\t{med:.3f}\t{cat:.1f}\t{nmed:.3f}")
        print(f"{m:8} {lab:45} n={len(v):2d} ({len(up)})  median {med:.2f}  cat {cat:.0f} %  neigh {nmed:.2f}  {verdict}  gap {gap}")
open(f"{BASE}/benchmark/r33_filter_sensitivity.tsv", "w").write("\n".join(out) + "\n")
open(f"{BASE}/paper/supplement/S13_filter_sensitivity.tsv", "w").write("\n".join("\t".join(r) for r in L) + "\n")
