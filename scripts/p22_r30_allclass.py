#!/usr/bin/env python3
"""R30 (REJA §5, o'lchovdan OLDIN 2026-11-23): 4 model × barcha kimyoviy sinflar, asosiy rejim (R29: 5 namuna, o'z ranjiri).
R30a: n >= 10 R18-gated sayti bor har oksidlanishdan boshqa sinf: uchala all-atom modelda qo'shni kanonik <= 0.50 Å va
      median RMSD_added > 2 × oracle_added (sinfniki) ⇒ "PTM-spetsifik bo'shliq". >= 2 shunday sinf va hech bir sinfda uchala model
      <= 2 × oracle bo'lmasa ⇒ "bo'shliq PTM kimyolari bo'ylab umumiy". R30b: R26 (AUROC) va R28 (to'qnashuv) — sinf bo'yicha va birga.
Kirish: results_<tag>.tsv (main_sel), neighbors_<m>.tsv, r26_points_<m>.tsv, r28_clash.tsv (p6b/p14/p16 asosiy rejimda yurgizilgan bo'lsin).
Chiqish: benchmark/r30_allclass.tsv + ekranga hukm."""
import csv, os, sys, collections, numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
sys.path.insert(0, f"{BASE}/scripts"); os.environ.setdefault("RFPTM_MAIN", "s5"); import main_sel as MS
M = ["rarefold", "boltz", "chai", "af3"]; AA = ["boltz", "chai", "af3"]
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
def fl(x):
    try: return float(x)
    except: return np.nan
rows, verdict = [], {}
cls_all = set()
for m in M:
    R = [r for r in MS.results_rows(m) if MS.main_ok(r)]
    nb = {r["site"]: fl(r["neighbor_sc_rmsd_median"]) for r in csv.DictReader(open(f"{BM}/neighbors_{m}{MS.SUF}.tsv"), delimiter="\t")}
    for c in sorted({r["chem"] for r in R}):
        rs = [r for r in R if r["chem"] == c]; cls_all.add(c)
        v = np.array([fl(r["rmsd_added"]) for r in rs]); orc = np.nanmedian([fl(r["oracle_added"]) for r in rs])
        nbv = [nb[r["site"]] for r in rs if r["site"] in nb]
        row = dict(model=m, cls=c, n=len(rs), uniprot=len({ann[r['site']]['acc'] for r in rs}), added=np.median(v), oracle=orc,
                   floor=np.nanmedian([fl(r["floor_added"]) for r in rs]), modal=np.nanmedian([fl(r["modal_added"]) for r in rs]),
                   S=np.nanmedian([fl(r["skill"]) for r in rs]), cat=100 * np.mean(v > 2), neigh=np.median(nbv) if nbv else np.nan,
                   parent=np.nanmedian([fl(r["rmsd_canon_parent"]) for r in rs]))
        bu, nu = collections.defaultdict(list), collections.defaultdict(list)
        for r in rs:
            bu[ann[r["site"]]["acc"]].append(fl(r["rmsd_added"]))
            if r["site"] in nb: nu[ann[r["site"]]["acc"]].append(nb[r["site"]])
        row["added_u"] = np.median([np.median(v) for v in bu.values()])
        row["neigh_u"] = np.median([np.median(v) for v in nu.values()]) if nu else np.nan
        rows.append(row)
print(f"{'model':9} {'sinf':11} {'n':>3} {'UniProt':>7} {'qo`shni(U)':>10} {'ota':>5} {'added':>6} {'added(U)':>8} {'2×orc':>6} {'S':>5} {'>2Å':>4}")
for r in rows: print(f"{r['model']:9} {r['cls']:11} {r['n']:3} {r['uniprot']:7} {r['neigh_u']:10.2f} {r['parent']:5.2f} {r['added']:6.2f} {r['added_u']:8.2f} {2*r['oracle']:6.2f} {r['S']:5.2f} {r['cat']:4.0f}%")
gap, solved = [], []
for c in sorted(cls_all - {"oxidation"}):
    rr = {r["model"]: r for r in rows if r["cls"] == c}
    if not all(m in rr and rr[m]["n"] >= 10 for m in AA): print(f"R30a {c}: n < 10 kamida bitta all-atom modelda — baholanmaydi"); continue
    # R30a qo'shimchasi: >= 5 UniProt; median UniProt-darajasida (har oqsil ichida median, keyin oqsillar bo'yicha)
    if not all(rr[m]["uniprot"] >= 5 for m in AA): print(f"R30a {c}: UniProt < 5 kamida bitta all-atom modelda — baholanmaydi"); continue
    g = all(rr[m]["neigh_u"] <= 0.50 and rr[m]["added_u"] > 2 * rr[m]["oracle"] for m in AA)
    s = all(rr[m]["added_u"] <= 2 * rr[m]["oracle"] for m in AA)
    print(f"R30a {c}: " + ("PTM-SPETSIFIK BO'SHLIQ (uchala model)" if g else "uchala model 2×oracle ichida" if s else "aralash — tavsifiy"))
    (gap if g else solved if s else []).append(c)
print("R30a HUKM:", "BO'SHLIQ PTM KIMYOLARI BO'YLAB UMUMIY" if len(gap) >= 2 and not solved else f"umumiylik da'vosi qilinmaydi (bo'shliqli sinflar: {gap}; hal qilingan: {solved})")
# R30b: pLDDT >= 90 da halokatli ulush, sinf bo'yicha va birga (PTM vs kanonik)
for m in M:
    P = list(csv.DictReader(open(f"{BM}/r26_points_{m}{MS.SUF}.tsv"), delimiter="\t"))
    for c in ["ALL"] + sorted(cls_all):
        f = lambda k: [int(x["catastrophic"]) for x in P if x["kind"] == k and float(x["plddt"]) >= 90 and (c == "ALL" or x["chem"] == c)]
        a, b = f("ptm"), f("canonical")
        if len(a) >= 5: print(f"R30b {m:8} {c:11} pLDDT>=90: PTM {100*np.mean(a):4.0f}% (n={len(a)}) vs kanonik {100*np.mean(b):4.1f}% (n={len(b)})")
with open(f"{BM}/r30_allclass{MS.SUF}.tsv", "w") as o:
    k = list(rows[0]); o.write("\t".join(k) + "\n")
    for r in rows: o.write("\t".join(f"{r[x]:.3f}" if isinstance(r[x], float) else str(r[x]) for x in k) + "\n")
