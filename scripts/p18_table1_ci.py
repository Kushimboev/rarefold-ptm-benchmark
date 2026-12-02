#!/usr/bin/env python3
"""1-jadval uchun 95 % CI: UniProt bo'yicha klaster-bootstrap (10 000), oksidlanish, R18 dan o'tgan saytlar.
Median RMSD_added, halokatli ulush, median qo'shni kanonik. Chiqish: benchmark/table1_ci.tsv"""
import csv, collections, numpy as np
import os
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM")
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
rng = np.random.default_rng(42)
def ci(cl, f, n=10000):
    keys = list(cl); v = []
    for _ in range(n):
        smp = [x for k in rng.choice(keys, len(keys)) for x in cl[k]]
        v.append(f(smp))
    return np.percentile(v, [2.5, 97.5])
import sys; sys.path.insert(0, f"{BASE}/scripts"); import main_sel as MS
out = open(f"{BASE}/benchmark/table1_ci{MS.SUF}.tsv", "w"); out.write("model\tmeasure\tvalue\tci_lo\tci_hi\tn_sites\tn_uniprot\n")
for m in ("rarefold", "boltz", "chai", "af3"):
    R = [r for r in MS.results_rows(m) if MS.main_ok(r) and r["chem"] == "oxidation"]
    cl = collections.defaultdict(list)
    for r in R: cl[ann[r["site"]]["acc"]].append(float(r["rmsd_added"]))
    allv = [x for v in cl.values() for x in v]
    for name, f in (("median_rmsd_added", np.median), ("catastrophic_pct", lambda s: 100 * np.mean(np.array(s) > 2))):
        lo, hi = ci(cl, f); out.write(f"{m}\t{name}\t{f(allv):.3f}\t{lo:.3f}\t{hi:.3f}\t{len(allv)}\t{len(cl)}\n")
        print(f"{m:8} {name:18} {f(allv):6.2f} [{lo:.2f}–{hi:.2f}]  n={len(allv)} ({len(cl)} UniProt)")
    nb = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{BASE}/benchmark/neighbors_{m}{MS.SUF}.tsv"), delimiter="\t"):
        if r["chem"] == "oxidation": nb[ann[r["site"]]["acc"]].append(float(r["neighbor_sc_rmsd_median"]))
    v = [x for vv in nb.values() for x in vv]; lo, hi = ci(nb, np.median)
    out.write(f"{m}\tmedian_neighbour_canonical\t{np.median(v):.3f}\t{lo:.3f}\t{hi:.3f}\t{len(v)}\t{len(nb)}\n")
    print(f"{m:8} {'median_neighbour':18} {np.median(v):6.2f} [{lo:.2f}–{hi:.2f}]")
