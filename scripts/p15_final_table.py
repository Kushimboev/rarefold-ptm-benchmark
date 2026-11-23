#!/usr/bin/env python3
"""Yakuniy jadval — oksidlanish sinfi (to'rt model umumiy qamrovi), R18 dan o'tgan saytlar; juftlik taqqoslovlari sayt darajasida va
klaster-mustahkam (har UniProt bir marta, saytlar medianasi), Wilcoxon. Chiqish: benchmark/final_table_oxidation.tsv + stdout."""
import csv, itertools, collections
import numpy as np
from scipy.stats import wilcoxon
BASE = "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
M = ["rarefold", "boltz", "chai", "af3"]
R = {m: {r["site"]: r for r in csv.DictReader(open(f"{BASE}/benchmark/results_{m}.tsv"), delimiter="\t")
         if r["status"] == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and r["rmsd_added"] and r["chem"] == "oxidation"} for m in M}
f = lambda r, k: float(r[k]) if r.get(k) not in (None, "") else np.nan
rows = []
print(f"{'model':9} {'n':>3} {'UniProt':>7} {'RMSD_add':>8} {'S':>5} {'muvaff':>6} {'halok':>5} {'parent(canon)':>13} {'mod-vs-canon':>12}")
for m in M:
    rs = list(R[m].values()); a = np.array([f(r, "rmsd_added") for r in rs])
    row = dict(model=m, n=len(rs), uniprot=len({ann[r['site']]['acc'] for r in rs}), rmsd_added=np.median(a),
               skill=np.nanmedian([f(r, "skill") for r in rs]), success=100*np.mean([f(r,"rmsd_added") <= 1.5*f(r,"floor_added") for r in rs]),
               catastrophic=100*np.mean(a > 2), parent_canon=np.nanmedian([f(r, "rmsd_canon_parent") for r in rs]),
               mod_vs_canon=np.nanmedian([f(r, "mod_vs_canon_parent") for r in rs]))
    rows.append(row)
    print(f"{m:9} {row['n']:>3} {row['uniprot']:>7} {row['rmsd_added']:8.2f} {row['skill']:5.2f} {row['success']:5.0f}% {row['catastrophic']:4.0f}% {row['parent_canon']:13.2f} {row['mod_vs_canon']:12.2f}")
print("\nJuftlik taqqoslovlar (RMSD_added; har ikki modelda darvozadan o'tgan umumiy saytlar):")
for a, b in itertools.combinations(M, 2):
    com = sorted(set(R[a]) & set(R[b]))
    if len(com) < 5: continue
    x = np.array([f(R[a][s], "rmsd_added") for s in com]); y = np.array([f(R[b][s], "rmsd_added") for s in com])
    cl = collections.defaultdict(list)
    for s, xi, yi in zip(com, x, y): cl[ann[s]["acc"]].append((xi, yi))
    cx = np.array([np.median([p[0] for p in v]) for v in cl.values()]); cy = np.array([np.median([p[1] for p in v]) for v in cl.values()])
    p_site = wilcoxon(x, y).pvalue; p_cl = wilcoxon(cx, cy).pvalue if len(cl) >= 6 else np.nan
    print(f"  {a:8} vs {b:8}: sayt n={len(com):2} {np.median(x):.2f} vs {np.median(y):.2f} p={p_site:.2g} · klaster n={len(cl):2} "
          f"{np.median(cx):.2f} vs {np.median(cy):.2f} p={p_cl:.2g}")
with open(f"{BASE}/benchmark/final_table_oxidation.tsv", "w") as o:
    o.write("\t".join(rows[0]) + "\n")
    for r in rows: o.write("\t".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r.values()) + "\n")
