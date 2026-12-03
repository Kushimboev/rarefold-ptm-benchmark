#!/usr/bin/env python3
"""R34 (REJA §5, O'LCHOVDAN OLDIN yozilgan 2026-11-25, commit 4c51184): chi-chuqurlikka moslangan kanonik nazorat.
Qo'shni kanonik qoldiqlar (+-8, nishon chiqariladi, R29 asosiy bashorat — p6b/p14 bilan aynan bir xil tanlov) da faqat Cgamma dan keyingi
og'ir atomlar (delta+), lokal ramka, simmetriya. R34a: d = RMSD_added - median(delta+ qo'shnilar), UniProt-klaster bootstrap 10 000.
R34b: pLDDT >= 90 da halokatli ulush PTM vs delta+ kanonik, nisbat UniProt bootstrap 2 000. R34c: sinf bo'yicha UniProt-darajasidagi delta+ median.
Ishlatish: ~/miniconda3/bin/python3 scripts/p27_r34_matched_control.py  -> benchmark/r34_sites.tsv, r34_points_<m>.tsv, r34_summary.txt"""
import sys, os, collections, numpy as np
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
sys.path.insert(0, f"{BASE}/scripts")
src = open(f"{BASE}/scripts/p6b_sidechain_control.py").read().split("out = {}")[0]; g = {}; exec(src, g)
G, ann, pdb_res, exp_chain = g["G"], g["ann"], g["pdb_res"], g["exp_chain"]
src = open(f"{BASE}/scripts/p14_r26_auroc.py").read(); i0 = src.index("def plddt_by_res"); i1 = src.index("def auroc")
exec(src[i0:i1], g); plddt_by_res = g["plddt_by_res"]
os.environ["RFPTM_MAIN"] = "s5"; import main_sel as MS
DPLUS = {k: set(v.split()) for k, v in {
    "ARG": "CD NE CZ NH1 NH2", "ASN": "OD1 ND2", "ASP": "OD1 OD2", "GLN": "CD OE1 NE2", "GLU": "CD OE1 OE2",
    "HIS": "ND1 CD2 CE1 NE2", "ILE": "CD1", "LEU": "CD1 CD2", "LYS": "CD CE NZ", "MET": "SD CE",
    "PHE": "CD1 CD2 CE1 CE2 CZ", "TRP": "CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", "TYR": "CD1 CD2 CE1 CE2 CZ OH"}.items()}
fl = lambda x: float(x) if x not in ("", "None", None) else np.nan
def neighbours(model, s):
    """[(resname, rmsd_dplus, n_atoms, plddt)] — qo'shni kanonik qoldiqlar delta+ atomlari bilan"""
    m = ann[s]; pth, chn = MS.neighbour_pred(model, s)
    if not pth or not os.path.exists(pth): return None
    P, pn = pdb_res(pth, chn); E, en = exp_chain(m["pdb"], m["chain"]); pl = plddt_by_res(pth)
    c = int(m["res_num"]); out = []
    for i in range(c - 8, c + 9):
        if i == c or i not in P or i not in E or pn.get(i) != en.get(i) or pn.get(i) not in DPLUS: continue
        Lp, Le = G.local_sc(P[i]), G.local_sc(E[i])
        if not Lp or not Le: continue
        v, n = G.sym_rmsd(Lp, Le, pn[i], DPLUS[pn[i]])
        if v is not None and n >= 1: out.append((pn[i], v, n, pl.get(i, np.nan)))
    return out
def cl_boot(items, key, stat, n, seed=0):
    rng = np.random.default_rng(seed); by = collections.defaultdict(list)
    for x in items: by[x[key]].append(x)
    keys = list(by); vals = []
    for _ in range(n):
        smp = [x for k in rng.choice(keys, len(keys)) for x in by[k]]
        v = stat(smp)
        if v is not None and not np.isnan(v): vals.append(v)
    return np.percentile(vals, [2.5, 97.5]) if vals else (np.nan, np.nan)
L = []; sites_rows = []; SUM = []
for model in ("rarefold", "boltz", "chai", "af3"):
    rows = [r for r in MS.results_rows(model) if MS.main_ok(r)]
    nb_all = {}
    for l in open(f"{BM}/neighbors_{model}.tsv").read().splitlines()[1:]:
        a = l.split("\t"); nb_all[a[0]] = float(a[2])
    ptm, can, sites = [], [], []
    for r in rows:
        s = r["site"]
        try: nb = neighbours(model, s)
        except Exception as e: print("xato", model, s, e); continue
        if not nb: continue
        acc = ann[s]["acc"]; ra = float(r["rmsd_added"]); med = float(np.median([v for _, v, _, _ in nb]))
        sites.append(dict(site=s, acc=acc, chem=r["chem"], added=ra, dplus=med, d=ra - med, n=len(nb), nb_all=nb_all.get(s, np.nan)))
        ptm.append(dict(acc=acc, chem=r["chem"], p=fl(r["plddt_mod"]), y=ra > 2, site=s, code=r["code"]))
        for rn, v, n, p in nb: can.append(dict(acc=acc, chem=r["chem"], p=p, y=v > 2, rn=rn, v=v, site=s, code=r["code"]))
    with open(f"{BM}/r34_points_{model}.tsv", "w") as o:
        o.write("kind\tuniprot\tchem\tresname\tplddt\trmsd\tcatastrophic\tsite\tcode\n")   # v7: site, code (faqat chiqish)
        for x in ptm: o.write(f"ptm\t{x['acc']}\t{x['chem']}\t-\t{x['p']:.2f}\t-\t{int(x['y'])}\t{x['site']}\t{x['code']}\n")
        for x in can: o.write(f"canonical_dplus\t{x['acc']}\t{x['chem']}\t{x['rn']}\t{x['p']:.2f}\t{x['v']:.3f}\t{int(x['y'])}\t{x['site']}\t{x['code']}\n")
    for x in sites: sites_rows.append(dict(model=model, **x))
    L.append(f"\n===== {model} =====")
    for cls in ("oxidation", "ALL"):
        S = [x for x in sites if cls == "ALL" or x["chem"] == cls]
        if not S: continue
        md = float(np.median([x["d"] for x in S])); lo, hi = cl_boot(S, "acc", lambda q: float(np.median([x["d"] for x in q])), 10000)
        nu = len({x["acc"] for x in S})
        verdict = ("" if model == "rarefold" or cls != "oxidation" else
                   ("  ⇒ R34a: PTM-specific gap UPHELD (CI quyi > 0)" if lo > 0 else "  ⇒ R34a: NOT upheld — 'comparable to distal canonical atoms'"))
        dpl = [x["dplus"] for x in S]; dlo, dhi = cl_boot(S, "acc", lambda q: float(np.median([x["dplus"] for x in q])), 10000, seed=2)
        SUM.append(dict(model=model, cls=cls, sites=len(S), uniprot=nu, added=float(np.median([x["added"] for x in S])), nb_all=float(np.nanmedian([x["nb_all"] for x in S])),
                        dplus=float(np.median(dpl)), dplus_lo=dlo, dplus_hi=dhi, d=md, d_lo=lo, d_hi=hi))
        L.append(f"[R34a {cls}] sayt {len(S)} ({nu} UniProt) | added median {np.median([x['added'] for x in S]):.2f} | qo'shni butun-yon-zanjir "
                 f"{np.nanmedian([x['nb_all'] for x in S]):.2f} | qo'shni delta+ {np.median([x['dplus'] for x in S]):.2f} | d median {md:+.2f} "
                 f"[{lo:+.2f}, {hi:+.2f}]{verdict}")
        Pt = [x for x in ptm if (cls == "ALL" or x["chem"] == cls) and x["p"] >= 90]
        Ct = [x for x in can if (cls == "ALL" or x["chem"] == cls) and x["p"] >= 90]
        if len(Pt) >= 5:   # RareFold — tavsifiy
            def ratio(q):
                a = [x["y"] for x in q if x["k"] == "p"]; b = [x["y"] for x in q if x["k"] == "c"]
                if not a or not b: return np.nan
                fb = np.mean(b); return np.mean(a) / fb if fb > 0 else np.inf
            Q = [dict(x, k="p") for x in Pt] + [dict(x, k="c") for x in Ct]
            r0 = ratio(Q); lo2, hi2 = cl_boot(Q, "acc", ratio, 2000, seed=1)
            v2 = "  ⇒ R34b: 'more often' saqlanadi" if lo2 > 1 else "  ⇒ R34b: 'more often' da'vosi OLIB TASHLANADI"
            SUM[-1].update(p90=100*np.mean([x['y'] for x in Pt]), n_p90=len(Pt), c90=100*np.mean([x['y'] for x in Ct]), n_c90=len(Ct), ratio=r0, r_lo=lo2, r_hi=hi2)
            L.append(f"[R34b {cls}] pLDDT>=90: PTM {100*np.mean([x['y'] for x in Pt]):.0f}% (n={len(Pt)}) vs delta+ kanonik "
                     f"{100*np.mean([x['y'] for x in Ct]):.1f}% (n={len(Ct)}) | nisbat {r0:.1f}× [{lo2:.1f}, {hi2:.1f}]{v2}")
    # R34c: sinf bo'yicha UniProt-darajasidagi delta+ median
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for x in sites: by[x["chem"]][x["acc"]].append(x["dplus"])
    L.append("[R34c] delta+ qo'shni, UniProt-median: " + " · ".join(
        f"{c} {np.median([np.median(v) for v in d.values()]):.2f} (U={len(d)})" for c, d in sorted(by.items())))
with open(f"{BM}/r34_sites.tsv", "w") as o:
    o.write("model\tsite\tuniprot\tchem\trmsd_added\tneighbour_dplus_median\td\tn_neighbours\tneighbour_wholesc_median\n")
    for x in sites_rows:
        o.write(f"{x['model']}\t{x['site']}\t{x['acc']}\t{x['chem']}\t{x['added']:.3f}\t{x['dplus']:.3f}\t{x['d']:.3f}\t{x['n']}\t{x['nb_all']:.3f}\n")
K = ["model", "cls", "sites", "uniprot", "added", "nb_all", "dplus", "dplus_lo", "dplus_hi", "d", "d_lo", "d_hi", "p90", "n_p90", "c90", "n_c90", "ratio", "r_lo", "r_hi"]
with open(f"{BM}/r34_summary.tsv", "w") as o:
    o.write("\t".join(K) + "\n")
    for x in SUM: o.write("\t".join(str(round(x[k], 4)) if isinstance(x.get(k), float) else str(x.get(k, "")) for k in K) + "\n")
open(f"{BM}/r34_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
