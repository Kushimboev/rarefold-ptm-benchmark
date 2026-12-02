#!/usr/bin/env python3
"""R36 (REJA §5, O'LCHOVDAN OLDIN, 2026-11-25, commit 4c51184): qo'shilgan atomlarning o'z pLDDT si (atom darajasida beradigan modellar).
AF3 (model.cif, top-ranked) va Chai-1 (pred.model_idx_<selected>.cif); Boltz-2 qoldiq qiymatini takrorlaydi -> kiritilmaydi (tekshirildi).
Ishlatish: ~/miniconda3/envs/chai1/bin/python scripts/p29_r36_atom_plddt.py -> benchmark/r36_atom_plddt.tsv, r36_summary.txt"""
import os, sys, json, collections, numpy as np, gemmi
from scipy.stats import spearmanr, rankdata
BASE = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); BM = f"{BASE}/benchmark"
sys.path.insert(0, f"{BASE}/scripts"); os.environ["RFPTM_MAIN"] = "s5"
import main_sel as MS, geom_common as G, csv
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
def tpos(s):
    X = "".join(l.strip() for l in open(f"{BM}/sites2/{s}/{s}_X.fasta") if l[0] != ">")
    CX = "".join(l.strip() for l in open(f"{BM}/sites2/{s}/{s}_canonX.fasta") if l[0] != ">")
    return next(i for i, (a, b) in enumerate(zip(X, CX)) if a != b) + 1
def topfile(m, s):
    if m == "af3": return f"{BM}/run_af3_s5/{s}/mod/model.cif"
    d = f"{BM}/run_chai_s5/{s}/mod"; return f"{d}/pred.model_idx_{json.load(open(f'{d}/selected.json'))['selected_idx']}.cif"
def added_plddt(f, code, tp):
    st = gemmi.read_structure(f); st.setup_entities()
    for ch in st[0]:
        for k, r in enumerate(ch):
            if (r.label_seq or k + 1) == tp:
                assert r.name == code, (f, r.name, code, tp)
                names = {a.name for a in r}; _, add = G.split_atoms(code, names)
                sc = lambda a: a.b_iso * (100 if a.b_iso <= 1.0 else 1)
                return float(np.mean([sc(a) for a in r if a.name in add])), float(np.mean([sc(a) for a in r]))
    return None
def auroc(score, y):
    score, y = np.asarray(score, float), np.asarray(y, bool)
    if y.all() or (~y).all(): return np.nan
    r = rankdata(score); return (r[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum())
def boot(rows, f, n=2000, seed=0):
    rng = np.random.default_rng(seed); by = collections.defaultdict(list)
    for x in rows: by[x["acc"]].append(x)
    keys = list(by); v = [f([x for k in rng.choice(keys, len(keys)) for x in by[k]]) for _ in range(n)]
    v = [x for x in v if not np.isnan(x)]; return np.percentile(v, [2.5, 97.5])
out, L, SUM = [], [], []
for m in ("chai", "af3"):
    R = []
    for r in MS.results_rows(m):
        if not MS.main_ok(r): continue
        s = r["site"]; v = added_plddt(topfile(m, s), r["code"], tpos(s))
        if v is None: print("topilmadi", m, s); continue
        R.append(dict(model=m, site=s, acc=ann[s]["acc"], chem=r["chem"], code=r["code"], rmsd=float(r["rmsd_added"]), y=float(r["rmsd_added"]) > 2,
                      p_add=v[0], p_res_atoms=v[1], p_res=float(r["plddt_mod"])))
    out += R; L.append(f"\n===== {m} =====")
    for cls in ("oxidation", "ALL"):
        S = [x for x in R if cls == "ALL" or x["chem"] == cls]
        cat = [x for x in S if x["y"]]
        hi = [x for x in S if x["p_add"] >= 90]
        fa = lambda q: auroc([100 - x["p_add"] for x in q], [x["y"] for x in q])
        fr = lambda q: auroc([100 - x["p_res"] for x in q], [x["y"] for x in q])
        a, (lo, hi_) = fa(S), boot(S, fa); ar = fr(S)
        SUM.append(dict(model=m, cls=cls, sites=len(S), p_add=float(np.median([x['p_add'] for x in S])), p_res=float(np.median([x['p_res'] for x in S])),
                        n_hi=len(hi), cat_hi=(100*np.mean([x['y'] for x in hi]) if hi else float('nan')), n_cat=len(cat), cat_ge90=sum(x['p_add']>=90 for x in cat),
                        cat_ge70=sum(x['p_add']>=70 for x in cat), auroc=a, a_lo=lo, a_hi=hi_, auroc_res=ar))
        L.append(f"[R36 {cls}] sayt {len(S)} | added-atom pLDDT median {np.median([x['p_add'] for x in S]):.1f} (qoldiq {np.median([x['p_res'] for x in S]):.1f}) | "
                 f"added pLDDT>=90: {len(hi)} sayt, halokatli {100*np.mean([x['y'] for x in hi]) if hi else float('nan'):.0f}% | "
                 f"halokatlilar {len(cat)}: added pLDDT>=90 bo'lganlar {sum(x['p_add']>=90 for x in cat)} ({100*np.mean([x['p_add']>=90 for x in cat]) if cat else float('nan'):.0f}%), "
                 f">=70 {sum(x['p_add']>=70 for x in cat)} | AUROC added {a:.2f} [{lo:.2f}-{hi_:.2f}] (qoldiq-pLDDT AUROC {ar:.2f})")
    cso = [x for x in R if x["code"] == "CSO"]
    rho, p = spearmanr([x["p_add"] for x in cso], [x["rmsd"] for x in cso])
    L.append(f"[R36 CSO] n={len(cso)} Spearman rho(added pLDDT, RMSD) {rho:+.2f} (p={p:.3f})")
    S = R; fa = lambda q: auroc([100 - x["p_add"] for x in q], [x["y"] for x in q]); lo, _ = boot(S, fa)
    cat = [x for x in S if x["y"]]; frac90 = np.mean([x["p_add"] >= 90 for x in cat])
    L.append(f"  HUKM (barcha sinflar): AUROC CI quyi {lo:.2f} -> " + ("'added-atom pLDDT as a warning' TAVSIYASI" if lo >= 0.70 else "tavsiya YO'Q (CI quyi < 0.70)")
             + f"; halokatlilarning {100*frac90:.0f}% i added pLDDT>=90 -> " + ("'atom-level confidence also fails'" if frac90 >= 0.5 else "'also fails' da'vosi yo'q (< 50 %)"))
with open(f"{BM}/r36_atom_plddt.tsv", "w") as o:
    o.write("model\tsite\tuniprot\tchem\tcode\trmsd_added\tplddt_added_atoms\tplddt_residue_atoms\tplddt_residue_main\n")
    for x in out: o.write(f"{x['model']}\t{x['site']}\t{x['acc']}\t{x['chem']}\t{x['code']}\t{x['rmsd']:.3f}\t{x['p_add']:.2f}\t{x['p_res_atoms']:.2f}\t{x['p_res']:.2f}\n")
K = ["model", "cls", "sites", "p_add", "p_res", "n_hi", "cat_hi", "n_cat", "cat_ge90", "cat_ge70", "auroc", "a_lo", "a_hi", "auroc_res"]
with open(f"{BM}/r36_summary.tsv", "w") as o:
    o.write("\t".join(K) + "\n")
    for x in SUM: o.write("\t".join(str(round(x[k], 4)) if isinstance(x[k], float) else str(x[k]) for k in K) + "\n")
open(f"{BM}/r36_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
