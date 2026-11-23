#!/usr/bin/env python3
"""R26 (REJA §5, o'lchovdan OLDIN): ishonch halokatli xatoni ajratadimi? AUROC((100 - pLDDT) -> RMSD > 2 A), R18 dan o'tgan saytlar.
PTM: nishon qoldiq (qo'shilgan atomlar RMSD, results_<model>.tsv). KANONIK: o'sha saytlarning canon bashoratidagi +-8 qo'shni standart
qoldiqlar (yon zanjir RMSD lokal ramka, simmetriya-tuzatilgan; qoldiq pLDDT = B-faktor o'rtachasi). 95 % CI — UniProt bo'yicha
klaster-bootstrap (2 000). Reliability: pLDDT bin (<70, 70-80, 80-90, >=90) bo'yicha halokatli ulushi.
Hukm: PTM CI yuqori < 0.70 => "ajratmaydi"; + kanonik AUROC >= 0.70 va CI kesishmasa => "ko'r nuqta PTM ga xos"; kanonik ham < 0.70 => "umuman ma'lumot bermaydi"."""
import csv, sys, glob, collections
import numpy as np
BASE = "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"
sys.path.insert(0, f"{BASE}/scripts")
src = open(f"{BASE}/scripts/p6b_sidechain_control.py").read().split("out = {}")[0]; g = {}; exec(src, g)
G, STD, ann, pdb_res, exp_chain = g["G"], g["STD"], g["ann"], g["pdb_res"], g["exp_chain"]
P5 = {"chai": "pred.model_idx_0.cif.p5.pdb", "af3": "model.cif.p5.pdb"}
def canon_path(model, s):
    if model == "rarefold": return f"{BASE}/benchmark/run_rarefold/{s}/canon/{s}_pred.pdb"
    if model in P5: return f"{BASE}/benchmark/run_{model}/{s}/canon/{P5[model]}"
    q = glob.glob(f"{BASE}/benchmark/run_boltz/{s}/canon/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb"); return q[0] if q else None
def plddt_by_res(path):
    B = collections.defaultdict(list)
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and l[21] == "A": B[int(l[22:26])].append(float(l[60:66]))
    return {k: float(np.mean(v)) for k, v in B.items()}
def auroc(score, label):
    score, label = np.asarray(score), np.asarray(label, bool)
    pos, neg = score[label], score[~label]
    if len(pos) == 0 or len(neg) == 0: return np.nan
    r = np.argsort(np.argsort(np.concatenate([pos, neg]))) + 1.0
    # o'rtacha rang (bog'lanishlar uchun)
    allv = np.concatenate([pos, neg]); from scipy.stats import rankdata; r = rankdata(allv)
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))
def boot(rows, key_cl, f, n=2000, seed=0):
    rng = np.random.default_rng(seed); cl = collections.defaultdict(list)
    for r in rows: cl[r[key_cl]].append(r)
    keys = list(cl); out = []
    for _ in range(n):
        smp = [x for k in rng.choice(keys, len(keys)) for x in cl[k]]
        v = f(smp)
        if not np.isnan(v): out.append(v)
    return np.percentile(out, [2.5, 97.5]) if out else (np.nan, np.nan)
res = []
for model in (sys.argv[1:] or ["rarefold", "boltz", "chai", "af3"]):
    R = [r for r in csv.DictReader(open(f"{BASE}/benchmark/results_{model}.tsv"), delimiter="\t")
         if r["status"] == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1" and r["rmsd_added"] and r["plddt_mod"]]
    ptm = [dict(cl=ann[r["site"]]["acc"], s=100 - float(r["plddt_mod"]), y=float(r["rmsd_added"]) > 2, p=float(r["plddt_mod"]), chem=r["chem"]) for r in R]
    can = []
    for r in R:
        s = r["site"]; m = ann[s]; pth = canon_path(model, s)
        if not pth: continue
        try:
            P, pn = pdb_res(pth, "A"); E, en = exp_chain(m["pdb"], m["chain"]); pl = plddt_by_res(pth)
        except Exception: continue
        c = int(m["res_num"])
        for i in range(c - 8, c + 9):
            if i == c or i not in P or i not in E or pn.get(i) != en.get(i) or pn.get(i) not in STD or i not in pl: continue
            Lp, Le = G.local_sc(P[i]), G.local_sc(E[i])
            if not Lp or not Le: continue
            v, nn = G.sym_rmsd(Lp, Le, pn[i])
            if v is not None and nn >= 2: can.append(dict(cl=m["acc"], s=100 - pl[i], y=v > 2, p=pl[i], chem=r["chem"]))
    with open(f"{BASE}/benchmark/r26_points_{model}.tsv", "w") as o:          # Fig. 3 uchun nuqtalar
        o.write("kind\tuniprot\tchem\tplddt\tcatastrophic\n")
        for kind, rows_ in (("ptm", ptm), ("canonical", can)):
            for x in rows_: o.write(f"{kind}\t{x['cl']}\t{x['chem']}\t{x['p']:.2f}\t{int(x['y'])}\n")
    f = lambda rows: auroc([x["s"] for x in rows], [x["y"] for x in rows])
    a1, (l1, h1) = f(ptm), boot(ptm, "cl", f); a2, (l2, h2) = f(can), boot(can, "cl", f)
    rel = lambda rows: " ".join(f"{lab}:{100*np.mean([x['y'] for x in rows if lo <= x['p'] < hi]):.0f}%(n={sum(lo <= x['p'] < hi for x in rows)})"
                                if any(lo <= x['p'] < hi for x in rows) else f"{lab}:–" for lab, lo, hi in (("<70", 0, 70), ("70-80", 70, 80), ("80-90", 80, 90), (">=90", 90, 101)))
    if h1 < 0.70:
        v = ("KO'R NUQTA PTM GA XOS" if (a2 >= 0.70 and l2 > h1) else "ishonch yon zanjirda umuman ma'lumot bermaydi" if a2 < 0.70 else "PTM da ajratmaydi (kanonik bilan CI kesishadi)")
    else: v = "HUKM YO'Q — PTM CI keng (yuqori >= 0.70): 'ajratmaydi' deb ham, 'ajratadi' deb ham bo'lmaydi (qoida faqat bir tomonni belgilaydi)"
    print(f"=== {model}: PTM n={len(ptm)} (halokatli {sum(x['y'] for x in ptm)}) AUROC {a1:.2f} [{l1:.2f}-{h1:.2f}] · "
          f"KANONIK n={len(can)} (halokatli {sum(x['y'] for x in can)}) AUROC {a2:.2f} [{l2:.2f}-{h2:.2f}]\n    hukm: {v}\n"
          f"    reliability PTM: {rel(ptm)}\n    reliability kanonik: {rel(can)}", flush=True)
    res.append((model, len(ptm), a1, l1, h1, len(can), a2, l2, h2, v))
with open(f"{BASE}/benchmark/r26_auroc.tsv", "w") as o:
    o.write("model\tn_ptm\tauroc_ptm\tci_lo\tci_hi\tn_canon\tauroc_canon\tci_lo_c\tci_hi_c\tverdict\n")
    for r in res: o.write("\t".join(str(round(x, 3)) if isinstance(x, float) else str(x) for x in r) + "\n")
