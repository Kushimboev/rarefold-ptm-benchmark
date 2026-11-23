#!/usr/bin/env python3
"""tashqi taqriz #5 savol 2 ning hal qiluvchi nazorati: model ODDIY (kanonik) yon zanjirlarni qanchalik to'g'ri qo'yadi?
canon bashoratda nishon atrofidagi +-8 qoldiq oynasidagi hamma standart qoldiq (GLY/ALA dan tashqari),
lokal ramkada simmetriya-tuzatilgan yon zanjir RMSD, eksperimentga nisbatan. Faqat R18 dan o'tgan saytlar.
Natija: har sayt uchun median, keyin model bo'yicha median; va ikki modelda umumiy saytlar."""
import csv, gzip, glob, collections, sys
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
BASE = "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"
sys.path.insert(0, f"{BASE}/scripts"); import geom_common as G
STD = set("ARG ASN ASP CYS GLN GLU HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
ann = {r["site"]: r for r in csv.DictReader(open(f"{BASE}/dataset/holdout_sites_annot.tsv"), delimiter="\t")}
def pdb_res(path, chain):
    R = collections.defaultdict(dict); nm = {}
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")) or l[21] != chain: continue
        a = l[12:16].strip()
        if a[:1] in "HD": continue
        k = int(l[22:26]); R[k][a] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]); nm[k] = l[17:20]
    return R, nm
def exp_chain(pdb, ch):
    d = MMCIF2Dict(gzip.open(f"/home/md/rarefold_db/cif/{pdb}.cif.gz", "rt"))
    R = collections.defaultdict(dict); nm = {}; m0 = d.get("_atom_site.pdbx_PDB_model_num", ["1"])[0]
    for a, cm, ach, ls, x, y, z, alt, el, mm in zip(d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"], d["_atom_site.auth_asym_id"],
            d["_atom_site.label_seq_id"], d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"],
            d["_atom_site.label_alt_id"], d["_atom_site.type_symbol"], d.get("_atom_site.pdbx_PDB_model_num", ["1"]*10**7)):
        if ach != ch or ls in ".?" or alt not in ".?A" or el in ("H", "D") or mm != m0: continue
        R[int(ls)][a] = np.array([float(x), float(y), float(z)]); nm[int(ls)] = cm
    return R, nm
def site_score(pred_pdb, chain, m):
    P, pn = pdb_res(pred_pdb, chain); E, en = exp_chain(m["pdb"], m["chain"])
    c = int(m["res_num"]); v = []
    for i in range(c - 8, c + 9):
        if i == c or i not in P or i not in E or pn.get(i) != en.get(i) or pn.get(i) not in STD: continue
        Lp, Le = G.local_sc(P[i]), G.local_sc(E[i])
        if not Lp or not Le: continue
        r, n = G.sym_rmsd(Lp, Le, pn[i])
        if r is not None and n >= 2: v.append(r)
    return (float(np.median(v)), len(v)) if v else (None, 0)
out = {}
MODELS = sys.argv[1:] or ["rarefold", "boltz"]
P5PDB = {"chai": "pred.model_idx_0.cif.p5.pdb", "af3": "model.cif.p5.pdb"}
for model in MODELS:
    rows = [r for r in csv.DictReader(open(f"{BASE}/benchmark/results_{model}.tsv"), delimiter="\t") if r["status"] == "OK" and r["bb_gate"] == "1" and r.get("complete", "1") == "1"]
    res = {}
    for r in rows:
        s = r["site"]
        if model == "rarefold": p, ch = f"{BASE}/benchmark/run_rarefold/{s}/canon/{s}_pred.pdb", "A"
        elif model in P5PDB: p, ch = f"{BASE}/benchmark/run_{model}/{s}/canon/{P5PDB[model]}", "A"
        else:
            g = glob.glob(f"{BASE}/benchmark/run_boltz/{s}/canon/boltz_results_*/predictions/*/*_model_0.cif.p5.pdb")
            if not g: continue
            p, ch = g[0], "A"
        try: v, n = site_score(p, ch, ann[s])
        except Exception as e: v, n = None, 0
        if v is not None: res[s] = (v, n, r["chem"])
    out[model] = res
    with open(f"{BASE}/benchmark/neighbors_{model}.tsv", "w") as o:            # Fig. 2 uchun sayt bo'yicha qo'shni kanonik RMSD
        o.write("site\tchem\tneighbor_sc_rmsd_median\tn_residues\n")
        for s_, (v, n, c) in sorted(res.items()): o.write(f"{s_}\t{c}\t{v:.3f}\t{n}\n")
    vals = [v for v, n, c in res.values()]
    print(f"{model:8}: {len(res)} sayt, qo'shni kanonik yon zanjirlar RMSD (sayt medianalari) median {np.median(vals):.2f} A; "
          f"<=1.0 A bo'lgan saytlar {sum(x<=1.0 for x in vals)}/{len(vals)}")
    for c in sorted({c for _, _, c in res.values()}):
        cv = [v for v, n, cc in res.values() if cc == c]
        if len(cv) >= 5: print(f"     {c:10} n={len(cv):3} median {np.median(cv):.2f}")
com = sorted(set(out.get("rarefold", {})) & set(out.get("boltz", {})))
if com:
    x = [out["rarefold"][s][0] for s in com]; y = [out["boltz"][s][0] for s in com]
    print(f"umumiy {len(com)} sayt: RareFold {np.median(x):.2f} vs Boltz {np.median(y):.2f} A")
